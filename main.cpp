#include <htslib/hts.h>
#include <htslib/synced_bcf_reader.h>
#include <htslib/vcf.h>
#include <iostream>
#include <optional>
#include <string>

#include "config.hpp"
#include "errors.hpp"
#include "htslib_util.hpp"
#include "input.hpp"
#include "output.hpp"
#include "site.hpp"

[[nodiscard]] static Result<> run(const Config &config,
                                  const std::string &command_line) {

    auto inputs = open_inputs(config);
    if (!inputs) {
        return std::unexpected(inputs.error());
    }

    // Make a combined header for the output.
    auto merged = merge_headers(*inputs);
    if (!merged) {
        return std::unexpected(merged.error());
    }

    auto hdr = build_output_header((*merged).get(), config, command_line);
    if (!hdr) {
        return std::unexpected(hdr.error());
    }

    // Get the FILTER field indices
    auto out_ids = cache_output_filter_ids(hdr->get());
    if (!out_ids) {
        return std::unexpected(
            with_context(out_ids.error(), "Failed to cache output filter IDs"));
    }

    // Set up an output VCF to write to either a file or stdout, depending
    // on the config

    // e.g., "wz" for compressed VCF
    auto write_mode_r = hts_write_mode(config.format);
    if (!write_mode_r) {
        return std::unexpected(with_context(
            write_mode_r.error(), "Failed to determine output write mode"));
    }
    std::string write_mode = *write_mode_r;

    auto pass_r =
        open_optional_output(config.pass_output_vcf, write_mode, hdr->get());
    if (!pass_r) {
        return std::unexpected(pass_r.error());
    }
    std::optional<OutputFile> pass_out = std::move(*pass_r);

    auto fail_r =
        open_optional_output(config.fail_output_vcf, write_mode, hdr->get());
    if (!fail_r) {
        return std::unexpected(fail_r.error());
    }
    std::optional<OutputFile> fail_out = std::move(*fail_r);

    HtsBuffer ad_buffer; // Buffer to hold AD values

    RecPtr out_rec(bcf_init(), bcf_destroy);

    // LOOP OVER RECORDS
    while (bcf_sr_next_line(inputs->sr.get())) {
        // Check all samples are biallelic, otherwise exit with an error
        if (auto r = all_biallelic(inputs->sr.get(), inputs->layout); !r) {
            return std::unexpected(
                with_context(r.error(), site_label(inputs->sr.get())));
        }

        if (inputs->layout.whitelist &&
            !bcf_sr_has_line(inputs->sr.get(), *inputs->layout.whitelist)) {
            continue;
        }
        if (inputs->layout.blacklist &&
            bcf_sr_has_line(inputs->sr.get(), *inputs->layout.blacklist)) {
            continue;
        }

        SiteCounts counts =
            count_site_flags(inputs->sr.get(), inputs->layout,
                             inputs->header_infos, config, ad_buffer);

        SiteResult result = decide_pass_fail(counts, config);

        // Build the representative record
        int rep_index = result.counts.sample_index >= 0
                            ? result.counts.sample_index
                            : inputs->layout.whitelist.value_or(-1);
        if (rep_index < 0 || !bcf_sr_has_line(inputs->sr.get(), rep_index)) {
            return make_error(ErrorCode::Record,
                              "No representative record found for site " +
                                  site_label(inputs->sr.get()));
        }

        bcf1_t *src = bcf_sr_get_line(inputs->sr.get(), rep_index);
        bcf_hdr_t *rep_hdr = bcf_sr_get_header(inputs->sr.get(), rep_index);
        bcf_unpack(src, BCF_UN_STR); // ID + alleles

        bcf_clear(out_rec.get());

        // Remap the header in case the contigs are not in the same order or
        // have different IDs
        out_rec->rid =
            bcf_hdr_name2id(hdr->get(), bcf_hdr_id2name(rep_hdr, src->rid));
        if (out_rec->rid < 0) {
            return make_error(
                ErrorCode::Record,
                "Contig " + std::string(bcf_hdr_id2name(rep_hdr, src->rid)) +
                    " not found in output header.");
        }
        out_rec->pos = src->pos;
        bcf_float_set_missing(out_rec->qual);

        // Update the ID with a check for success. d.id is a char* for the
        // ID field.
        if (bcf_update_id(hdr->get(), out_rec.get(), src->d.id) < 0) {
            return make_error(ErrorCode::Record,
                              site_label(inputs->sr.get(), rep_index) +
                                  ": Failed to update ID for record.");
        }

        // Update the alleles and check for success.
        if (bcf_update_alleles(hdr->get(), out_rec.get(),
                               const_cast<const char **>(src->d.allele),
                               src->n_allele) < 0) {
            return make_error(ErrorCode::Record,
                              site_label(inputs->sr.get(), rep_index) +
                                  ": Failed to update alleles for record.");
        }

        // Set the FILTER field for the output record
        if (auto r = set_filters(hdr->get(), out_rec.get(), result, *out_ids);
            !r) {
            return std::unexpected(with_context(
                r.error(), site_label(inputs->sr.get(), rep_index)));
        }

        // Set the INFO fields for the output record
        if (auto r = set_output_info(hdr->get(), out_rec.get(), counts); !r) {
            return std::unexpected(with_context(
                r.error(), site_label(inputs->sr.get(), rep_index)));
        }

        if (result.pass()) {
            // Write out_rec to output
            if (pass_out) {
                auto r = write_record(*pass_out, hdr->get(), out_rec.get());
                if (!r) {
                    return std::unexpected(with_context(
                        r.error(), site_label(inputs->sr.get(), rep_index)));
                }
            }
        } else {
            if (fail_out) {
                auto r = write_record(*fail_out, hdr->get(), out_rec.get());
                if (!r) {
                    return std::unexpected(with_context(
                        r.error(), site_label(inputs->sr.get(), rep_index)));
                }
            }
        }
    }

    int retval = hts_close(pass_out->handle.release());
    if (retval < 0) {
        return make_error(ErrorCode::IO,
                          "Failed to close output VCF file with error code " +
                              std::to_string(retval));
    }
    if (fail_out) {
        int retval = hts_close(fail_out->handle.release());
        if (retval < 0) {
            return make_error(
                ErrorCode::IO,
                "Failed to close failing VCF file with error code " +
                    std::to_string(retval));
        }
    }
    return {};
}

Config build_config(int argc, char **argv) {
    Config config;
    try {
        config = parse_args(argc, argv);
    } catch (const std::exception &e) {
        std::cerr << "Error parsing command line arguments: " << e.what()
                  << std::endl;
        std::exit(1);
    }
    return config;
}

int main(int argc, char **argv) {
    Config config = build_config(argc, argv);
    std::string command_line = command_line_string(argc, argv);
    Result<> result = run(config, command_line);

    if (!result) {
        report(result.error());
        return 1;
    }

    return 0;
}
