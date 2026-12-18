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

    // Local variables
    bcf_srs_t *sr = inputs->sr.get();
    ReaderLayout &layout = inputs->layout;

    // LOOP OVER RECORDS
    while (bcf_sr_next_line(sr)) {
        // Check all samples are biallelic, otherwise exit with an error
        if (auto r = all_biallelic(sr, layout); !r) {
            return std::unexpected(with_context(r.error(), site_label(sr)));
        }

        // Skip this site if it is not selected by the whitelist/blacklist
        if (!site_selected(sr, layout)) {
            continue;
        }

        SiteCounts counts = count_site_flags(sr, layout, inputs->header_infos,
                                             config, ad_buffer);

        SiteResult result = decide_pass_fail(counts, config);

        // Build the representative record
        auto rep = representative_reader(sr, counts, layout);
        if (!rep) {
            return std::unexpected(with_context(rep.error(), site_label(sr)));
        }

        bcf1_t *src = bcf_sr_get_line(sr, *rep);
        bcf_hdr_t *rep_hdr = bcf_sr_get_header(sr, *rep);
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
                              site_label(sr, *rep) +
                                  ": Failed to update ID for record.");
        }

        // Update the alleles and check for success.
        if (bcf_update_alleles(hdr->get(), out_rec.get(),
                               const_cast<const char **>(src->d.allele),
                               src->n_allele) < 0) {
            return make_error(ErrorCode::Record,
                              site_label(sr, *rep) +
                                  ": Failed to update alleles for record.");
        }

        // Set the FILTER field for the output record
        if (auto r = set_filters(hdr->get(), out_rec.get(), result, *out_ids);
            !r) {
            return std::unexpected(
                with_context(r.error(), site_label(sr, *rep)));
        }

        // Set the INFO fields for the output record
        if (auto r = set_output_info(hdr->get(), out_rec.get(), counts); !r) {
            return std::unexpected(
                with_context(r.error(), site_label(sr, *rep)));
        }

        // Write out_rec to output
        auto &target = result.pass() ? pass_out : fail_out;
        if (target) {
            if (auto r = write_record(*target, hdr->get(), out_rec.get()); !r) {
                return std::unexpected(
                    with_context(r.error(), site_label(sr, *rep)));
            }
        }
    }

    // Close files
    for (auto *out : {&pass_out, &fail_out}) {
        if (*out) {
            auto r = close_output(**out);
            if (!r) {
                return std::unexpected(r.error());
            }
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
