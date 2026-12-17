#include <htslib/hts.h>
#include <htslib/synced_bcf_reader.h>
#include <htslib/vcf.h>
#include <iostream>
#include <optional>
#include <string>
#include <vector>

#include "config.hpp"
#include "errors.hpp"
#include "htslib_util.hpp"
#include "input.hpp"
#include "output.hpp"
#include "site.hpp"

[[nodiscard]] static Result<> run(const Config &config,
                                  const std::string &command_line) {
    auto command_line_header = "##mutect_filterCommandLine=" + command_line;
    command_line_header += ("; Date=" + current_time_string());

    auto inputs = open_inputs(config);
    if (!inputs) {
        return std::unexpected(inputs.error());
    }

    SrsPtr sr = std::move(inputs->sr);
    ReaderLayout layout = std::move(inputs->layout);
    std::vector<HeaderInfo> header_infos = std::move(inputs->header_infos);

    // Make a combined header for the output.
    HdrPtr merged(bcf_hdr_dup(bcf_sr_get_header(sr.get(), 0)), bcf_hdr_destroy);
    if (!merged) {
        return make_error(ErrorCode::Header,
                          "Failed to duplicate header from first input VCF " +
                              std::string(sr->readers[0].fname) +
                              " for output VCF");
    }

    for (int i = 1; i < layout.n_samples; ++i) {
        if (!bcf_hdr_merge(merged.get(), bcf_sr_get_header(sr.get(), i))) {
            return make_error(ErrorCode::Header,
                              "Failed to merge header from input VCF " +
                                  std::string(sr->readers[i].fname) +
                                  " for output VCF");
        }
    }

    // Also add the whitelist header, if present
    if (layout.whitelist) {
        if (!bcf_hdr_merge(merged.get(),
                           bcf_sr_get_header(sr.get(), *layout.whitelist))) {
            return make_error(
                ErrorCode::Header,
                "Failed to merge header from whitelist VCF " +
                    std::string(sr->readers[*layout.whitelist].fname) +
                    " for output VCF");
        }
    }

    // Sites only; drop samples, INFO and FORMAT
    auto out_hdr_r = build_sites_header(merged.get());
    if (!out_hdr_r) {
        return std::unexpected(
            with_context(out_hdr_r.error(), "building sites-only header"));
    }
    HdrPtr out_hdr = std::move(*out_hdr_r);

    // Add our own items to the header
    std::vector<std::string> header_lines;

    for (const auto &filter : OUTPUT_FILTERS) {
        auto line = "##FILTER=<ID=" + std::string(filter.id) +
                    ",Description=\"" + std::string(filter.description) + "\">";
        header_lines.push_back(line);
    }

    for (const auto &info : OUTPUT_INFO) {
        auto line = "##INFO=<ID=" + std::string(info.id) +
                    ",Number=1,Type=Integer,Description=\"" + info.description +
                    "\">";
        header_lines.push_back(line);
    }

    // Log some details about this program run
    header_lines.push_back(
        "##filtering_status=Sites filtered by "
        "mutect_filter. FILTER is PASS, or lists "
        "each reason the site failed: missing, low_alt_count or a Mutect2 "
        "filter carried by more than half of the samples considered.");

    header_lines.push_back("##mutect_filterVersion=" +
                           std::string(MUTECT_FILTER_VERSION));

    header_lines.push_back(command_line_header);

    std::string param_line = "##mutect_filterParameters=";
    param_line += "minimum_depth=" + std::to_string(config.minimum_depth);
    param_line += ";filter_on_map_qual=" +
                  std::string(config.filter_on_map_qual ? "true" : "false");
    param_line += ";filter_on_orientation=" +
                  std::string(config.filter_on_orientation ? "true" : "false");
    param_line += ";filter_on_strand_bias=" +
                  std::string(config.filter_on_strand_bias ? "true" : "false");

    header_lines.push_back(param_line);

    if (auto r = append_header_lines(out_hdr.get(), header_lines); !r) {
        return std::unexpected(r.error());
    }

    if (bcf_hdr_sync(out_hdr.get()) < 0) {
        return make_error(ErrorCode::Header, "Failed to sync output header");
    }

    // Get the FILTER field indices
    auto out_ids = cache_output_filter_ids(out_hdr.get());
    if (!out_ids) {
        return std::unexpected(
            with_context(out_ids.error(), "Failed to cache output filter IDs"));
    }

    // Set up an output VCF to write to either a file or stdout, depending
    // on the config

    // e.g., "wz" for compressed VCF
    std::string output_mode;

    if (auto write_mode = hts_write_mode(config.format); !write_mode) {
        return std::unexpected(with_context(
            write_mode.error(), "Failed to determine output write mode"));
    } else {
        output_mode = *write_mode;
    }

    HtsFilePtr out_vcf(
        hts_open(config.pass_output_vcf.c_str(), output_mode.c_str()),
        hts_close);

    if (!out_vcf) {
        return make_error(ErrorCode::IO, "Failed to open output VCF file.");
    }

    if (bcf_hdr_write(out_vcf.get(), out_hdr.get()) < 0) {
        return make_error(ErrorCode::IO, "Failed to write VCF header.");
    }

    // Set up an output VCF for failing variants if specified, with the file
    // format specified in the config
    HtsFilePtr fail_vcf(nullptr, hts_close);
    const bool write_fail_vcf = !config.fail_output_vcf.empty();
    if (write_fail_vcf) {
        fail_vcf.reset(
            hts_open(config.fail_output_vcf.c_str(), output_mode.c_str()));
        if (!fail_vcf || bcf_hdr_write(fail_vcf.get(), out_hdr.get()) < 0) {
            return make_error(ErrorCode::IO,
                              "Failed to open or write failing VCF file.");
        }
    }

    HtsBuffer ad_buffer; // Buffer to hold AD values

    RecPtr out_rec(bcf_init(), bcf_destroy);

    // LOOP OVER RECORDS
    while (bcf_sr_next_line(sr.get())) {
        // Check all samples are biallelic, otherwise exit with an error
        if (auto r = all_biallelic(sr.get(), layout); !r) {
            return std::unexpected(
                with_context(r.error(), site_label(sr.get())));
        }

        if (layout.whitelist && !bcf_sr_has_line(sr.get(), *layout.whitelist)) {
            continue;
        }
        if (layout.blacklist && bcf_sr_has_line(sr.get(), *layout.blacklist)) {
            continue;
        }

        SiteCounts counts =
            count_site_flags(sr.get(), layout, header_infos, config, ad_buffer);

        SiteResult result = decide_pass_fail(counts, config);

        // Build the representative record
        int rep_index = result.counts.sample_index >= 0
                            ? result.counts.sample_index
                            : layout.whitelist.value_or(-1);
        if (rep_index < 0 || !bcf_sr_has_line(sr.get(), rep_index)) {
            return make_error(ErrorCode::Record,
                              "No representative record found for site " +
                                  site_label(sr.get()));
        }

        bcf1_t *src = bcf_sr_get_line(sr.get(), rep_index);
        bcf_hdr_t *rep_hdr = bcf_sr_get_header(sr.get(), rep_index);
        bcf_unpack(src, BCF_UN_STR); // ID + alleles

        bcf_clear(out_rec.get());

        // Remap the header in case the contigs are not in the same order or
        // have different IDs
        out_rec->rid =
            bcf_hdr_name2id(out_hdr.get(), bcf_hdr_id2name(rep_hdr, src->rid));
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
        if (bcf_update_id(out_hdr.get(), out_rec.get(), src->d.id) < 0) {
            return make_error(ErrorCode::Record,
                              site_label(sr.get(), rep_index) +
                                  ": Failed to update ID for record.");
        }

        // Update the alleles and check for success.
        if (bcf_update_alleles(out_hdr.get(), out_rec.get(),
                               const_cast<const char **>(src->d.allele),
                               src->n_allele) < 0) {
            return make_error(ErrorCode::Record,
                              site_label(sr.get(), rep_index) +
                                  ": Failed to update alleles for record.");
        }

        // Set the FILTER field for the output record
        if (auto r =
                set_filters(out_hdr.get(), out_rec.get(), result, *out_ids);
            !r) {
            return std::unexpected(
                with_context(r.error(), site_label(sr.get(), rep_index)));
        }

        // Set the INFO fields for the output record
        if (auto r = set_output_info(out_hdr.get(), out_rec.get(), counts);
            !r) {
            return std::unexpected(
                with_context(r.error(), site_label(sr.get(), rep_index)));
        }

        if (result.pass()) {
            // Write out_rec to output
            if (bcf_write(out_vcf.get(), out_hdr.get(), out_rec.get()) < 0) {
                return make_error(ErrorCode::IO, "Failed to write VCF record.");
            }
        } else {
            if (write_fail_vcf) {
                if (bcf_write(fail_vcf.get(), out_hdr.get(), out_rec.get()) <
                    0) {
                    return make_error(ErrorCode::IO,
                                      "Failed to write failing VCF record.");
                }
            }
        }
    }

    int retval = hts_close(out_vcf.release());
    if (retval < 0) {
        return make_error(ErrorCode::IO,
                          "Failed to close output VCF file with error code " +
                              std::to_string(retval));
    }
    if (write_fail_vcf) {
        int retval = hts_close(fail_vcf.release());
        if (retval < 0) {
            return make_error(
                ErrorCode::IO,
                "Failed to close failing VCF file with error code " +
                    std::to_string(retval));
        }
    }
    return {};
}

std::string command_line_string(int argc, char **argv) {
    std::string command_line = argv[0];
    for (int i = 1; i < argc; ++i) {
        command_line += " " + std::string(argv[i]);
    }
    return command_line;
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
