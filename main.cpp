#include <cstdint>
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

    // Make a combined header from the inputs to use as a base for the output
    // header(s)
    auto src_hdr = merge_headers(*inputs);
    if (!src_hdr) {
        return std::unexpected(src_hdr.error());
    }

    // Determine the right format code to use in the BCF writer
    // e.g., "wz" for compressed VCF
    auto write_mode_r = hts_write_mode(config.format);
    if (!write_mode_r) {
        return std::unexpected(with_context(
            write_mode_r.error(), "Failed to determine output write mode"));
    }
    std::string write_mode = *write_mode_r;

    // Outputs
    std::optional<SitesOutput> sites;
    std::optional<MergedOutput> merged;

    if (!config.pass_output_vcf.empty() || !config.fail_output_vcf.empty()) {
        auto sites_hdr_r =
            make_sites_only_header((*src_hdr).get(), config, command_line);
        if (!sites_hdr_r) {
            return std::unexpected(sites_hdr_r.error());
        }
        auto pass_r = open_optional_output(config.pass_output_vcf, write_mode,
                                           sites_hdr_r->get());
        if (!pass_r) {
            return std::unexpected(pass_r.error());
        }
        std::optional<OutputFile> pass_out = std::move(*pass_r);

        auto fail_r = open_optional_output(config.fail_output_vcf, write_mode,
                                           sites_hdr_r->get());
        if (!fail_r) {
            return std::unexpected(fail_r.error());
        }
        std::optional<OutputFile> fail_out = std::move(*fail_r);
        sites = SitesOutput{std::move(*sites_hdr_r),
                            RecPtr(bcf_init(), bcf_destroy),
                            std::move(pass_out), std::move(fail_out)};
    }

    if (!config.merged_output_vcf.empty()) {
        auto merged_hdr_r = make_merged_samples_header(
            src_hdr->get(), config, command_line, inputs->header_infos);
        if (!merged_hdr_r) {
            return std::unexpected(merged_hdr_r.error());
        }

        auto merged_out_r = open_output(config.merged_output_vcf, write_mode,
                                        merged_hdr_r->get());
        if (!merged_out_r) {
            return std::unexpected(merged_out_r.error());
        }

        merged = MergedOutput{std::move(*merged_hdr_r),
                              RecPtr(bcf_init(), bcf_destroy),
                              std::move(*merged_out_r)};
    }

    FormatBuffer<int32_t> ad_buffer; // Buffer to hold AD values
    FormatBuffer<float> af_buffer;   // Buffer to hold AF values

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

        // Count the number of samples that have the relevant flags set from
        // among the samples that have sufficient ALT read depth
        SiteCounts counts = count_site_flags(sr, layout, inputs->header_infos,
                                             config, ad_buffer);

        // Decide whether this site passes or fails based on the counts and
        // config
        SiteResult result = decide_pass_fail(counts, config);

        if (config.skip_missing && result.fail_reasons & REASON_MISSING) {
            continue;
        }

        if (config.skip_low_alt && result.fail_reasons & REASON_LOW_ALT) {
            continue;
        }

        // Choose the representative record and store its index
        auto rep = representative_reader(sr, counts, layout);
        if (!rep) {
            return std::unexpected(with_context(rep.error(), site_label(sr)));
        }

        if (sites) {
            // Build the output record. Set the FILTER and INFO fields based on
            // the SiteResult
            if (auto r = build_output_record(sites->rec.get(), sites->header,
                                             sr, *rep, result);
                !r) {
                return std::unexpected(
                    with_context(r.error(), site_label(sr, *rep)));
            }

            // Write out_rec to output
            auto &target = result.pass() ? sites->pass : sites->fail;
            if (target) {
                if (auto r = write_record(*target, sites->header.get(),
                                          sites->rec.get());
                    !r) {
                    return std::unexpected(
                        with_context(r.error(), site_label(sr, *rep)));
                }
            }
        }

        if (merged) {
            // Build the output record. Set the FILTER and INFO fields based on
            // the SiteResult
            if (auto r = build_output_record(merged->rec.get(), merged->header,
                                             sr, *rep, result);
                !r) {
                return std::unexpected(
                    with_context(r.error(), site_label(sr, *rep)));
            }

            if (auto r =
                    set_merged_format(*merged, sr, layout, inputs->header_infos,
                                      result.counts, ad_buffer, af_buffer);
                !r) {
                return std::unexpected(
                    with_context(r.error(), site_label(sr, *rep)));
            }

            // Write out_rec to output
            if (auto r = write_record(merged->file, merged->header.get(),
                                      merged->rec.get());
                !r) {
                return std::unexpected(
                    with_context(r.error(), site_label(sr, *rep)));
            }
        }
    }
    // Check for errors
    if (sr->errnum) {
        return make_error(ErrorCode::IO,
                          "Error reading input VCF files: " +
                              std::string(bcf_sr_strerror(sr->errnum)));
    }

    // Close files
    if (sites) {
        for (auto *out : {&sites->pass, &sites->fail}) {
            if (*out) {
                auto r = close_output(**out);
                if (!r) {
                    return std::unexpected(r.error());
                }
            }
        }
    }

    if (merged) {
        auto r = close_output(merged->file);
        if (!r) {
            return std::unexpected(r.error());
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
