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

        // Count the number of samples that have the relevant flags set from
        // among the samples that have sufficient ALT read depth
        SiteCounts counts = count_site_flags(sr, layout, inputs->header_infos,
                                             config, ad_buffer);

        // Decide whether this site passes or fails based on the counts and
        // config
        SiteResult result = decide_pass_fail(counts, config);

        // Choose the representative record and store its index
        auto rep = representative_reader(sr, counts, layout);
        if (!rep) {
            return std::unexpected(with_context(rep.error(), site_label(sr)));
        }

        // Build the output record. Set the FILTER and INFO fields based on the
        // SiteResult
        if (auto r = build_output_record(out_rec.get(), hdr->get(), *out_ids,
                                         sr, *rep, result);
            !r) {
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
    // Check for errors
    if (sr->errnum) {
        return std::unexpected(make_error(
            ErrorCode::IO, "Error reading input VCF files: " +
                               std::string(bcf_sr_strerror(sr->errnum))));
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
