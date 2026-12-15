#include <cstdlib>
#include <cstring>
#include <ctime>
#include <htslib/hts.h>
#include <htslib/synced_bcf_reader.h>
#include <htslib/vcf.h>
#include <iostream>
#include <optional>
#include <string>
#include <vector>

#include "config.hpp"
#include "htslib_util.hpp"
#include "input.hpp"
#include "output.hpp"
#include "site.hpp"

int main(int argc, char **argv) {
    Config config;
    try {
        config = parse_args(argc, argv);
    } catch (const std::exception &e) {
        std::cerr << "Error parsing command line arguments: " << e.what()
                  << std::endl;
        return 1;
    }
#ifdef DEBUG_BUILD
    std::cerr << std::boolalpha << "Config arguments:\n"
              << "Whitelist VCF = " << config.whitelist_vcf << "\n"
              << "Blacklist VCF = " << config.blacklist_vcf << "\n"
              << "Sample VCFS:\n";
    for (const auto &filename : config.sample_vcfs) {
        std::cerr << "  " << filename << '\n';
    }
    std::cerr << "minimum depth = " << config.minimum_depth << '\n'
              << "pass output VCF (- means stdout) = " << config.pass_output_vcf
              << '\n'
              << "fail output VCF (empty means no output) = "
              << config.fail_output_vcf << '\n'
              << "output format = " << config.format << '\n'
              << "filtering on map qual? = " << config.filter_on_map_qual
              << '\n'
              << "filtering on orientation? = " << config.filter_on_orientation
              << '\n'
              << "filtering on strand bias? = " << config.filter_on_strand_bias
              << std::endl;
#endif

    // Process the VCF files into a list, including the whitelist and
    // blacklist
    std::vector<std::string> filenames = config.sample_vcfs;
    ReaderLayout layout{static_cast<int>(config.sample_vcfs.size())};

    if (!config.whitelist_vcf.empty()) {
        layout.whitelist = static_cast<int>(filenames.size());
        filenames.push_back(config.whitelist_vcf);
    }

    if (!config.blacklist_vcf.empty()) {
        layout.blacklist = static_cast<int>(filenames.size());
        filenames.push_back(config.blacklist_vcf);
    }

    // Initialize the synced BCF reader
    SrsPtr sr(bcf_sr_init(), bcf_sr_destroy);
    bcf_sr_set_opt(sr.get(), BCF_SR_REQUIRE_IDX);
    bcf_sr_set_opt(sr.get(), BCF_SR_PAIR_LOGIC, BCF_SR_PAIR_EXACT);

    for (const auto &filename : filenames) {
        if (!bcf_sr_add_reader(sr.get(), filename.c_str())) {
            std::cerr << "Failed to open VCF file: " << filename << ": "
                      << bcf_sr_strerror(sr->errnum) << std::endl;
            return 1;
        }
    }

    // Make a combined header for the output.
    HdrPtr merged(bcf_hdr_dup(bcf_sr_get_header(sr.get(), 0)), bcf_hdr_destroy);
    if (!merged) {
        std::cerr << "Failed to duplicate header from first input VCF "
                  << filenames[0] << " for output VCF" << std::endl;
        return 1;
    }

    for (int i = 1; i < layout.n_samples; ++i) {
        if (!bcf_hdr_merge(merged.get(), bcf_sr_get_header(sr.get(), i))) {
            std::cerr << "Failed to merge header from input VCF "
                      << filenames[i] << " for output VCF" << std::endl;
            return 1;
        }
    }

    // Also add the whitelist header, if present
    if (layout.whitelist) {
        if (!bcf_hdr_merge(merged.get(),
                           bcf_sr_get_header(sr.get(), *layout.whitelist))) {
            std::cerr << "Failed to merge header from whitelist VCF "
                      << filenames[*layout.whitelist] << " for output VCF"
                      << std::endl;
            return 1;
        }
    }

    // Sites only; drop samples, INFO and FORMAT
    HdrPtr out_hdr = build_sites_header(merged.get());
    if (!out_hdr) {
        return 1;
    }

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

    auto command_line = "##mutect_filterCommandLine=" + std::string(argv[0]);
    for (int i = 1; i < argc; ++i) {
        command_line += " " + std::string(argv[i]);
    }

    command_line += ("; Date=" + current_time_string());

    header_lines.push_back(command_line);

    std::string param_line = "##mutect_filterParameters=";
    param_line += "minimum_depth=" + std::to_string(config.minimum_depth);
    param_line += ";filter_on_map_qual=" +
                  std::string(config.filter_on_map_qual ? "true" : "false");
    param_line += ";filter_on_orientation=" +
                  std::string(config.filter_on_orientation ? "true" : "false");
    param_line += ";filter_on_strand_bias=" +
                  std::string(config.filter_on_strand_bias ? "true" : "false");

    header_lines.push_back(param_line);

    if (!append_header_lines(out_hdr.get(), header_lines)) {
        return 1;
    }

    if (bcf_hdr_sync(out_hdr.get()) < 0) {
        std::cerr << "Failed to sync output header" << std::endl;
        return 1;
    }

    // Get the FILTER field indices
    auto out_ids = cache_output_filter_ids(out_hdr.get());
    if (!out_ids) {
        std::cerr << "Failed to cache output filter IDs" << std::endl;
        return 1;
    }

    // Set up an output VCF to write to either a file or stdout, depending
    // on the config
    const std::string output_mode =
        hts_write_mode(config.format); // e.g., "wz" for compressed VCF
    HtsFilePtr out_vcf(
        hts_open(config.pass_output_vcf.c_str(), output_mode.c_str()),
        hts_close);

    if (!out_vcf) {
        std::cerr << "Failed to open output VCF file." << std::endl;
        return 1;
    }

    if (bcf_hdr_write(out_vcf.get(), out_hdr.get()) < 0) {
        std::cerr << "Error: Failed to write VCF header.\n";
        return 1;
    }

    // Set up an output VCF for failing variants if specified, with the file
    // format specified in the config
    HtsFilePtr fail_vcf(nullptr, hts_close);
    const bool write_fail_vcf = !config.fail_output_vcf.empty();
    if (write_fail_vcf) {
        fail_vcf.reset(
            hts_open(config.fail_output_vcf.c_str(), output_mode.c_str()));
        if (!fail_vcf || bcf_hdr_write(fail_vcf.get(), out_hdr.get()) < 0) {
            std::cerr << "Error: Failed to write failing VCF header.\n";
            return 1;
        }
    }

    // PER FILE HEADER LOOP
    // Get the number of samples in each file
    // Get the FILTER positions of our favourite filters
    auto header_infos = process_headers(sr.get(), layout.n_samples);

    HtsBuffer ad_buffer; // Buffer to hold AD values

    RecPtr out_rec(bcf_init(), bcf_destroy);

    // LOOP OVER RECORDS
    while (bcf_sr_next_line(sr.get())) {
        // Check all samples are biallelic, otherwise exit with an error
        if (!all_biallelic(sr.get(), layout)) {
            return 1;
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
            std::cerr << "Error: No representative record found for position "
                      << result.counts.position << std::endl;
            return 1;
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
            std::cerr << "Error: Contig " << bcf_hdr_id2name(rep_hdr, src->rid)
                      << " not found in output header." << std::endl;
            return 1;
        }
        out_rec->pos = src->pos;
        bcf_float_set_missing(out_rec->qual);

        // Update the ID with a check for success. d.id is a char* for the
        // ID field.
        if (bcf_update_id(out_hdr.get(), out_rec.get(), src->d.id) < 0) {
            std::cerr << "Error: Failed to update ID for record at position "
                      << out_rec->pos + 1 << std::endl;
            return 1;
        }

        // Update the alleles and check for success.
        if (bcf_update_alleles(out_hdr.get(), out_rec.get(),
                               const_cast<const char **>(src->d.allele),
                               src->n_allele) < 0) {
            std::cerr << "Error: Failed to update alleles for record at "
                      << out_rec->pos + 1 << std::endl;
            return 1;
        }

        if (set_filters(out_hdr.get(), out_rec.get(), result, *out_ids) != 0) {
            return 1;
        }

        if (set_output_info(out_hdr.get(), out_rec.get(), counts) != 0) {
            return 1;
        }

        if (result.pass()) {
#ifdef DEBUG_BUILD
            std::cerr << "DEBUG: Position " << out_rec->pos + 1
                      << " passes all filters.\n";
#endif
            // Write out_rec to output
            if (bcf_write(out_vcf.get(), out_hdr.get(), out_rec.get()) < 0) {
                std::cerr << "Error: Failed to write VCF record.\n";
                return 1;
            }
        } else {
            if (write_fail_vcf) {
                if (bcf_write(fail_vcf.get(), out_hdr.get(), out_rec.get()) <
                    0) {
                    std::cerr << "Error: Failed to write failing VCF "
                                 "record.\n";
                    return 1;
                }
            }
#ifdef DEBUG_BUILD
            bool map_qual_ok = (result.fail_reasons & REASON_MAP_QUAL) == 0;
            bool orientation_ok =
                (result.fail_reasons & REASON_ORIENTATION) == 0;
            bool strand_bias_ok =
                (result.fail_reasons & REASON_STRAND_BIAS) == 0;
            std::cerr << std::boolalpha << "DEBUG: FAIL: Position "
                      << out_rec->pos + 1
                      << " fails filters. map_qual_ok=" << map_qual_ok
                      << ", orientation_ok=" << orientation_ok
                      << ", strand_bias_ok=" << strand_bias_ok << std::endl;
#endif
        }
    }
    int retval = hts_close(out_vcf.release());
    if (retval < 0) {
        std::cerr << "Error: Failed to close output VCF file with error code "
                  << retval << std::endl;
        return 1;
    }
    if (write_fail_vcf) {
        int retval = hts_close(fail_vcf.release());
        if (retval < 0) {
            std::cerr << "Error: Failed to close failing VCF file with "
                         "error code "
                      << retval << std::endl;
            return 1;
        }
    }
    return 0;
}
