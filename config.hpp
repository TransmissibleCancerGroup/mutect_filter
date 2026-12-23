#pragma once
#include "errors.hpp"
#include <string>
#include <vector>

struct Config {
    std::string whitelist_vcf;
    std::string blacklist_vcf;
    std::vector<std::string> sample_vcfs;
    int minimum_depth = 3;
    bool filter_on_map_qual = true;
    bool filter_on_strand_bias = true;
    bool filter_on_orientation = false;
    bool filter_on_base_qual = false;
    bool filter_on_slippage = false;
    std::string pass_output_vcf;
    std::string fail_output_vcf;
    std::string merged_output_vcf;
    std::string format = "v"; // Default output to uncompressed VCF
    bool skip_missing = false;
    bool skip_low_alt = false;
};

Config parse_args(int argc, char **argv);

[[nodiscard]] Result<std::string> hts_write_mode(const std::string &format);
