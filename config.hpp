#pragma once
#include "CLI11.hpp"
#include <string>
#include <vector>

struct Config {
    std::string whitelist_vcf;
    std::string blacklist_vcf;
    std::vector<std::string> sample_vcfs;
    int minimum_depth = 3;
    bool filter_on_map_qual = true;
    bool filter_on_orientation = false;
    bool filter_on_strand_bias = true;
    std::string pass_output_vcf = "-"; // Default to stdout
    std::string fail_output_vcf = "";
    std::string format = "v"; // Default output to uncompressed VCF
};

inline Config parse_args(int argc, char **argv) {
    CLI::App app{"VCF Flag based filtering"};
    Config config;

    app.add_option("-w,--whitelist", config.whitelist_vcf,
                   "Only consider variants present in this whitelist VCF file "
                   "(optional)")
        ->check(CLI::ExistingFile);

    app.add_option(
           "-b,--blacklist", config.blacklist_vcf,
           "Never consider variants present in this blacklist VCF file "
           "(optional). If both a whitelist and blacklist are provided, "
           "the blacklist takes precedence when the same variant is "
           "present in both, i.e. the variant will be skipped.")
        ->check(CLI::ExistingFile);

    app.add_option("inputs", config.sample_vcfs, "Input VCF files")
        ->required()
        ->check(CLI::ExistingFile)
        ->expected(1, -1); // At least one input file

    app.add_option("-d,--minimum-depth", config.minimum_depth,
                   "Minimum ALT read depth threshold to consider a sample "
                   "'active' in the filters (default: 3)")
        ->check(CLI::PositiveNumber);

    app.add_option("-o,--output-pass", config.pass_output_vcf,
                   "Output VCF file for passing variants (default: stdout)");

    app.add_option("-f,--output-fail", config.fail_output_vcf,
                   "Output VCF file for failing variants (optional)");

    app.add_option("-O,--output-type", config.format,
                   "htslib output format (u|b|v|z, default: v)")
        ->check(CLI::IsMember({"u", "b", "v", "z"}));

    app.add_flag(
        "--filter-on-map-qual,!--no-filter-on-map-qual",
        config.filter_on_map_qual,
        "Enable or disable filtering on map qual flag (default: enabled)");
    app.add_flag(
        "--filter-on-orientation,!--no-filter-on-orientation",
        config.filter_on_orientation,
        "Enable or disable filtering on orientation flag (default: disabled)");
    app.add_flag(
        "--filter-on-strand-bias,!--no-filter-on-strand-bias",
        config.filter_on_strand_bias,
        "Enable or disable filtering on strand bias flag (default: enabled)");
    app.set_version_flag("-v,--version", MUTECT_FILTER_VERSION,
                         "Print version information and exit");

    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError &e) {
        std::exit(app.exit(e));
    }

    return config;
}

inline std::string hts_write_mode(const std::string &format) {
    switch (format[0]) {
    case 'u':
        return "wbu"; // uncompressed BCF
    case 'b':
        return "wb"; // compressed BCF
    case 'v':
        return "w"; // uncompressed VCF
    case 'z':
        return "wz"; // compressed VCF
    default:
        throw std::invalid_argument("Invalid output format: " + format);
    }
}
