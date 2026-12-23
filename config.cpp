#include <algorithm>
#include <cstdlib>
#include <filesystem>

#include "CLI11.hpp"
#include "config.hpp"

Config parse_args(int argc, char **argv) {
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

    app.set_version_flag("-v,--version", MUTECT_FILTER_VERSION,
                         "Print version information and exit");

    app.add_flag(
           "--filter-on-map-qual,!--no-filter-on-map-qual",
           config.filter_on_map_qual,
           "Enable or disable filtering on map qual flag (default: enabled)")
        ->group("Filtering");

    app.add_flag(
           "--filter-on-strand-bias,!--no-filter-on-strand-bias",
           config.filter_on_strand_bias,
           "Enable or disable filtering on strand bias flag (default: enabled)")
        ->group("Filtering");

    app.add_flag("--filter-on-orientation,!--no-filter-on-orientation",
                 config.filter_on_orientation,
                 "Enable or disable filtering on orientation flag (default: "
                 "disabled)")
        ->group("Filtering");

    app.add_flag("--filter-on-base-qual,!--no-filter-on-base-qual",
                 config.filter_on_base_qual,
                 "Enable or disable filtering on base qual flag (default: "
                 "disabled)")
        ->group("Filtering");

    app.add_flag("--filter-on-slippage,!--no-filter-on-slippage",
                 config.filter_on_slippage,
                 "Enable or disable filtering on slippage flag (default: "
                 "disabled)")
        ->group("Filtering");

    app.add_flag(
           "--skip-missing,!--no-skip-missing", config.skip_missing,
           "Skip sites that are missing in all samples (default: disabled)")
        ->group("Filtering");

    app.add_flag(
           "--skip-low-alt,!--no-skip-low-alt", config.skip_low_alt,
           "Skip sites that have no samples with ALT read depth above the "
           "minimum threshold (default: disabled)")
        ->group("Filtering");

    app.add_option(
           "-o,--output-pass", config.pass_output_vcf,
           "Output VCF file for passing variants, or '-' for stdout (optional)")
        ->group("Output");

    app.add_option(
           "-f,--output-fail", config.fail_output_vcf,
           "Output VCF file for failing variants, or '-' for stdout (optional)")
        ->group("Output");

    app.add_option("-m,--output-merged", config.merged_output_vcf,
                   "Output VCF file that merges all input samples, keeps their "
                   "genotyping "
                   "data, and annotates all PASS/FAIL sites. '-' can be used "
                   "for stdout "
                   "(optional)")
        ->group("Output");

    app.add_option("-O,--output-type", config.format,
                   "htslib output format (u|b|v|z, default: v)")
        ->check(CLI::IsMember({"u", "b", "v", "z"}))
        ->group("Output");

    app.callback([&]() {
        namespace fs = std::filesystem;
        std::vector<fs::path> outputs;

        for (const auto &output_file :
             {config.pass_output_vcf, config.fail_output_vcf,
              config.merged_output_vcf}) {
            if (!output_file.empty()) {
                outputs.push_back(fs::weakly_canonical(output_file));
            }
        }

        std::sort(outputs.begin(), outputs.end());

        if (std::adjacent_find(outputs.begin(), outputs.end()) !=
            outputs.end()) {
            throw CLI::ValidationError(
                "Output options must specify different files");
        }

        if (outputs.empty()) {
            throw CLI::RequiredError("At least one of -o, -f and -m");
        }
    });

    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError &e) {
        std::exit(app.exit(e));
    }

    return config;
}

Result<std::string> hts_write_mode(const std::string &format) {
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
        // Should be prevented by CLI parser anyway...
        return make_error(ErrorCode::Internal,
                          "Invalid output format: " + format);
    }
}
