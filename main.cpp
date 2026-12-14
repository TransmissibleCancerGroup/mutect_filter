#include <array>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <htslib/hts.h>
#include <htslib/synced_bcf_reader.h>
#include <htslib/vcf.h>
#include <iomanip>
#include <iostream>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "CLI11.hpp"

using HdrPtr = std::unique_ptr<bcf_hdr_t, decltype(&bcf_hdr_destroy)>;

struct FilterPositions {
    int map_qual_idx;
    int orientation_idx;
    int strand_bias_idx;
};

static int find_filter_id(const bcf_hdr_t *hdr, const char *filter_name) {
    int id = bcf_hdr_id2int(hdr, BCF_DT_ID, filter_name);
    // Return -1 if not found
    return bcf_hdr_idinfo_exists(hdr, BCF_HL_FLT, id) ? id : -1;
}

/*
  cache_filter_positions
  --
    This is a helper function to cache the header dictionary IDs in which to
    find the MAPQUAL, ORIENTATION and STRANDBIAS flags.

    hdr     pointer to a vcf header file

    returns: FilterPositions struct containing IDs of each filter flag
 */
FilterPositions cache_filter_positions(bcf_hdr_t *hdr) {
    int map_qual_idx = find_filter_id(hdr, "map_qual");
    int orientation_idx = find_filter_id(hdr, "orientation");
    int strand_bias_idx = find_filter_id(hdr, "strand_bias");

    return {map_qual_idx, orientation_idx, strand_bias_idx};
}

/*
  HeaderInfo
  --
    Brief summary of the information contained in a VCF header:
    sample names, number of samples and the positions of the pertinent flags
    (see FilterPositions)
 */
struct HeaderInfo {
    std::vector<std::string> sample_names;
    int number_of_samples;
    FilterPositions filter_positions;
};

/*
  process_headers
  --
    Extract header info from a list of input VCF files.

    sr - pointer to a struct representing the set of opened files
    nfiles - number of input files, not including the whitelist or blacklist

    returns: vector of HeaderInfo, one per reader in sr, up to nfiles
 */
std::vector<HeaderInfo> process_headers(bcf_srs_t *sr, const int nfiles) {
    std::vector<HeaderInfo> header_infos(nfiles);

    for (int i = 0; i < nfiles; ++i) {
        bcf_hdr_t *hdr = sr->readers[i].header;
        int n_samples = bcf_hdr_nsamples(hdr);
        header_infos[i].number_of_samples = n_samples;

        for (int j = 0; j < n_samples; ++j) {
            const char *sample_name = hdr->samples[j];
            header_infos[i].sample_names.push_back(sample_name);
        }

        auto positions = cache_filter_positions(hdr);
        if (positions.map_qual_idx < 0) {
            std::cerr << "WARN: 'map_qual' filter not found in header of file "
                      << sr->readers[i].fname << std::endl;
        }
        if (positions.orientation_idx < 0) {
            std::cerr
                << "WARN: 'orientation' filter not found in header of file "
                << sr->readers[i].fname << std::endl;
        }
        if (positions.strand_bias_idx < 0) {
            std::cerr
                << "WARN: 'strand_bias' filter not found in header of file "
                << sr->readers[i].fname << std::endl;
        }
        header_infos[i].filter_positions = positions;
    }
    return header_infos;
}

/*
  HtsBuffer
  --
    A wrapper around an array of integers.
    Used to store filter IDs for filtering VCF records

  Notes:
  Because HTSlib allocates this buffer, for memory safety all copy operations
  are deleted.
 */
class HtsBuffer {
  private:
    int32_t *data = nullptr;
    int capacity = 0;
    int size = 0;

  public:
    HtsBuffer() = default;
    HtsBuffer(const HtsBuffer &) = delete; // Disable copy constructor
    HtsBuffer &operator=(const HtsBuffer &) = delete; // Disable copy assignment

    HtsBuffer(HtsBuffer &&other) noexcept
        : data(other.data), capacity(other.capacity), size(other.size) {
        other.data = nullptr;
        other.capacity = 0;
        other.size = 0;
    }

    HtsBuffer &operator=(HtsBuffer &&other) noexcept {
        if (this != &other) {
            if (data) {
                free(data);
            }
            data = other.data;
            capacity = other.capacity;
            size = other.size;
            other.data = nullptr;
            other.capacity = 0;
            other.size = 0;
        }
        return *this;
    }

    ~HtsBuffer() { free(data); }

    int fetch(bcf_hdr_t *header, bcf1_t *rec) {
        int ret = bcf_get_format_int32(header, rec, "AD", &data, &capacity);
        if (ret < 0) {
            std::cerr << "WARN: Failed to get FORMAT/AD for record at position "
                      << rec->pos + 1 << std::endl;
            return -1; // Return -1 on failure
        }
        size = ret;  // Store the number of AD values fetched
        return size; // Return the number of AD values fetched
    }

    int get_size() const { return size; }
    int get_capacity() const { return capacity; }

    int32_t &operator[](int index) {
        if (index >= size || index < 0) {
            throw std::out_of_range("HtsBuffer[]: Index out of bounds");
        }
        return data[index];
    }

    const int32_t &operator[](int index) const {
        if (index >= size || index < 0) {
            throw std::out_of_range("HtsBuffer[]: Index out of bounds");
        }
        return data[index];
    }
};

/*
  get_alt_allele_depth
  --
    Extracts the Allele Read Depth information into an HtsBuffer

    header: pointer to the htslib VCF/BCF header struct
    reci: pointer the current record being queried
    header_info: summary info about the VCF file (constant reference)
    ad_buffer: HtsBuffer which will be modified to store the ALT allele depth
    (mutable reference)

    returns: The ALT allele depth value as an int32
 */
int32_t get_alt_allele_depth(bcf_hdr_t *header, bcf1_t *reci,
                             const HeaderInfo &header_info,
                             HtsBuffer &ad_buffer) {

    // Extract the Allele Depth (AD) values - populates an array of int values
    // for each allele in each sample
    int ret = ad_buffer.fetch(header, reci);

    if (ret < 0) {
        std::cerr << "WARN: Failed to get FORMAT/AD" << std::endl;
        return bcf_int32_missing; // Return missing value if AD extraction fails
    }

    // Sanity check of the data extraction
    int nsamples = header_info.number_of_samples;
    if (ret != nsamples * reci->n_allele) { // Expected number of AD values is
                                            // // n_samples * n_allele
        std::cerr << "WARN: Number of AD values (" << ret
                  << ") does not match expected (" << nsamples * reci->n_allele
                  << ")" << std::endl;
        return bcf_int32_missing; // Return missing value if AD extraction fails
    }

    // Indexing into the AD array to get the last sample's ALT allele depth
    int target_allele = 1;            // Want the ALT allele of a biallelic site
    int target_sample = nsamples - 1; // Want the last sample
    int index = target_sample * reci->n_allele + target_allele;

    if (index < 0 || index > ret - 1) {
        std::cerr << "WARN: Expected index (" << index
                  << ") is out of bounds for AD values array of size " << ret
                  << std::endl;
        return bcf_int32_missing; // Return missing value if index is out of
                                  // bounds
    }

    if (index != ret - 1) {
        std::cerr << "WARN: Expected index (" << index
                  << ") does not match the last index (" << ret - 1
                  << ") for AD values array of size " << ret << std::endl;
        return bcf_int32_missing; // Return missing value if index does not
                                  // match last index
    }

    return ad_buffer[index];
}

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

std::string hts_write_mode(const std::string &format) {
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

struct ReaderLayout {
    int n_samples = 0;
    std::optional<int> whitelist;
    std::optional<int> blacklist;
};

enum FailReason : unsigned {
    REASON_MISSING = 1u << 0,
    REASON_LOW_ALT = 1u << 1,
    REASON_MAP_QUAL = 1u << 2,
    REASON_STRAND_BIAS = 1u << 3,
    REASON_ORIENTATION = 1u << 4,
};

struct SiteCounts {
    int sample_index = -1;
    int considered = 0;
    int map_qual_count = 0;
    int orientation_count = 0;
    int strand_bias_count = 0;
    hts_pos_t position = -1;
};

struct SiteResult {
    SiteCounts counts;
    unsigned fail_reasons;
    bool pass() const { return fail_reasons == 0; }
    SiteResult() = delete;
    SiteResult(const SiteCounts &counts_, unsigned fail_reasons_)
        : counts(counts_), fail_reasons(fail_reasons_) {}
};

struct OutputFilter {
    unsigned reason;
    const char *id; // has to be const char*, not string, for constexpr
    const char *description;
};

constexpr OutputFilter OUTPUT_FILTERS[] = {
    {REASON_MISSING, "missing", "No sample data available for this site"},
    {REASON_LOW_ALT, "low_alt_count",
     "No samples with sufficient ALT read depth"},
    {REASON_MAP_QUAL, "map_qual",
     "Too many samples failed the map quality filter"},
    {REASON_STRAND_BIAS, "strand_bias",
     "Too many samples failed the strand bias filter"},
    {REASON_ORIENTATION, "orientation",
     "Too many samples failed the orientation filter"}};
constexpr size_t N_OUTPUT_FILTERS = std::size(OUTPUT_FILTERS);

struct OutputFilterIds {
    int pass;
    std::array<int, N_OUTPUT_FILTERS> ids;
};

std::optional<OutputFilterIds> cache_output_filter_ids(bcf_hdr_t *hdr) {
    OutputFilterIds filter_ids;
    filter_ids.pass = find_filter_id(hdr, "PASS");
    if (filter_ids.pass < 0) {
        std::cerr << "PASS filter not found in output header." << std::endl;
        return std::nullopt;
    }
    for (size_t i = 0; i < N_OUTPUT_FILTERS; ++i) {
        filter_ids.ids[i] = find_filter_id(hdr, OUTPUT_FILTERS[i].id);
        if (filter_ids.ids[i] < 0) {
            std::cerr << "Output filter '" << std::string(OUTPUT_FILTERS[i].id)
                      << "' not found in output header." << std::endl;
            return std::nullopt;
        }
    }
    return filter_ids;
}

int set_filters(bcf_hdr_t *out_hdr, bcf1_t *out_rec, const SiteResult &result,
                const OutputFilterIds &out_ids) {
    // Add our own filters to the output record
    std::array<int, N_OUTPUT_FILTERS> flt{};
    int n = 0;
    for (size_t k = 0; k < N_OUTPUT_FILTERS; ++k) {
        if (result.fail_reasons & OUTPUT_FILTERS[k].reason) {
            flt[n++] = out_ids.ids[k];
        }
    }
    if (n == 0) {
        flt[n++] = out_ids.pass;
    }
    if (bcf_update_filter(out_hdr, out_rec, flt.data(), n) < 0) {
        std::cerr << "Error: Failed to update FILTER for record at position "
                  << out_rec->pos + 1 << std::endl;
        return 1;
    }
    return 0;
}

SiteResult decide_pass_fail(const SiteCounts &counts, const Config &config) {
#ifdef DEBUG_BUILD
    float threshold_dbg = static_cast<float>(counts.considered) / 2.0;
    std::cerr << "DEBUG: Position " << counts.position << " considered in "
              << counts.considered
              << " files. map_qual_count=" << counts.map_qual_count
              << ", orientation_count=" << counts.orientation_count
              << ", strand_bias_count=" << counts.strand_bias_count
              << ", threshold=" << threshold_dbg << std::endl;
#endif
    SiteResult result = {counts, 0};

    if (counts.sample_index < 0) {
        result.fail_reasons = REASON_MISSING;
        return result;
    }
    if (counts.considered == 0) {
        result.fail_reasons = REASON_LOW_ALT;
        return result;
    }
    if (config.filter_on_map_qual &&
        2 * counts.map_qual_count >= counts.considered) {
        result.fail_reasons |= REASON_MAP_QUAL;
    }
    if (config.filter_on_orientation &&
        2 * counts.orientation_count >= counts.considered) {
        result.fail_reasons |= REASON_ORIENTATION;
    }
    if (config.filter_on_strand_bias &&
        2 * counts.strand_bias_count >= counts.considered) {
        result.fail_reasons |= REASON_STRAND_BIAS;
    }
    return result;
}

SiteCounts count_site_flags(bcf_srs_t *sr, const ReaderLayout &layout,
                            const std::vector<HeaderInfo> &header_infos,
                            const Config &config, HtsBuffer &ad_buffer) {
    SiteCounts counts;

    for (int i = 0; i < layout.n_samples; ++i) {
        if (!bcf_sr_has_line(sr, i)) {
            continue;
        }

        // Allocation of reci is owned by bcf_srs_t, so no need to free it
        // manually
        bcf1_t *reci = bcf_sr_get_line(sr, i);

        if (counts.sample_index < 0) {
            counts.sample_index = i;
        }
        counts.position = reci->pos + 1; // Store the 1-based position

        // Extract the Allele Depth (AD) values - populates an array
        // of int values for each allele in each sample
        int32_t last_alt_ad = get_alt_allele_depth(sr->readers[i].header, reci,
                                                   header_infos[i], ad_buffer);
        if (last_alt_ad == bcf_int32_missing) {
            std::cerr << "WARN: Last AD value is missing for file: "
                      << sr->readers[i].fname << std::endl;
        }
        if (last_alt_ad >= config.minimum_depth) {
#ifdef DEBUG_BUILD
            std::cerr << "DEBUG: Last AD value for file "
                      << sr->readers[i].fname << " at position "
                      << reci->pos + 1 << " is " << last_alt_ad << ".\n";
#endif
            // Can extract flags for this row
            counts.considered++;

            // Unpack this record's filter fields
            bcf_unpack(reci, BCF_UN_FLT);

            const auto &fp = header_infos[i].filter_positions;

            for (int j = 0; j < reci->d.n_flt; ++j) {
                int filter_id = reci->d.flt[j];
                if (filter_id == fp.map_qual_idx) {
#ifdef DEBUG_BUILD
                    std::cerr << "DEBUG: Found map_qual filter in file "
                              << sr->readers[i].fname << " at position "
                              << reci->pos + 1 << ".\n";
#endif
                    counts.map_qual_count++;
                } else if (filter_id == fp.orientation_idx) {
#ifdef DEBUG_BUILD
                    std::cerr << "DEBUG: Found orientation filter "
                                 "in file "
                              << sr->readers[i].fname << " at position "
                              << reci->pos + 1 << ".\n";
#endif
                    counts.orientation_count++;
                } else if (filter_id == fp.strand_bias_idx) {
#ifdef DEBUG_BUILD
                    std::cerr << "DEBUG: Found strand_bias filter "
                                 "in file "
                              << sr->readers[i].fname << " at position "
                              << counts.position << ".\n";
#endif
                    counts.strand_bias_count++;
                }
            }
        }
#ifdef DEBUG_BUILD
        else {
            std::cerr << "DEBUG: Last AD value for file "
                      << sr->readers[i].fname << " at position "
                      << counts.position << " is " << last_alt_ad
                      << ", not considered.\n";
        }
#endif
    }

    return counts;
}

/*
  Validate input - check for a given site that the samples are all biallelic
 */
bool all_biallelic(bcf_srs_t *sr, const ReaderLayout &layout) {
    // Input validation step
    for (int i = 0; i < layout.n_samples; ++i) {
        if (!bcf_sr_has_line(sr, i)) {
            continue;
        }
        bcf1_t *r = bcf_sr_get_line(sr, i);
        // Assuming the input files are biallelic, so exit with an error
        // the are more than just a single REF and ALT allele
        if (r->n_allele > 2) {
            std::cerr << "FATAL ERROR: record in file " << sr->readers[i].fname
                      << " has more than 2 alleles." << std::endl;
            auto hdr = bcf_sr_get_header(sr, i);
            auto chrom = bcf_hdr_id2name(hdr, r->rid);
            std::cerr << chrom << ":" << r->pos + 1 << " has " << r->n_allele
                      << " alleles." << std::endl;
            return false;
        }
    }
    return true;
}

struct OutputInfo {
    const char *id;
    const char *description;
    int SiteCounts::*field;
};

constexpr OutputInfo OUTPUT_INFO[] = {
    {"considered",
     "Number of samples whose ALT read depth was above the minimum threshold",
     &SiteCounts::considered},
    {"map_qual_count",
     "Number of considered samples carrying Mutect2's map_qual filter",
     &SiteCounts::map_qual_count},
    {"orientation_count",
     "Number of considered samples carrying Mutect2's orientation filter",
     &SiteCounts::orientation_count},
    {"strand_bias_count",
     "Number of considered samples carrying Mutect2's strand_bias filter",
     &SiteCounts::strand_bias_count}};
constexpr size_t N_OUTPUT_INFO = std::size(OUTPUT_INFO);

int set_output_info(bcf_hdr_t *out_hdr, bcf1_t *out_rec,
                    const SiteCounts &counts) {

    for (size_t k = 0; k < N_OUTPUT_INFO; ++k) {
        int32_t value = counts.*(OUTPUT_INFO[k].field);
        if (bcf_update_info_int32(out_hdr, out_rec, OUTPUT_INFO[k].id, &value,
                                  1) < 0) {
            std::cerr << "Error: Failed to update INFO field '"
                      << OUTPUT_INFO[k].id << "' for record at position "
                      << out_rec->pos + 1 << std::endl;
            return 1;
        }
    }
    return 0;
}

bool append_header_lines(bcf_hdr_t *out_hdr,
                         const std::vector<std::string> &lines) {
    for (const auto &line : lines) {
        if (bcf_hdr_append(out_hdr, line.c_str()) < 0) {
            std::cerr << "Failed to append header line: " << line << std::endl;
            return false;
        }
    }
    return true;
}

std::string current_time_string() {
    const auto now = std::chrono::system_clock::now();
    const std::time_t t = std::chrono::system_clock::to_time_t(now);

    std::tm tm{};

#ifdef _WIN32
    localtime_s(&tm, &t);
#else
    localtime_r(&t, &tm);
#endif

    std::ostringstream oss;
    oss << std::put_time(&tm, "%a %b %e %H:%M:%S %Y");
    return oss.str();
}

static bool keep_header_line(const bcf_hrec_t *h) {
    switch (h->type) {
    case BCF_HL_INFO:
    case BCF_HL_FMT:
    case BCF_HL_FLT:
        return false;
    case BCF_HL_GEN:
        return std::strcmp(h->key, "fileformat") != 0 &&
               std::strcmp(h->key, "filtering_status") != 0 &&
               std::strcmp(h->key, "tumor_sample") != 0 &&
               std::strcmp(h->key, "normal_sample") != 0;
    default:
        return true;
    }
}

static HdrPtr build_sites_header(const bcf_hdr_t *src) {
    HdrPtr out(bcf_hdr_init("w"), bcf_hdr_destroy);
    if (!out) {
        std::cerr << "Failed to initialize output header" << std::endl;
        return out;
    }

    for (int i = 0; i < src->nhrec; ++i) {
        bcf_hrec_t *h = src->hrec[i];
        if (!keep_header_line(h)) {
            continue;
        }
        bcf_hrec_t *copy = bcf_hrec_dup(h);
        if (!copy) {
            std::cerr << "Failed to duplicate header line '" << h->key << "'"
                      << std::endl;
            return HdrPtr(nullptr, bcf_hdr_destroy);
        }

        if (bcf_hdr_add_hrec(out.get(), copy) < 0) {
            bcf_hrec_destroy(copy);
            std::cerr << "Failed to add header line '" << h->key << "'"
                      << std::endl;
            return HdrPtr(nullptr, bcf_hdr_destroy);
        }
    }
    return out;
}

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
    std::unique_ptr<bcf_srs_t, decltype(&bcf_sr_destroy)> sr(bcf_sr_init(),
                                                             bcf_sr_destroy);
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
    std::unique_ptr<htsFile, decltype(&hts_close)> out_vcf(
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
    std::unique_ptr<htsFile, decltype(&hts_close)> fail_vcf(nullptr, hts_close);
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

    std::unique_ptr<bcf1_t, decltype(&bcf_destroy)> out_rec(bcf_init(),
                                                            bcf_destroy);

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
                      << bcf_sr_get_line(sr.get(), 0)->pos + 1 << std::endl;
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
