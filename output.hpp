#pragma once
#include "errors.hpp"
#include "site.hpp"
#include <array>
#include <cstring>
#include <htslib/hts.h>
#include <iterator>
#include <optional>
#include <string>
#include <vector>

struct OutputFile {
    HtsFilePtr handle;
    std::string path;
    htsFile *get() const { return handle.get(); }
};

struct OutputFilter {
    unsigned reason;
    const char *id; // has to be const char*, not string, for constexpr
    const char *description;
};

inline constexpr OutputFilter OUTPUT_FILTERS[] = {
    {REASON_MISSING, "missing", "No sample data available for this site"},
    {REASON_LOW_ALT, "low_alt_count",
     "No samples with sufficient ALT read depth"},
    {REASON_MAP_QUAL, "map_qual",
     "Too many samples failed the map quality filter"},
    {REASON_STRAND_BIAS, "strand_bias",
     "Too many samples failed the strand bias filter"},
    {REASON_ORIENTATION, "orientation",
     "Too many samples failed the orientation filter"},
    {REASON_BASE_QUAL, "base_qual",
     "Too many samples failed the base quality filter"},
    {REASON_SLIPPAGE, "slippage",
     "Too many samples failed the slippage filter"}};
constexpr size_t N_OUTPUT_FILTERS = std::size(OUTPUT_FILTERS);

struct OutputFilterIds {
    int pass;
    std::array<int, N_OUTPUT_FILTERS> ids;
};

struct OutputInfo {
    const char *id;
    const char *description;
    int SiteCounts::*field;
};

inline constexpr OutputInfo OUTPUT_INFO[] = {
    {"considered",
     "Number of samples whose ALT read depth was at least the minimum "
     "threshold",
     &SiteCounts::considered},
    {"map_qual_count",
     "Number of considered samples carrying Mutect2's map_qual filter",
     &SiteCounts::map_qual_count},
    {"orientation_count",
     "Number of considered samples carrying Mutect2's orientation filter",
     &SiteCounts::orientation_count},
    {"strand_bias_count",
     "Number of considered samples carrying Mutect2's strand_bias filter",
     &SiteCounts::strand_bias_count},
    {"base_qual_count",
     "Number of considered samples carrying Mutect2's base_qual filter",
     &SiteCounts::base_qual_count},
    {"slippage_count",
     "Number of considered samples carrying Mutect2's slippage filter",
     &SiteCounts::slippage_count}};
constexpr size_t N_OUTPUT_INFO = std::size(OUTPUT_INFO);

struct OutputHeader {
    HdrPtr header_ptr;
    OutputFilterIds filter_ids;
    bcf_hdr_t *get() const { return header_ptr.get(); }
};

struct SitesOutput {
    OutputHeader header;
    RecPtr rec;
    std::optional<OutputFile> pass;
    std::optional<OutputFile> fail;
};

struct MergedOutput {
    OutputHeader header;
    RecPtr rec;
    OutputFile file;
};

[[nodiscard]] Result<OutputFilterIds> cache_output_filter_ids(bcf_hdr_t *hdr);

[[nodiscard]] Result<> set_filters(bcf_hdr_t *out_hdr, bcf1_t *out_rec,
                                   const SiteResult &result,
                                   const OutputFilterIds &out_ids);

[[nodiscard]] Result<> set_output_info(bcf_hdr_t *out_hdr, bcf1_t *out_rec,
                                       const SiteCounts &counts);

[[nodiscard]] Result<>
append_header_lines(bcf_hdr_t *out_hdr, const std::vector<std::string> &lines);

std::string current_time_string();
std::string command_line_string(int argc, char **argv);

[[nodiscard]] Result<OutputFile>
open_output(const std::string &path, const std::string &mode, bcf_hdr_t *hdr);

[[nodiscard]] Result<std::optional<OutputFile>>
open_optional_output(const std::string &path, const std::string &mode,
                     bcf_hdr_t *hdr);

[[nodiscard]] Result<> write_record(OutputFile &file, bcf_hdr_t *hdr,
                                    bcf1_t *rec);
[[nodiscard]] Result<> close_output(OutputFile &file);

[[nodiscard]] Result<> build_output_record(bcf1_t *out_rec,
                                           const OutputHeader &header,
                                           bcf_srs_t *sr, int rep,
                                           const SiteResult &result);

[[nodiscard]] Result<OutputHeader>
make_sites_only_header(const bcf_hdr_t *input_header, const Config &config,
                       const std::string &command_line);

[[nodiscard]] Result<OutputHeader>
make_merged_samples_header(const bcf_hdr_t *input_header, const Config &config,
                           const std::string &command_line,
                           const std::vector<HeaderInfo> &header_infos);

[[nodiscard]] Result<> set_merged_format(
    MergedOutput &merged, bcf_srs_t *sr, const ReaderLayout &layout,
    const std::vector<HeaderInfo> &header_infos, const SiteCounts &counts,
    FormatBuffer<int32_t> &int_buffer, FormatBuffer<float> &float_buffer);
