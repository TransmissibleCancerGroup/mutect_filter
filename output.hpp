#pragma once
#include "site.hpp"
#include <array>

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
     "Too many samples failed the orientation filter"}};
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
     &SiteCounts::strand_bias_count}};
constexpr size_t N_OUTPUT_INFO = std::size(OUTPUT_INFO);

std::optional<OutputFilterIds> cache_output_filter_ids(bcf_hdr_t *hdr);

int set_filters(bcf_hdr_t *out_hdr, bcf1_t *out_rec, const SiteResult &result,
                const OutputFilterIds &out_ids);

int set_output_info(bcf_hdr_t *out_hdr, bcf1_t *out_rec,
                    const SiteCounts &counts);

bool append_header_lines(bcf_hdr_t *out_hdr,
                         const std::vector<std::string> &lines);

std::string current_time_string();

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

HdrPtr build_sites_header(const bcf_hdr_t *src);
