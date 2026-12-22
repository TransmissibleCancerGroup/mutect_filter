#pragma once
#include "config.hpp"
#include "input.hpp"
#include <htslib/hts.h>
#include <htslib/synced_bcf_reader.h>
#include <htslib/vcf.h>

enum FailReason : unsigned {
    REASON_MISSING = 1u << 0,
    REASON_LOW_ALT = 1u << 1,
    REASON_MAP_QUAL = 1u << 2,
    REASON_STRAND_BIAS = 1u << 3,
    REASON_ORIENTATION = 1u << 4,
    REASON_BASE_QUAL = 1u << 5,
    REASON_SLIPPAGE = 1u << 6
};

struct SiteCounts {
    int sample_index = -1;
    int considered = 0;
    int map_qual_count = 0;
    int orientation_count = 0;
    int strand_bias_count = 0;
    int base_qual_count = 0;
    int slippage_count = 0;
    hts_pos_t position = -1;
    std::vector<int32_t> considered_per_sample;
};

struct SiteResult {
    SiteCounts counts;
    unsigned fail_reasons;
    bool pass() const { return fail_reasons == 0; }
    SiteResult() = delete;
    SiteResult(const SiteCounts &counts_, unsigned fail_reasons_)
        : counts(counts_), fail_reasons(fail_reasons_) {}
};

SiteResult decide_pass_fail(SiteCounts counts, const Config &config);

SiteCounts count_site_flags(bcf_srs_t *sr, const ReaderLayout &layout,
                            const std::vector<HeaderInfo> &header_infos,
                            const Config &config,
                            FormatBuffer<int32_t> &ad_buffer);

[[nodiscard]] Result<int> representative_reader(const bcf_srs_t *sr,
                                                const SiteCounts &counts,
                                                const ReaderLayout &layout);
