#include "site.hpp"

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
