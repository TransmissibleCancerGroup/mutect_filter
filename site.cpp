#include "site.hpp"

SiteCounts count_site_flags(bcf_srs_t *sr, const ReaderLayout &layout,
                            const std::vector<HeaderInfo> &header_infos,
                            const Config &config,
                            FormatBuffer<int32_t> &ad_buffer) {
    SiteCounts counts;
    counts.considered_per_sample.assign(layout.n_samples, bcf_int32_missing);

    for (int i = 0; i < layout.n_samples; ++i) {
        if (!bcf_sr_has_line(sr, i)) {
            continue;
        }
        counts.considered_per_sample[i] = 0;

        // Allocation of reci is owned by bcf_srs_t, so no need to free it
        // manually
        bcf1_t *reci = bcf_sr_get_line(sr, i);

        if (counts.sample_index < 0) {
            counts.sample_index = i;
        }
        counts.position = reci->pos + 1; // Store the 1-based position

        // Extract the Allele Depth (AD) values - populates an array
        // of int values for each allele in each sample
        auto ad = get_alt_allele_depth(sr->readers[i].header, reci,
                                       header_infos[i], ad_buffer);
        if (!ad) {
            warn(with_context(ad.error(), site_label(sr, i)));
            continue; // Skip this sample if we can't get the AD value
        }
        if (*ad == bcf_int32_missing) {
            warn(with_context(Error{ErrorCode::Record,
                                    "Missing AD value for sample " +
                                        header_infos[i].sample_names.back()},
                              site_label(sr, i)));
            continue; // Skip this sample if the AD value is missing
        }

        if (*ad >= config.minimum_depth) {
            // Can extract flags for this row
            counts.considered++;
            counts.considered_per_sample[i] = 1;

            // Unpack this record's filter fields
            bcf_unpack(reci, BCF_UN_FLT);

            const auto &fp = header_infos[i].filter_positions;

            for (int j = 0; j < reci->d.n_flt; ++j) {
                int filter_id = reci->d.flt[j];
                if (filter_id == fp.map_qual_idx) {
                    counts.map_qual_count++;
                } else if (filter_id == fp.orientation_idx) {
                    counts.orientation_count++;
                } else if (filter_id == fp.strand_bias_idx) {
                    counts.strand_bias_count++;
                } else if (filter_id == fp.base_qual_idx) {
                    counts.base_qual_count++;
                } else if (filter_id == fp.slippage_idx) {
                    counts.slippage_count++;
                }
            }
        }
    }
    return counts;
}

SiteResult decide_pass_fail(SiteCounts counts, const Config &config) {
    SiteResult result = {std::move(counts), 0};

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
    if (config.filter_on_base_qual &&
        2 * counts.base_qual_count >= counts.considered) {
        result.fail_reasons |= REASON_BASE_QUAL;
    }
    if (config.filter_on_slippage &&
        2 * counts.slippage_count >= counts.considered) {
        result.fail_reasons |= REASON_SLIPPAGE;
    }
    return result;
}

Result<int> representative_reader(const bcf_srs_t *sr, const SiteCounts &counts,
                                  const ReaderLayout &layout) {
    if (counts.sample_index >= 0) {
        return counts.sample_index;
    }
    if (layout.whitelist && bcf_sr_has_line(sr, *layout.whitelist)) {
        return *layout.whitelist;
    }
    return make_error(ErrorCode::Internal,
                      "No representative reader found: no sample has a record "
                      "and no whitelist record is present");
}
