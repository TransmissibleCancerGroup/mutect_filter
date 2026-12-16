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
        auto ad = get_alt_allele_depth(sr->readers[i].header, reci,
                                       header_infos[i], ad_buffer);
        if (!ad) {
            warn(with_context(ad.error(), site_label(sr, i, counts)));
        }
        if (*ad == bcf_int32_missing) {
            std::cerr << "WARN: ALT allele depth fetch returned successfully "
                         "with a result of bcf_int32_missing"
                      << std::endl;
        }

        if (*ad >= config.minimum_depth) {
            // Can extract flags for this row
            counts.considered++;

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
                }
            }
        }
    }

    return counts;
}

SiteResult decide_pass_fail(const SiteCounts &counts, const Config &config) {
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

std::string site_label(bcf_srs_t *sr, int file_index,
                       const SiteCounts &counts) {
    if (file_index < 0 || file_index >= sr->nreaders) {
        return "Invalid file index";
    }
    std::string label = sr->readers[file_index].fname;

    bcf_hdr_t *hdr = sr->readers[file_index].header;
    const char *chrom =
        bcf_hdr_id2name(hdr, bcf_sr_get_line(sr, file_index)->rid);
    label += ": " + std::string(chrom) + ":" + std::to_string(counts.position);
    return label;
}
