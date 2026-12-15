#include "input.hpp"

int find_filter_id(const bcf_hdr_t *hdr, const char *filter_name) {
    int id = bcf_hdr_id2int(hdr, BCF_DT_ID, filter_name);
    // Return -1 if not found
    return bcf_hdr_idinfo_exists(hdr, BCF_HL_FLT, id) ? id : -1;
}

FilterPositions cache_filter_positions(bcf_hdr_t *hdr) {
    int map_qual_idx = find_filter_id(hdr, "map_qual");
    int orientation_idx = find_filter_id(hdr, "orientation");
    int strand_bias_idx = find_filter_id(hdr, "strand_bias");

    return {map_qual_idx, orientation_idx, strand_bias_idx};
}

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
