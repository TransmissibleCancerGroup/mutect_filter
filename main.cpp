#include <htslib/synced_bcf_reader.h>
#include <htslib/vcf.h>
#include <htslib/hts.h>
#include <iostream>
#include <print>
#include <string>
#include <vector>

bool exact_match(bcf1_t *rec1, bcf1_t *rec2) {
    if (rec1->rid != rec2->rid || rec1->pos != rec2->pos) {
        return false;
    }
    if (rec1->n_allele != rec2->n_allele) {
        return false;
    }
    for (int i = 0; i < rec1->n_allele; ++i) {
        if (strcmp(rec1->d.allele[i], rec2->d.allele[i]) != 0) {
            return false;
        }
    }
    return true;
}

struct FilterPositions {
    int mapqual_idx;
    int orientation_idx;
    int strandbias_idx;
};

FilterPositions cache_filter_positions(bcf_hdr_t *hdr) {
    int mapqual_idx = -1;
    int orientation_idx = -1;
    int strandbias_idx = -1;
    
    for (int i = 0; i < hdr->n[BCF_DT_ID]; ++i) {
        const bcf_idinfo_t *idinfo = hdr->id[BCF_DT_ID][i].val;
        if (idinfo && idinfo->hrec[BCF_HL_FLT]) {
            const char *filter_name = hdr->id[BCF_DT_ID][i].key;
            if (strcmp(filter_name, "map_qual") == 0) {
                mapqual_idx = i;
            } else if (strcmp(filter_name, "orientation") == 0) {
                orientation_idx = i;
            } else if (strcmp(filter_name, "strand_bias") == 0) {
                strandbias_idx = i;
            }
        }
    }
    return {mapqual_idx, orientation_idx, strandbias_idx};
}

struct HeaderInfo {
    std::vector<std::string> sample_names;
    int number_of_samples;
    FilterPositions filter_positions;
};

std::vector<HeaderInfo> process_headers(bcf_srs_t *sr, const std::vector<std::string>& filenames) {
    int nfiles = filenames.size();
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
        header_infos[i].filter_positions = positions;
    }
    return header_infos;
}

int32_t get_alt_allele_depth(bcf_hdr_t *header, bcf1_t *reci, const HeaderInfo &header_info) {
  
    // Extract the Allele Depth (AD) values - populates an array of int values for each allele in each sample
    int32_t *ad_values = NULL;
    int n_ad_values = 0;
    int ret = bcf_get_format_int32(header, reci, "AD", &ad_values, &n_ad_values);
    
    // Sanity check of the data extraction
    int nsamples = header_info.number_of_samples;
    if (n_ad_values != nsamples * reci->n_allele) { // Expected number of AD values is // n_samples * n_allele
        std::cerr << "WARN: Number of AD values (" << n_ad_values << ") does not match expected (" << nsamples * reci->n_allele << ") for file: " << std::endl;
    }
    int expected_index = header_info.number_of_samples * 1 + 1;
    if (expected_index != n_ad_values - 1) {
        std::cerr << "WARN: Expected index (" << expected_index << ") is out of bounds for AD values array of size " << n_ad_values << " for file: " << std::endl;
    }
                    
    if (ret < 0) {
        std::cerr << "WARN: Failed to get FORMAT/AD for file: " << std::endl;
        return bcf_int32_missing; // Return missing value if AD extraction fails
    }
    return ad_values[n_ad_values - 1];
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <vcf_file> [input2 ...]" << std::endl;
        return 1;
    }

    int nfiles = argc - 1;

    std::vector<std::string> filenames;

    for (int i = 1; i <= nfiles; ++i) {
        filenames.push_back(argv[i]);
    }

    bcf_srs_t *sr = bcf_sr_init();
    bcf_sr_set_opt(sr, BCF_SR_REQUIRE_IDX);
    bcf_sr_set_opt(sr, BCF_SR_PAIR_LOGIC, BCF_SR_PAIR_EXACT);

    for (const auto& filename : filenames) {
        if (!bcf_sr_add_reader(sr, filename.c_str())) {
            std::cerr << "Failed to open VCF file: " << filename << std::endl;
            bcf_sr_destroy(sr);
            return 1;
        }
    }

    // Set up an output VCF to write to (stdout)
    htsFile *out_vcf = hts_open("-", "w");
    if (!out_vcf) {
        std::cerr << "Failed to open output VCF file." << std::endl;
        bcf_sr_destroy(sr);
        return 1;
    }
    bcf_hdr_t *out_hdr = bcf_sr_get_header(sr, 0);
    if (!out_hdr) {
        std::cerr << "Failed to get header from the first VCF file." << std::endl;
        bcf_sr_destroy(sr);
        hts_close(out_vcf);
        return 1;
    }

    if (bcf_hdr_write(out_vcf, out_hdr) < 0) {
        std::cerr << "Error: Failed to write VCF header.\n";
        hts_close(out_vcf);
        return 1;
    }

    // PER FILE HEADER LOOP
    // Get the number of samples in each file
    // Get the FILTER positions of our favourite filters
    auto header_infos = process_headers(sr, filenames);

    int processed = 0;
    // LOOP OVER RECORDS
    while (bcf_sr_next_line(sr) && processed < 100) {
        if (bcf_sr_has_line(sr, 0)) {
            processed++;
            bcf1_t *rec0 = bcf_sr_get_line(sr, 0);
            // Assuming the input files are biallelic, so emit a warning when the are more than just a single REF and ALT allele
            if (rec0->n_allele > 2) {
                std::println(stderr, "FATAL ERROR: record in file {} has more than 2 alleles.", filenames[0]);
                std::println(stderr, "{}\t{}\t{}\t{}\t{}\n", rec0->rid, rec0->pos + 1, rec0->d.allele[0], rec0->d.allele[1], rec0->d.allele[2]);
                return 1;
            }

            int considered = 0;
            int map_qual_count = 0;
            int orientation_count = 0;
            int strand_bias_count = 0;
            for (int i = 1; i < nfiles; ++i) {
                if (bcf_sr_has_line(sr, i)) {
                    bcf1_t *reci = bcf_sr_get_line(sr, i);

                    // Sanity checks
                    if (reci->n_allele > 2) { // probably unnecessary, implicitly this record is an exact match to rec0
                        std::println(stderr, "FATAL ERROR: record in file {} has more than 2 alleles.", filenames[i]);
                        std::println(stderr, "{}\t{}\t{}\t{}\t{}\n", rec0->rid, rec0->pos + 1, rec0->d.allele[0], rec0->d.allele[1], rec0->d.allele[2]);
                        return 1;
                    }
                    if (!exact_match(rec0, reci)) { // probably unnecessary, htslib provides this guarantee
                        std::println(stderr, "FATAL ERROR: record in file {} does not match the first file.", filenames[i]);
                        return 1;
                    }

                    // Extract the Allele Depth (AD) values - populates an array of int values for each allele in each sample
                    int32_t last_alt_ad = get_alt_allele_depth(sr->readers[i].header, reci, header_infos[i]);
                    if (last_alt_ad == bcf_int32_missing) {
                        std::cerr << "WARN: Last AD value is missing for file: " << filenames[i] << std::endl;
                    }
                    if (last_alt_ad > 0) {
                        std::print(stderr, "DEBUG: Last AD value for file {} at position {} is {}.\n", filenames[i], reci->pos + 1, last_alt_ad);
                        // Can extract flags for this row
                        considered++;
                        bcf_unpack(reci, BCF_UN_FLT);

                        int target_mq = header_infos[i].filter_positions.mapqual_idx;
                        int target_or = header_infos[i].filter_positions.orientation_idx;
                        int target_sb = header_infos[i].filter_positions.strandbias_idx;
                        
                        for (int j = 0; j < reci->d.n_flt; ++j) {
                            int filter_id = reci->d.flt[j];
                            if (filter_id == target_mq) {
                                std::print(stderr, "DEBUG: Found map_qual filter in file {} at position {}.\n", filenames[i], reci->pos + 1);
                                map_qual_count++;
                            } else if (filter_id == target_or) {
                                std::print(stderr, "DEBUG: Found orientation filter in file {} at position {}.\n", filenames[i], reci->pos + 1);
                                orientation_count++;
                            } else if (filter_id == target_sb) {
                                std::print(stderr, "DEBUG: Found strand_bias filter in file {} at position {}.\n", filenames[i], reci->pos + 1);
                                strand_bias_count++;
                            }
                        }
                    } else {
                        std::print(stderr, "DEBUG: Last AD value for file {} at position {} is {}, not considered.\n", filenames[i], reci->pos + 1, last_alt_ad);
                    }
                }
            }
            if (considered > 0) {
              float threshold = static_cast<float>(considered) / 2.0;
                std::print(stderr, "DEBUG: Position {} considered in {} files. map_qual_count={}, orientation_count={}, strand_bias_count={}, threshold={}\n", rec0->pos + 1, considered, map_qual_count, orientation_count, strand_bias_count, threshold);
                bool map_qual_ok = map_qual_count < threshold;
                bool orientation_ok = orientation_count < threshold;
                bool strand_bias_ok = strand_bias_count < threshold;
                if (map_qual_ok && orientation_ok && strand_bias_ok) {
                    std::print(stderr, "DEBUG: PASS: Position {} passes all filters.\n", rec0->pos + 1); 
                    // Write rec0 to output
                    if (bcf_write(out_vcf, out_hdr, rec0) < 0) {
                        std::cerr << "Error: Failed to write VCF record.\n";
                        hts_close(out_vcf);
                        bcf_sr_destroy(sr);
                        return 1;
                    }
                } else {
                  std::print(stderr, "DEBUG: FAIL: Position {} fails filters. map_qual_ok={}, orientation_ok={}, strand_bias_ok={}\n", rec0->pos + 1, map_qual_ok, orientation_ok, strand_bias_ok);
                }
            }
        }
    }
    hts_close(out_vcf);
    bcf_sr_destroy(sr);
    return 0;
}
