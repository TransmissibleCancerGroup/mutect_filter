#include "input.hpp"
#include <unordered_map>

int find_filter_id(const bcf_hdr_t *hdr, const char *filter_name) {
    int id = bcf_hdr_id2int(hdr, BCF_DT_ID, filter_name);
    // Return -1 if not found
    return bcf_hdr_idinfo_exists(hdr, BCF_HL_FLT, id) ? id : -1;
}

FilterPositions cache_filter_positions(bcf_hdr_t *hdr) {
    int map_qual_idx = find_filter_id(hdr, "map_qual");
    int orientation_idx = find_filter_id(hdr, "orientation");
    int strand_bias_idx = find_filter_id(hdr, "strand_bias");
    int base_qual_idx = find_filter_id(hdr, "base_qual");
    int slippage_idx = find_filter_id(hdr, "slippage");

    return {map_qual_idx, orientation_idx, strand_bias_idx, base_qual_idx,
            slippage_idx};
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
        if (positions.base_qual_idx < 0) {
            std::cerr << "WARN: 'base_qual' filter not found in header of file "
                      << sr->readers[i].fname << std::endl;
        }
        if (positions.slippage_idx < 0) {
            std::cerr << "WARN: 'slippage' filter not found in header of file "
                      << sr->readers[i].fname << std::endl;
        }
        header_infos[i].filter_positions = positions;
    }
    return header_infos;
}

Result<int32_t> get_alt_allele_depth(bcf_hdr_t *header, bcf1_t *reci,
                                     const HeaderInfo &header_info,
                                     FormatBuffer<int32_t> &ad_buffer) {

    // Extract the Allele Depth (AD) values - populates an array of int values
    // for each allele in each sample
    int ret = ad_buffer.fetch(header, reci, "AD");

    if (ret < 0) {
        return make_error(ErrorCode::Record,
                          "Failed to get FORMAT/AD (htslib error code: " +
                              std::to_string(ret) + ")");
    }

    // Sanity check of the data extraction
    int nsamples = header_info.number_of_samples;

    // Expected number of AD values is n_samples * n_allele
    if (ret != nsamples * reci->n_allele) {
        return make_error(ErrorCode::Record,
                          "Number of AD values (" + std::to_string(ret) +
                              ") does not match expected (" +
                              std::to_string(nsamples * reci->n_allele) + ")");
    }

    // Indexing into the AD array to get the last sample's ALT allele depth
    int target_allele = 1;            // Want the ALT allele of a biallelic site
    int target_sample = nsamples - 1; // Want the last sample
    int index = target_sample * reci->n_allele + target_allele;

    if (index < 0 || index > ret - 1) {
        // Index is out of bounds
        return make_error(
            ErrorCode::Record,
            "Index (" + std::to_string(index) +
                ") is out of bounds for AD values array of size " +
                std::to_string(ret));
    }

    if (index != ret - 1) {
        return make_error(
            ErrorCode::Record,
            "Expected index (" + std::to_string(index) +
                ") does not match the last index (" + std::to_string(ret - 1) +
                ") for AD values array of size " + std::to_string(ret));
    }

    return ad_buffer[index];
}

Result<> all_biallelic(bcf_srs_t *sr, const ReaderLayout &layout) {
    // Input validation step
    for (int i = 0; i < layout.n_samples; ++i) {
        if (!bcf_sr_has_line(sr, i)) {
            continue;
        }
        bcf1_t *r = bcf_sr_get_line(sr, i);
        // Assuming the input files are biallelic, so exit with an error
        // the are more than just a single REF and ALT allele
        if (r->n_allele > 2) {
            auto error =
                Error{ErrorCode::Record, "Record has more than 2 alleles (" +
                                             std::to_string(r->n_allele) + ")"};
            error = with_context(error, site_label(sr, i));
            return make_error(error.code, error.message);
        }
    }
    return {};
}

std::string position_label(const bcf_hdr_t *hdr, const bcf1_t *rec) {
    if (!hdr || !rec) {
        return "<no record>";
    }
    std::string chrom =
        rec->rid >= 0
            ? bcf_hdr_id2name(hdr, rec->rid)
            : std::string("<contig #" + std::to_string(rec->rid) + ">");
    return chrom + ":" + std::to_string(rec->pos + 1);
}

std::string site_label(bcf_srs_t *sr, std::optional<int> file_index) {
    const bool valid_file =
        file_index && *file_index >= 0 && *file_index < sr->nreaders;
    int source = -1;
    if (valid_file && bcf_sr_has_line(sr, *file_index)) {
        source = *file_index;
    } else {
        // Find the first reader that has a line
        for (int i = 0; i < sr->nreaders; ++i) {
            if (bcf_sr_has_line(sr, i)) {
                source = i;
                break;
            }
        }
    }

    std::string where = source >= 0
                            ? position_label(bcf_sr_get_header(sr, source),
                                             bcf_sr_get_line(sr, source))
                            : "<no site>";
    return valid_file
               ? std::string(sr->readers[*file_index].fname) + " " + where
               : where;
}

static Result<>
duplicate_samples_check(const bcf_srs_t *sr, const ReaderLayout &layout,
                        const std::vector<HeaderInfo> &header_infos) {
    std::unordered_map<std::string, int> seen;
    for (int i = 0; i < layout.n_samples; ++i) {
        auto &names = header_infos[i].sample_names;
        if (names.empty()) {
            return make_error(ErrorCode::Input,
                              "No sample names found in input VCF file " +
                                  std::string(sr->readers[i].fname));
        }
        // By our convention the tumour is the last sample in the file
        auto [it, inserted] = seen.emplace(names.back(), i);
        if (!inserted) {
            return make_error(ErrorCode::Input,
                              "Duplicate sample name '" + names.back() +
                                  "' found in input VCF files " +
                                  std::string(sr->readers[it->second].fname) +
                                  " and " + std::string(sr->readers[i].fname));
        }
    }
    return {}; // No duplicates
}

/*
  open_inputs
  --
    Process the program config and open the all the inputs into
    an Inputs struct: sr, layout and header infos.
*/
Result<Inputs> open_inputs(const Config &config) {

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
    SrsPtr sr(bcf_sr_init(), bcf_sr_destroy);
    bcf_sr_set_opt(sr.get(), BCF_SR_REQUIRE_IDX);
    bcf_sr_set_opt(sr.get(), BCF_SR_PAIR_LOGIC, BCF_SR_PAIR_EXACT);

    for (const auto &filename : filenames) {
        if (!bcf_sr_add_reader(sr.get(), filename.c_str())) {
            return make_error(ErrorCode::IO,
                              "Failed to open VCF file: " + filename + ": " +
                                  bcf_sr_strerror(sr->errnum));
        }
    }

    auto header_infos = process_headers(sr.get(), layout.n_samples);

    if (auto r = duplicate_samples_check(sr.get(), layout, header_infos); !r) {
        return std::unexpected(r.error());
    }

    return Inputs{std::move(sr), std::move(layout), std::move(header_infos)};
}

Result<HdrPtr> merge_headers(const Inputs &inputs) {
    // Make a combined header for the output.
    HdrPtr merged(bcf_hdr_dup(bcf_sr_get_header(inputs.sr.get(), 0)),
                  bcf_hdr_destroy);
    if (!merged) {
        return make_error(ErrorCode::Header,
                          "Failed to duplicate header from first input VCF " +
                              std::string(inputs.sr->readers[0].fname) +
                              " for output VCF");
    }

    for (int i = 1; i < inputs.layout.n_samples; ++i) {
        if (!bcf_hdr_merge(merged.get(),
                           bcf_sr_get_header(inputs.sr.get(), i))) {
            return make_error(ErrorCode::Header,
                              "Failed to merge header from input VCF " +
                                  std::string(inputs.sr->readers[i].fname) +
                                  " for output VCF");
        }
    }

    // Also add the whitelist header, if present
    if (inputs.layout.whitelist) {
        if (!bcf_hdr_merge(
                merged.get(),
                bcf_sr_get_header(inputs.sr.get(), *inputs.layout.whitelist))) {
            return make_error(
                ErrorCode::Header,
                "Failed to merge header from whitelist VCF " +
                    std::string(
                        inputs.sr->readers[*inputs.layout.whitelist].fname) +
                    " for output VCF");
        }
    }
    return merged;
}

bool site_selected(const bcf_srs_t *sr, const ReaderLayout &layout) {
    if (layout.whitelist && !bcf_sr_has_line(sr, *layout.whitelist)) {
        return false;
    }
    if (layout.blacklist && bcf_sr_has_line(sr, *layout.blacklist)) {
        return false;
    }
    return true;
}
