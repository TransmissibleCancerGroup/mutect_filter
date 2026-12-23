#include "output.hpp"
#include <chrono>
#include <ctime>
#include <htslib/vcf.h>
#include <iomanip>
#include <span>
#include <sstream>

Result<OutputFilterIds> cache_output_filter_ids(bcf_hdr_t *hdr) {
    OutputFilterIds filter_ids;
    filter_ids.pass = find_filter_id(hdr, "PASS");
    if (filter_ids.pass < 0) {
        return make_error(ErrorCode::Header,
                          "PASS filter not found in output header");
    }
    for (size_t i = 0; i < N_OUTPUT_FILTERS; ++i) {
        filter_ids.ids[i] = find_filter_id(hdr, OUTPUT_FILTERS[i].id);
        if (filter_ids.ids[i] < 0) {
            return make_error(ErrorCode::Header,
                              "Output filter '" +
                                  std::string(OUTPUT_FILTERS[i].id) +
                                  "' not found in output header");
        }
    }
    return filter_ids;
}

Result<> set_filters(bcf_hdr_t *out_hdr, bcf1_t *out_rec,
                     const SiteResult &result, const OutputFilterIds &out_ids) {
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
        return make_error(ErrorCode::Record, "Failed to update FILTER");
    }
    return {};
}

Result<> set_output_info(bcf_hdr_t *out_hdr, bcf1_t *out_rec,
                         const SiteCounts &counts) {
    for (const auto &info : OUTPUT_INFO) {
        int32_t value = counts.*(info.field);
        if (bcf_update_info_int32(out_hdr, out_rec, info.id, &value, 1) < 0) {
            return make_error(ErrorCode::Record,
                              "Failed to update INFO field '" +
                                  std::string(info.id) + "'");
        }
    }
    return {};
}

Result<> append_header_lines(bcf_hdr_t *out_hdr,
                             const std::vector<std::string> &lines) {
    for (const auto &line : lines) {
        if (bcf_hdr_append(out_hdr, line.c_str()) < 0) {
            return make_error(ErrorCode::Header,
                              "failed to append header line: '" + line + "'");
        }
    }
    return {};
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

static const char *hrec_id(const bcf_hrec_t *h) {
    for (int i = 0; i < h->nkeys; ++i) {
        if (strcmp(h->keys[i], "ID") == 0) {
            return h->vals[i];
        }
    }
    return nullptr;
}

static bool keep_format_id(const char *id) {
    return id && (strcmp(id, "GT") == 0 || strcmp(id, "AD") == 0 ||
                  strcmp(id, "AF") == 0 || strcmp(id, "DP") == 0);
}

static bool keep_header_line(const bcf_hrec_t *h) {
    switch (h->type) {
    case BCF_HL_INFO:
    case BCF_HL_FLT:
    case BCF_HL_FMT:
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

static Result<HdrPtr> copy_input_header(const bcf_hdr_t *src) {
    HdrPtr out(bcf_hdr_init("w"), bcf_hdr_destroy);
    if (!out) {
        // No header created, so nothing to free. Just return an error.
        return make_error(ErrorCode::Header,
                          "Failed to initialize output header");
    }

    for (int i = 0; i < src->nhrec; ++i) {
        bcf_hrec_t *h = src->hrec[i];
        if (!keep_header_line(h)) {
            continue;
        }
        bcf_hrec_t *copy = bcf_hrec_dup(h);
        if (!copy) {
            // No copy created, so nothing to free. Just return an error.
            return make_error(ErrorCode::Header,
                              "Failed to duplicate header line '" +
                                  std::string(h->key) + "'");
        }

        if (bcf_hdr_add_hrec(out.get(), copy) < 0) {
            // Failed to add the header line, but the copy still needs to be
            // freed.
            bcf_hrec_destroy(copy);
            return make_error(ErrorCode::Header, "Failed to add header line '" +
                                                     std::string(h->key) + "'");
        }
    }
    return out;
}

static Result<> copy_format_lines(const bcf_hdr_t *src, bcf_hdr_t *dst) {
    for (int i = 0; i < src->nhrec; ++i) {
        bcf_hrec_t *h = src->hrec[i];
        if (h->type != BCF_HL_FMT) {
            continue;
        }
        const char *id = hrec_id(h);
        if (!keep_format_id(id)) {
            continue;
        }
        bcf_hrec_t *copy = bcf_hrec_dup(h);
        if (!copy) {
            return make_error(ErrorCode::Header,
                              "Failed to duplicate header line '" +
                                  std::string(h->key) + "'");
        }

        if (bcf_hdr_add_hrec(dst, copy) < 0) {
            // Failed to add the header line, but the copy still needs to be
            // freed.
            bcf_hrec_destroy(copy);
            return make_error(ErrorCode::Header, "Failed to add header line '" +
                                                     std::string(h->key) + "'");
        }
    }
    return {};
}

static Result<> add_samples(bcf_hdr_t *dst,
                            const std::vector<HeaderInfo> &header_infos) {
    for (auto &info : header_infos) {
        if (bcf_hdr_add_sample(dst, info.sample_names.back().c_str()) < 0) {
            auto message = "Failed to add sample '" + info.sample_names.back() +
                           "' to output header";
            return make_error(ErrorCode::Header, message);
        }
    }
    return {};
}

static Result<OutputHeader> finalise(HdrPtr hdr) {
    if (bcf_hdr_sync(hdr.get()) < 0) {
        return make_error(ErrorCode::Header, "Failed to sync output header");
    }

    auto filter_ids_r = cache_output_filter_ids(hdr.get());
    if (!filter_ids_r) {
        return std::unexpected(filter_ids_r.error());
    }

    OutputHeader output_header{std::move(hdr), std::move(*filter_ids_r)};
    return output_header;
}

std::string command_line_string(int argc, char **argv) {
    std::string command_line = argv[0];
    for (int i = 1; i < argc; ++i) {
        command_line += " " + std::string(argv[i]);
    }
    return command_line;
}

static std::string command_line_header(const std::string &command_line) {
    std::string header = "##mutect_filterCommandLine=" + command_line;
    header += ("; Date=" + current_time_string());
    return header;
}

static std::vector<std::string>
build_header_lines(const Config &config, const std::string &command_line) {
    std::vector<std::string> header_lines;

    // Log some details about this program run
    header_lines.push_back(
        "##filtering_status=Sites filtered by "
        "mutect_filter. FILTER is PASS, or lists "
        "each reason the site failed: missing, low_alt_count or a Mutect2 "
        "filter carried by more than half of the samples considered.");

    header_lines.push_back("##mutect_filterVersion=" +
                           std::string(MUTECT_FILTER_VERSION));

    header_lines.push_back(command_line_header(command_line));

    std::string param_line = "##mutect_filterParameters=";
    param_line += "minimum_depth=" + std::to_string(config.minimum_depth);
    param_line += ";filter_on_map_qual=" +
                  std::string(config.filter_on_map_qual ? "true" : "false");
    param_line += ";filter_on_orientation=" +
                  std::string(config.filter_on_orientation ? "true" : "false");
    param_line += ";filter_on_strand_bias=" +
                  std::string(config.filter_on_strand_bias ? "true" : "false");
    param_line += ";filter_on_base_qual=" +
                  std::string(config.filter_on_base_qual ? "true" : "false");
    param_line += ";filter_on_slippage=" +
                  std::string(config.filter_on_slippage ? "true" : "false");
    param_line +=
        ";skip_missing=" + std::string(config.skip_missing ? "true" : "false");
    param_line +=
        ";skip_low_alt=" + std::string(config.skip_low_alt ? "true" : "false");

    header_lines.push_back(param_line);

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

    return header_lines;
}

Result<OutputHeader> make_sites_only_header(const bcf_hdr_t *input_header,
                                            const Config &config,
                                            const std::string &command_line) {
    // Sites only; drop samples, INFO and FORMAT
    auto out_hdr_r = copy_input_header(input_header);
    if (!out_hdr_r) {
        return std::unexpected(out_hdr_r.error());
    }
    HdrPtr out_hdr = std::move(*out_hdr_r);

    // Add our own items to the header
    auto header_lines = build_header_lines(config, command_line);

    if (auto r = append_header_lines(out_hdr.get(), header_lines); !r) {
        return std::unexpected(r.error());
    }

    return finalise(std::move(out_hdr));
}

Result<OutputHeader>
make_merged_samples_header(const bcf_hdr_t *input_header, const Config &config,
                           const std::string &command_line,
                           const std::vector<HeaderInfo> &header_infos) {
    // Sites only; drop samples, INFO and FORMAT
    auto out_hdr_r = copy_input_header(input_header);
    if (!out_hdr_r) {
        return std::unexpected(out_hdr_r.error());
    }
    HdrPtr out_hdr = std::move(*out_hdr_r);

    // Add our own items to the header
    auto header_lines = build_header_lines(config, command_line);

    header_lines.push_back(
        "##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Mutect2 FILTER "
        "value for this sample at this site (PASS, or a ;-separated list)\">");

    header_lines.push_back(
        "##FORMAT=<ID=CONS,Number=1,Type=Integer,Description=\"1 if this "
        "sample's tumour ALT depth reached threshold, 0 if it didn't, or . if "
        "there was no record at this site\">");

    if (auto r = append_header_lines(out_hdr.get(), header_lines); !r) {
        return std::unexpected(r.error());
    }

    if (auto r = copy_format_lines(input_header, out_hdr.get()); !r) {
        return std::unexpected(r.error());
    }

    if (auto r = add_samples(out_hdr.get(), header_infos); !r) {
        return std::unexpected(r.error());
    }

    return finalise(std::move(out_hdr));
}

Result<OutputFile> open_output(const std::string &path, const std::string &mode,
                               bcf_hdr_t *hdr) {
    HtsFilePtr file(hts_open(path.c_str(), mode.c_str()), hts_close);
    if (!file) {
        return make_error(ErrorCode::IO,
                          "Failed to open output VCF file: " + path);
    }

    if (bcf_hdr_write(file.get(), hdr) < 0) {
        return make_error(ErrorCode::IO,
                          "Failed to write VCF header to file: " + path);
    }

    return OutputFile{std::move(file), path};
}

Result<std::optional<OutputFile>> open_optional_output(const std::string &path,
                                                       const std::string &mode,
                                                       bcf_hdr_t *hdr) {
    if (path.empty()) {
        return std::optional<OutputFile>{}; // No output file specified
    }
    auto output_file_result = open_output(path, mode, hdr);
    if (!output_file_result) {
        return std::unexpected(output_file_result.error());
    }
    return std::optional<OutputFile>{std::move(*output_file_result)};
}

Result<> write_record(OutputFile &file, bcf_hdr_t *hdr, bcf1_t *rec) {
    if (bcf_write(file.get(), hdr, rec) < 0) {
        return make_error(ErrorCode::IO,
                          "Failed to write VCF record to file '" + file.path +
                              "'");
    }
    return {};
}

Result<> close_output(OutputFile &file) {
    int retval = hts_close(file.handle.release());
    if (retval < 0) {
        return make_error(ErrorCode::IO, "Failed to close output VCF file '" +
                                             file.path + "' with error code " +
                                             std::to_string(retval));
    }
    return {};
}

Result<> build_output_record(bcf1_t *out_rec, const OutputHeader &header,
                             bcf_srs_t *sr, int rep, const SiteResult &result) {
    const auto hdr = header.header_ptr.get();
    auto &ids = header.filter_ids;

    bcf1_t *src = bcf_sr_get_line(sr, rep);
    if (!src) {
        return make_error(ErrorCode::Internal, "Representative reader " +
                                                   std::to_string(rep) +
                                                   " has no record");
    }
    bcf_hdr_t *rep_hdr = bcf_sr_get_header(sr, rep);
    bcf_unpack(src, BCF_UN_STR); // ID + alleles

    bcf_clear(out_rec);

    // Remap the header in case the contigs are not in the same order or
    // have different IDs
    out_rec->rid = bcf_hdr_name2id(hdr, bcf_hdr_id2name(rep_hdr, src->rid));
    if (out_rec->rid < 0) {
        return make_error(ErrorCode::Record,
                          "Contig " +
                              std::string(bcf_hdr_id2name(rep_hdr, src->rid)) +
                              " not found in output header.");
    }
    out_rec->pos = src->pos;
    bcf_float_set_missing(out_rec->qual);

    // Update the ID with a check for success. d.id is a char* for the
    // ID field.
    if (bcf_update_id(hdr, out_rec, src->d.id) < 0) {
        return make_error(ErrorCode::Record, "Failed to update ID for record.");
    }

    // Update the alleles and check for success.
    if (bcf_update_alleles(hdr, out_rec,
                           const_cast<const char **>(src->d.allele),
                           src->n_allele) < 0) {
        return make_error(ErrorCode::Record,
                          "Failed to update alleles for record.");
    }

    // Set the FILTER field for the output record
    if (auto r = set_filters(hdr, out_rec, result, ids); !r) {
        return std::unexpected(r.error());
    }

    // Set the INFO fields for the output record
    if (auto r = set_output_info(hdr, out_rec, result.counts); !r) {
        return std::unexpected(r.error());
    }
    return {};
}

static Result<int> gt_size_scan(int n_samples, bcf_srs_t *sr,
                                const std::vector<HeaderInfo> &header_infos,
                                FormatBuffer<int32_t> &int_buffer) {
    // Scan loop: work out what the max size is of the GT field, among samples
    int max_ploidy = 2;
    for (int i = 0; i < n_samples; ++i) {
        if (!bcf_sr_has_line(sr, i)) {
            continue;
        }
        bcf1_t *src = bcf_sr_get_line(sr, i);
        bcf_hdr_t *src_hdr = bcf_sr_get_header(sr, i);

        int ret = int_buffer.fetch(src_hdr, src, "GT");
        if (ret < 0) {
            return make_error(
                ErrorCode::Record,
                "Fetch fail: Failed to get FORMAT/GT for sample " +
                    header_infos[i].sample_names.back() +
                    " (htslib error code: " + std::to_string(ret) + ")");
        }
        int values_per_sample = ret / header_infos[i].number_of_samples;
        if (values_per_sample > max_ploidy) {
            max_ploidy = values_per_sample;
        }
    }
    return max_ploidy;
}

static bool is_vector_end(int32_t val) { return val == bcf_int32_vector_end; }
static bool is_vector_end(float val) { return bcf_float_is_vector_end(val); }

template <FormatValue T>
static Result<int> copy_tumour_field(FormatBuffer<T> &buffer, bcf1_t *src,
                                     bcf_hdr_t *src_hdr, const char *tag,
                                     int nsmpl, std::span<T> dest) {
    const int ret = buffer.fetch(src_hdr, src, tag);
    if (ret < 0) {
        return make_error(ErrorCode::Record,
                          std::string("Failed to fetch FORMAT/") + tag +
                              " (htslib error code: " + std::to_string(ret) +
                              ")");
    }
    const int values_per_sample = ret / nsmpl;
    const int start = (nsmpl - 1) * values_per_sample;

    int copied = 0;
    for (int j = 0; j < values_per_sample && j < static_cast<int>(dest.size());
         ++j) {
        const T val = buffer[start + j];
        if (is_vector_end(val)) {
            break;
        }
        dest[j] = val;
        ++copied;
    }
    return copied;
}

Result<> set_merged_format(MergedOutput &merged, bcf_srs_t *sr,
                           const ReaderLayout &layout,
                           const std::vector<HeaderInfo> &header_infos,
                           const SiteCounts &counts,
                           FormatBuffer<int32_t> &int_buffer,
                           FormatBuffer<float> &float_buffer) {
    bcf1_t *rec = merged.rec.get();
    bcf_hdr_t *hdr = merged.header.get();

    const int n_samples = layout.n_samples;

    // Scan loop: work out what the max size is of the GT field, among samples
    auto max_ploidy_r = gt_size_scan(n_samples, sr, header_infos, int_buffer);
    if (!max_ploidy_r) {
        return std::unexpected(max_ploidy_r.error());
    }
    const int max_ploidy = *max_ploidy_r;

    std::vector<std::string> ft(n_samples, ".");
    std::vector<int32_t> gt(
        n_samples * max_ploidy,
        bcf_int32_vector_end); // "max ploidy" alleles per sample
    std::vector<int32_t> ad(n_samples * 2,
                            bcf_int32_missing); // Two alleles per sample
    std::vector<float> af(n_samples);
    for (auto &x : af) {
        bcf_float_set_missing(x);
    }
    std::vector<int32_t> dp(n_samples, bcf_int32_missing);

    for (int i = 0; i < n_samples; ++i) {
        const int dest = i * max_ploidy;

        if (!bcf_sr_has_line(sr, i)) {
            gt[dest] = bcf_gt_missing;
            gt[dest + 1] = bcf_gt_missing;
            continue;
        }

        bcf1_t *src = bcf_sr_get_line(sr, i);
        bcf_hdr_t *src_hdr = bcf_sr_get_header(sr, i);

        if (!src) {
            std::string sample_name = header_infos[i].sample_names.back();
            return make_error(ErrorCode::Internal,
                              "Sample " + sample_name + " has no record");
        }
        // unpack the src record to access the FILTER fields
        bcf_unpack(src, BCF_UN_FLT);
        if (src->d.n_flt > 0) {
            std::string s;
            for (int k = 0; k < src->d.n_flt; ++k) {
                if (k > 0) {
                    s += ";";
                }
                s += bcf_hdr_int2id(src_hdr, BCF_DT_ID, src->d.flt[k]);
            }
            ft[i] = std::move(s);
        }

        const int nsmpl = header_infos[i].number_of_samples;
        const std::string name = header_infos[i].sample_names.back();
        auto gt_n = copy_tumour_field(int_buffer, src, src_hdr, "GT", nsmpl,
                                      std::span(gt).subspan(dest, max_ploidy));
        if (!gt_n) {
            return std::unexpected(with_context(gt_n.error(), name));
        }
        if (*gt_n == 0) {
            gt[dest] = bcf_gt_missing;
            gt[dest + 1] = bcf_gt_missing;
        }

        if (auto r = copy_tumour_field(int_buffer, src, src_hdr, "AD", nsmpl,
                                       std::span(ad).subspan(i * 2, 2));
            !r) {
            return std::unexpected(with_context(r.error(), name));
        }

        if (auto r = copy_tumour_field(float_buffer, src, src_hdr, "AF", nsmpl,
                                       std::span(af).subspan(i, 1));
            !r) {
            return std::unexpected(with_context(r.error(), name));
        }

        if (auto r = copy_tumour_field(int_buffer, src, src_hdr, "DP", nsmpl,
                                       std::span(dp).subspan(i, 1));
            !r) {
            return std::unexpected(with_context(r.error(), name));
        }
    }

    // Update the FORMAT fields in the output record
    if (bcf_update_genotypes(hdr, rec, gt.data(), static_cast<int>(gt.size())) <
        0) {
        return make_error(ErrorCode::Record,
                          "Failed to update FORMAT/GT in output record");
    }
    if (bcf_update_format_int32(hdr, rec, "AD", ad.data(),
                                static_cast<int>(ad.size())) < 0) {
        return make_error(ErrorCode::Record,
                          "Failed to update FORMAT/AD in output record");
    }
    if (bcf_update_format_float(hdr, rec, "AF", af.data(),
                                static_cast<int>(af.size())) < 0) {
        return make_error(ErrorCode::Record,
                          "Failed to update FORMAT/AF in output record");
    }
    if (bcf_update_format_int32(hdr, rec, "DP", dp.data(),
                                static_cast<int>(dp.size())) < 0) {
        return make_error(ErrorCode::Record,
                          "Failed to update FORMAT/DP in output record");
    }

    if (static_cast<int>(counts.considered_per_sample.size()) != n_samples) {
        return make_error(ErrorCode::Internal,
                          "Mismatch between number of samples and size of "
                          "considered_per_sample vector");
    }

    if (bcf_update_format_int32(hdr, rec, "CONS",
                                counts.considered_per_sample.data(),
                                n_samples) < 0) {
        return make_error(ErrorCode::Record,
                          "Failed to update FORMAT/CONS in output record");
    }
    std::vector<const char *> ft_ptrs;
    ft_ptrs.reserve(n_samples);
    for (const auto &s : ft) {
        ft_ptrs.push_back(s.c_str());
    }

    if (bcf_update_format_string(hdr, rec, "FT", ft_ptrs.data(), n_samples) <
        0) {
        return make_error(ErrorCode::Record,
                          "Failed to update FORMAT/FT in output record");
    }

    return {};
}
