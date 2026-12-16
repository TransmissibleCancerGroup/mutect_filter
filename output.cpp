#include "output.hpp"
#include <chrono>
#include <ctime>
#include <iomanip>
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

Result<HdrPtr> build_sites_header(const bcf_hdr_t *src) {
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
