#include "output.hpp"
#include <chrono>
#include <ctime>
#include <iomanip>
#include <sstream>

std::optional<OutputFilterIds> cache_output_filter_ids(bcf_hdr_t *hdr) {
    OutputFilterIds filter_ids;
    filter_ids.pass = find_filter_id(hdr, "PASS");
    if (filter_ids.pass < 0) {
        std::cerr << "PASS filter not found in output header." << std::endl;
        return std::nullopt;
    }
    for (size_t i = 0; i < N_OUTPUT_FILTERS; ++i) {
        filter_ids.ids[i] = find_filter_id(hdr, OUTPUT_FILTERS[i].id);
        if (filter_ids.ids[i] < 0) {
            std::cerr << "Output filter '" << std::string(OUTPUT_FILTERS[i].id)
                      << "' not found in output header." << std::endl;
            return std::nullopt;
        }
    }
    return filter_ids;
}
int set_filters(bcf_hdr_t *out_hdr, bcf1_t *out_rec, const SiteResult &result,
                const OutputFilterIds &out_ids) {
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
        std::cerr << "Error: Failed to update FILTER for record at position "
                  << out_rec->pos + 1 << std::endl;
        return 1;
    }
    return 0;
}

int set_output_info(bcf_hdr_t *out_hdr, bcf1_t *out_rec,
                    const SiteCounts &counts) {

    for (size_t k = 0; k < N_OUTPUT_INFO; ++k) {
        int32_t value = counts.*(OUTPUT_INFO[k].field);
        if (bcf_update_info_int32(out_hdr, out_rec, OUTPUT_INFO[k].id, &value,
                                  1) < 0) {
            std::cerr << "Error: Failed to update INFO field '"
                      << OUTPUT_INFO[k].id << "' for record at position "
                      << out_rec->pos + 1 << std::endl;
            return 1;
        }
    }
    return 0;
}

bool append_header_lines(bcf_hdr_t *out_hdr,
                         const std::vector<std::string> &lines) {
    for (const auto &line : lines) {
        if (bcf_hdr_append(out_hdr, line.c_str()) < 0) {
            std::cerr << "Failed to append header line: " << line << std::endl;
            return false;
        }
    }
    return true;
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

HdrPtr build_sites_header(const bcf_hdr_t *src) {
    HdrPtr out(bcf_hdr_init("w"), bcf_hdr_destroy);
    if (!out) {
        std::cerr << "Failed to initialize output header" << std::endl;
        return out;
    }

    for (int i = 0; i < src->nhrec; ++i) {
        bcf_hrec_t *h = src->hrec[i];
        if (!keep_header_line(h)) {
            continue;
        }
        bcf_hrec_t *copy = bcf_hrec_dup(h);
        if (!copy) {
            std::cerr << "Failed to duplicate header line '" << h->key << "'"
                      << std::endl;
            return HdrPtr(nullptr, bcf_hdr_destroy);
        }

        if (bcf_hdr_add_hrec(out.get(), copy) < 0) {
            bcf_hrec_destroy(copy);
            std::cerr << "Failed to add header line '" << h->key << "'"
                      << std::endl;
            return HdrPtr(nullptr, bcf_hdr_destroy);
        }
    }
    return out;
}
