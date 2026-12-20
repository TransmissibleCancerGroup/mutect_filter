#pragma once

#include <concepts>
#include <cstdlib>
#include <htslib/hts.h>
#include <htslib/synced_bcf_reader.h>
#include <htslib/vcf.h>
#include <memory>
#include <stdexcept>
#include <type_traits>

using HdrPtr = std::unique_ptr<bcf_hdr_t, decltype(&bcf_hdr_destroy)>;
using SrsPtr = std::unique_ptr<bcf_srs_t, decltype(&bcf_sr_destroy)>;
using HtsFilePtr = std::unique_ptr<htsFile, decltype(&hts_close)>;
using RecPtr = std::unique_ptr<bcf1_t, decltype(&bcf_destroy)>;

template <typename T>
concept FormatValue = std::same_as<T, int32_t> || std::same_as<T, float>;

/*
  FormatBuffer
  --
  A wrapper around an array of data. Used to store any numeric FORMAT field
  values for filtering VCF records

  Notes:
  Because HTSlib allocates the internal data buffer, for memory safety all copy
  operations are deleted.
 */
template <FormatValue T> class FormatBuffer {
  private:
    T *data = nullptr;
    int capacity = 0;
    int size = 0;

  public:
    FormatBuffer() = default;
    FormatBuffer(const FormatBuffer &) = delete; // Disable copy constructor
    FormatBuffer &
    operator=(const FormatBuffer &) = delete; // Disable copy assignment

    FormatBuffer(FormatBuffer &&other) noexcept
        : data(other.data), capacity(other.capacity), size(other.size) {
        other.data = nullptr;
        other.capacity = 0;
        other.size = 0;
    }

    FormatBuffer &operator=(FormatBuffer &&other) noexcept {
        if (this != &other) {
            if (data) {
                free(data);
            }
            data = other.data;
            capacity = other.capacity;
            size = other.size;
            other.data = nullptr;
            other.capacity = 0;
            other.size = 0;
        }
        return *this;
    }

    ~FormatBuffer() { free(data); }

    int fetch(bcf_hdr_t *header, bcf1_t *rec, const char *tag) {
        constexpr int type =
            std::is_same_v<T, float> ? BCF_HT_REAL : BCF_HT_INT;
        int ret = bcf_get_format_values(header, rec, tag, (void **)&data,
                                        &capacity, type);
        if (ret < 0) {
            size = 0; // reset on error
            return ret;
        }
        size = ret;  // Store the number of "tag" values fetched
        return size; // Return the number of "tag" values fetched
    }

    int get_size() const { return size; }
    int get_capacity() const { return capacity; }

    T &operator[](int index) {
        if (index >= size || index < 0) {
            throw std::out_of_range("FormatBuffer[]: Index out of bounds");
        }
        return data[index];
    }

    const T &operator[](int index) const {
        if (index >= size || index < 0) {
            throw std::out_of_range("FormatBuffer[]: Index out of bounds");
        }
        return data[index];
    }
};
