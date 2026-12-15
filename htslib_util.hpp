#pragma once

#include <cstdint>
#include <cstdlib>
#include <htslib/hts.h>
#include <htslib/synced_bcf_reader.h>
#include <htslib/vcf.h>
#include <iostream>
#include <memory>
#include <stdexcept>

using HdrPtr = std::unique_ptr<bcf_hdr_t, decltype(&bcf_hdr_destroy)>;
using SrsPtr = std::unique_ptr<bcf_srs_t, decltype(&bcf_sr_destroy)>;
using HtsFilePtr = std::unique_ptr<htsFile, decltype(&hts_close)>;
using RecPtr = std::unique_ptr<bcf1_t, decltype(&bcf_destroy)>;

/*
  HtsBuffer
  --
    A wrapper around an array of integers.
    Used to store allele depths for filtering VCF records

  Notes:
  Because HTSlib allocates this buffer, for memory safety all copy
  operations are deleted.
 */
class HtsBuffer {
  private:
    int32_t *data = nullptr;
    int capacity = 0;
    int size = 0;

  public:
    HtsBuffer() = default;
    HtsBuffer(const HtsBuffer &) = delete; // Disable copy constructor
    HtsBuffer &operator=(const HtsBuffer &) = delete; // Disable copy assignment

    HtsBuffer(HtsBuffer &&other) noexcept
        : data(other.data), capacity(other.capacity), size(other.size) {
        other.data = nullptr;
        other.capacity = 0;
        other.size = 0;
    }

    HtsBuffer &operator=(HtsBuffer &&other) noexcept {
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

    ~HtsBuffer() { free(data); }

    int fetch(bcf_hdr_t *header, bcf1_t *rec) {
        int ret = bcf_get_format_int32(header, rec, "AD", &data, &capacity);
        if (ret < 0) {
            std::cerr << "WARN: Failed to get FORMAT/AD for record at position "
                      << rec->pos + 1 << std::endl;
            return -1; // Return -1 on failure
        }
        size = ret;  // Store the number of AD values fetched
        return size; // Return the number of AD values fetched
    }

    int get_size() const { return size; }
    int get_capacity() const { return capacity; }

    int32_t &operator[](int index) {
        if (index >= size || index < 0) {
            throw std::out_of_range("HtsBuffer[]: Index out of bounds");
        }
        return data[index];
    }

    const int32_t &operator[](int index) const {
        if (index >= size || index < 0) {
            throw std::out_of_range("HtsBuffer[]: Index out of bounds");
        }
        return data[index];
    }
};
