#pragma once

#include "config.hpp"
#include "errors.hpp"
#include "htslib_util.hpp"
#include <htslib/hts.h>
#include <htslib/vcf.h>
#include <optional>
#include <string>
#include <vector>

struct ReaderLayout {
    int n_samples = 0;
    std::optional<int> whitelist = std::nullopt;
    std::optional<int> blacklist = std::nullopt;
};

struct FilterPositions {
    int map_qual_idx;
    int orientation_idx;
    int strand_bias_idx;
    int base_qual_idx;
    int slippage_idx;
};

struct HeaderInfo {
    std::vector<std::string> sample_names;
    int number_of_samples;
    FilterPositions filter_positions;
};

struct Inputs {
    SrsPtr sr;
    ReaderLayout layout;
    std::vector<HeaderInfo> header_infos;
};

int find_filter_id(const bcf_hdr_t *hdr, const char *filter_name);

/*
  cache_filter_positions
  --
    This is a helper function to cache the header dictionary IDs in which to
    find the MAPQUAL, ORIENTATION and STRANDBIAS flags.

    hdr     pointer to a vcf header file

    returns: FilterPositions struct containing IDs of each filter flag
 */
FilterPositions cache_filter_positions(bcf_hdr_t *hdr);

/*
  HeaderInfo
  --
    Brief summary of the information contained in a VCF header:
    sample names, number of samples and the positions of the pertinent flags
    (see FilterPositions)
 */

/*
  process_headers
  --
    Extract header info from a list of input VCF files.

    sr - pointer to a struct representing the set of opened files
    nfiles - number of input files, not including the whitelist or blacklist

    returns: vector of HeaderInfo, one per reader in sr, up to nfiles
 */
std::vector<HeaderInfo> process_headers(bcf_srs_t *sr, const int nfiles);

/*
  get_alt_allele_depth
  --
    Extracts the Allele Read Depth information into an HtsBuffer

    header: pointer to the htslib VCF/BCF header struct
    reci: pointer the current record being queried
    header_info: summary info about the VCF file (constant reference)
    ad_buffer: HtsBuffer which will be modified to store the ALT allele depth
    (mutable reference)

    returns: the ALT allele depth value as an int32, or an error
 */
[[nodiscard]] Result<int32_t>
get_alt_allele_depth(bcf_hdr_t *header, bcf1_t *reci,
                     const HeaderInfo &header_info,
                     FormatBuffer<int32_t> &ad_buffer);

/*
  Validate input - check for a given site that the samples are all biallelic
 */
[[nodiscard]] Result<> all_biallelic(bcf_srs_t *sr, const ReaderLayout &layout);

std::string position_label(const bcf_hdr_t *hdr, const bcf1_t *rec);

std::string site_label(bcf_srs_t *sr,
                       std::optional<int> file_index = std::nullopt);

[[nodiscard]] Result<Inputs> open_inputs(const Config &config);

[[nodiscard]] Result<HdrPtr> merge_headers(const Inputs &inputs);

bool site_selected(const bcf_srs_t *sr, const ReaderLayout &layout);
