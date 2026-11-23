#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace helix {

enum class Platform : uint8_t {
    ILLUMINA = 0,
    PACBIO = 1,
    ONT = 2
};

inline const char* platform_name(Platform p) {
    switch (p) {
        case Platform::ILLUMINA: return "ILLUMINA";
        case Platform::PACBIO:   return "PACBIO";
        case Platform::ONT:      return "ONT";
    }
    return "ILLUMINA";
}

// Flat-arena Read metadata: sequence, qualities, and CIGAR live in ReadBatch contiguous vectors.
struct ReadMeta {
    int32_t pos = 0;        // 0-based reference start
    int32_t ref_end = 0;    // 0-based reference end (exclusive)
    uint64_t qname_hash = 0;
    uint64_t cigar_off = 0;
    uint64_t seq_off = 0;
    uint32_t cigar_len = 0;
    uint32_t seq_len = 0;
    uint16_t flag = 0;
    uint8_t mapq = 0;
    uint8_t hp = 0;         // 0 = unphased, 1 = HP1, 2 = HP2
    int16_t as_score = -1;
    int16_t xs_score = -1;
    int32_t mate_pos = -1;
    int32_t tlen = 0;
    int32_t left_clip = 0;
    int32_t right_clip = 0;
    int32_t nm_approx = 0;

    inline bool is_rev() const { return (flag & 0x10u) != 0; }
    inline bool is_paired() const { return (flag & 0x1u) != 0; }
    inline bool is_proper_pair() const { return (flag & 0x2u) != 0; }
    inline bool is_read1() const { return (flag & 0x40u) != 0; }
};

struct ReadBatch {
    std::vector<ReadMeta> reads;
    std::vector<uint32_t> cigars;
    std::vector<char> seqs;
    std::vector<uint8_t> quals;

    void clear() {
        reads.clear();
        cigars.clear();
        seqs.clear();
        quals.clear();
    }

    void reserve_for_short(size_t n_reads) {
        reads.reserve(n_reads);
        cigars.reserve(n_reads * 2);
        seqs.reserve(n_reads * 152);
        quals.reserve(n_reads * 152);
    }

    inline const uint32_t* cigar_ptr(const ReadMeta& r) const { return cigars.data() + r.cigar_off; }
    inline const char* seq_ptr(const ReadMeta& r) const { return seqs.data() + r.seq_off; }
    inline const uint8_t* qual_ptr(const ReadMeta& r) const { return quals.data() + r.seq_off; }
};

struct VcfRecord {
    int32_t pos = 0; // 1-based VCF position
    std::string ref;
    std::vector<std::string> alts;
    double qual = 0.0;
    std::string filter = "PASS";
    int gt1 = 0;
    int gt2 = 1;
    bool phased = false;
    int gq = 0;
    int dp = 0;
    std::vector<int> ad;
    std::string info;
};

inline uint8_t base_to_idx(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

inline char idx_to_base(uint8_t i) {
    static constexpr char T[5] = {'A', 'C', 'G', 'T', 'N'};
    return i < 4 ? T[i] : 'N';
}

inline uint64_t fnv1a_hash(const uint8_t* data, size_t len) {
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < len; ++i) {
        h ^= static_cast<uint64_t>(data[i]);
        h *= 1099511628211ULL;
    }
    return h;
}

} // namespace helix
