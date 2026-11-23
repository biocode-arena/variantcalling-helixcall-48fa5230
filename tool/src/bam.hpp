#pragma once
#include "inflate.hpp"
#include "types.hpp"

#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <limits>

namespace helix {

struct BaiChunk {
    uint64_t beg;
    uint64_t end;
};

struct BaiIndex {
    bool loaded = false;
    std::unordered_map<uint32_t, std::vector<BaiChunk>> bins;
    std::vector<uint64_t> ioffset;

    bool load(const std::string& bai_path, int32_t target_tid) {
        FILE* fp = std::fopen(bai_path.c_str(), "rb");
        if (!fp) return false;
        char magic[4];
        if (std::fread(magic, 1, 4, fp) != 4 || std::memcmp(magic, "BAI\1", 4) != 0) {
            std::fclose(fp);
            return false;
        }
        int32_t n_ref = 0;
        if (std::fread(&n_ref, 4, 1, fp) != 1 || target_tid < 0 || target_tid >= n_ref) {
            std::fclose(fp);
            return false;
        }
        for (int32_t r = 0; r < n_ref; ++r) {
            int32_t n_bin = 0;
            if (std::fread(&n_bin, 4, 1, fp) != 1) { std::fclose(fp); return false; }
            for (int32_t b = 0; b < n_bin; ++b) {
                uint32_t bin_id = 0;
                int32_t n_chunk = 0;
                if (std::fread(&bin_id, 4, 1, fp) != 1 || std::fread(&n_chunk, 4, 1, fp) != 1) {
                    std::fclose(fp);
                    return false;
                }
                if (r == target_tid && bin_id != 37450u) {
                    auto& vec = bins[bin_id];
                    vec.resize(static_cast<size_t>(n_chunk));
                    if (n_chunk > 0 && std::fread(vec.data(), sizeof(BaiChunk), static_cast<size_t>(n_chunk), fp) != static_cast<size_t>(n_chunk)) {
                        std::fclose(fp);
                        return false;
                    }
                } else {
                    if (n_chunk > 0) std::fseek(fp, static_cast<long>(n_chunk) * 16L, SEEK_CUR);
                }
            }
            int32_t n_intv = 0;
            if (std::fread(&n_intv, 4, 1, fp) != 1) { std::fclose(fp); return false; }
            if (r == target_tid) {
                ioffset.resize(static_cast<size_t>(n_intv));
                if (n_intv > 0 && std::fread(ioffset.data(), sizeof(uint64_t), static_cast<size_t>(n_intv), fp) != static_cast<size_t>(n_intv)) {
                    std::fclose(fp);
                    return false;
                }
                loaded = true;
                std::fclose(fp);
                return true;
            } else {
                if (n_intv > 0) std::fseek(fp, static_cast<long>(n_intv) * 8L, SEEK_CUR);
            }
        }
        std::fclose(fp);
        return false;
    }

    static void reg2bins(int32_t beg, int32_t end, std::vector<uint32_t>& out) {
        out.clear();
        if (end <= beg) return;
        --end;
        out.push_back(0);
        for (int k = 1 + (beg >> 26); k <= 1 + (end >> 26); ++k) out.push_back(static_cast<uint32_t>(k));
        for (int k = 9 + (beg >> 23); k <= 9 + (end >> 23); ++k) out.push_back(static_cast<uint32_t>(k));
        for (int k = 73 + (beg >> 20); k <= 73 + (end >> 20); ++k) out.push_back(static_cast<uint32_t>(k));
        for (int k = 585 + (beg >> 17); k <= 585 + (end >> 17); ++k) out.push_back(static_cast<uint32_t>(k));
        for (int k = 4681 + (beg >> 14); k <= 4681 + (end >> 14); ++k) out.push_back(static_cast<uint32_t>(k));
    }

    // Returns false if [beg, end) definitely has no alignments.
    // Otherwise sets start_voff to the earliest virtual offset that must be scanned.
    bool get_start_voff(int32_t beg, int32_t end, uint64_t& start_voff) const {
        if (!loaded) return false;
        if (beg < 0) beg = 0;
        if (end <= beg) return false;

        uint64_t min_off = 0;
        if (!ioffset.empty()) {
            int32_t k = std::min<int32_t>(beg >> 14, static_cast<int32_t>(ioffset.size()) - 1);
            while (k >= 0 && ioffset[k] == 0) --k;
            if (k >= 0) min_off = ioffset[k];
        }

        std::vector<uint32_t> qbins;
        reg2bins(beg, end, qbins);

        uint64_t min_cbeg = std::numeric_limits<uint64_t>::max();
        bool found = false;
        for (uint32_t b : qbins) {
            auto it = bins.find(b);
            if (it == bins.end()) continue;
            for (const auto& ch : it->second) {
                if (ch.end > min_off) {
                    uint64_t eff_beg = std::max(ch.beg, min_off);
                    if (eff_beg < min_cbeg) {
                        min_cbeg = eff_beg;
                        found = true;
                    }
                }
            }
        }
        if (!found) return false;
        start_voff = min_cbeg;
        return true;
    }
};

// Thread-local BGZF reader operating over an mmap'd BAM file.
struct BgzfCursor {
    const uint8_t* data = nullptr;
    size_t file_size = 0;
    size_t block_file_off = 0;
    size_t next_block_file_off = 0;
    size_t block_pos = 0;
    size_t block_len = 0;
    uint8_t block_buf[65536];
    InflateWorkspace ws;

    void init(const uint8_t* d, size_t sz, uint64_t start_voff) {
        data = d;
        file_size = sz;
        block_file_off = static_cast<size_t>(start_voff >> 16);
        next_block_file_off = block_file_off;
        block_pos = 0;
        block_len = 0;
        if (load_next_block()) {
            size_t uoff = static_cast<size_t>(start_voff & 0xFFFFu);
            if (uoff <= block_len) block_pos = uoff;
        }
    }

    inline uint64_t tell_voff() const {
        return (static_cast<uint64_t>(block_file_off) << 16) | static_cast<uint64_t>(block_pos);
    }

    bool load_next_block() {
        while (next_block_file_off < file_size) {
            size_t comp_sz = 0, uncomp_sz = 0;
            if (!decode_bgzf_block(data, file_size, next_block_file_off, block_buf, comp_sz, uncomp_sz, ws)) {
                return false;
            }
            block_file_off = next_block_file_off;
            next_block_file_off += comp_sz;
            block_pos = 0;
            block_len = uncomp_sz;
            if (uncomp_sz > 0) return true;
        }
        block_pos = 0;
        block_len = 0;
        return false;
    }

    bool read_bytes(void* dst_void, size_t n) {
        uint8_t* dst = static_cast<uint8_t*>(dst_void);
        while (n > 0) {
            if (block_pos >= block_len) {
                if (!load_next_block()) return false;
            }
            size_t avail = block_len - block_pos;
            size_t take = std::min(n, avail);
            std::memcpy(dst, block_buf + block_pos, take);
            dst += take;
            block_pos += take;
            n -= take;
        }
        return true;
    }

    bool skip_bytes(size_t n) {
        while (n > 0) {
            if (block_pos >= block_len) {
                if (!load_next_block()) return false;
            }
            size_t avail = block_len - block_pos;
            size_t take = std::min(n, avail);
            block_pos += take;
            n -= take;
        }
        return true;
    }
};

struct BamFile {
    int fd = -1;
    const uint8_t* data = nullptr;
    size_t file_size = 0;

    Platform platform = Platform::ILLUMINA;
    std::string sample_name = "SAMPLE";
    int32_t chr20_tid = -1;
    int32_t chr20_len = 0;
    uint64_t first_rec_voff = 0;
    BaiIndex bai;

    ~BamFile() { close(); }

    void close() {
        if (data && data != MAP_FAILED) {
            munmap(const_cast<uint8_t*>(data), file_size);
        }
        data = nullptr;
        file_size = 0;
        if (fd >= 0) {
            ::close(fd);
            fd = -1;
        }
    }

    bool open(const std::string& bam_path, const std::string& target_contig = "chr20") {
        fd = ::open(bam_path.c_str(), O_RDONLY);
        if (fd < 0) return false;
        struct stat st;
        if (fstat(fd, &st) != 0 || st.st_size <= 0) { close(); return false; }
        file_size = static_cast<size_t>(st.st_size);
        void* p = mmap(nullptr, file_size, PROT_READ, MAP_PRIVATE, fd, 0);
        if (p == MAP_FAILED) { close(); return false; }
        data = static_cast<const uint8_t*>(p);

        BgzfCursor cur;
        cur.init(data, file_size, 0);
        char magic[4];
        if (!cur.read_bytes(magic, 4) || std::memcmp(magic, "BAM\1", 4) != 0) {
            close();
            return false;
        }
        uint32_t l_text = 0;
        if (!cur.read_bytes(&l_text, 4)) { close(); return false; }
        std::string header_text(l_text, '\0');
        if (l_text > 0 && !cur.read_bytes(header_text.data(), l_text)) { close(); return false; }

        parse_header_rg(header_text);

        int32_t n_ref = 0;
        if (!cur.read_bytes(&n_ref, 4)) { close(); return false; }
        for (int32_t i = 0; i < n_ref; ++i) {
            uint32_t l_name = 0;
            if (!cur.read_bytes(&l_name, 4)) { close(); return false; }
            std::string rname(l_name, '\0');
            if (!cur.read_bytes(rname.data(), l_name)) { close(); return false; }
            if (!rname.empty() && rname.back() == '\0') rname.pop_back();
            int32_t l_ref = 0;
            if (!cur.read_bytes(&l_ref, 4)) { close(); return false; }
            if (rname == target_contig) {
                chr20_tid = i;
                chr20_len = l_ref;
            }
        }
        first_rec_voff = cur.tell_voff();
        if (chr20_tid < 0) { close(); return false; }

        // Load BAI index (or build fast in-memory index if absent)
        if (!bai.load(bam_path + ".bai", chr20_tid)) {
            if (bam_path.size() > 4 && bam_path.substr(bam_path.size() - 4) == ".bam") {
                bai.load(bam_path.substr(0, bam_path.size() - 4) + ".bai", chr20_tid);
            }
        }
        if (!bai.loaded) {
            build_fallback_index();
        }
        return true;
    }

    // Build an in-memory BAI linear + level-5 bin index in one fast scan when .bai is absent
    void build_fallback_index() {
        int32_t n_intv = (chr20_len + 16383) >> 14;
        if (n_intv <= 0) return;
        bai.ioffset.assign(static_cast<size_t>(n_intv), 0);
        bai.bins.clear();
        BgzfCursor cur;
        cur.init(data, file_size, first_rec_voff);
        std::vector<uint8_t> rec;
        rec.reserve(4096);
        uint32_t bsz = 0;
        while (true) {
            uint64_t voff = cur.tell_voff();
            if (!cur.read_bytes(&bsz, 4)) break;
            if (bsz < 32) break;
            if (rec.size() < bsz) rec.resize(bsz);
            if (!cur.read_bytes(rec.data(), bsz)) break;
            int32_t refID, pos;
            uint8_t l_rn;
            uint16_t n_cig, flag;
            std::memcpy(&refID, rec.data() + 0, 4);
            std::memcpy(&pos, rec.data() + 4, 4);
            l_rn = rec[8];
            std::memcpy(&n_cig, rec.data() + 12, 2);
            std::memcpy(&flag, rec.data() + 14, 2);
            if (refID != chr20_tid || (flag & 0x4u) || pos < 0) continue;
            size_t cig_off = 32u + l_rn;
            int32_t rlen = 1;
            if (cig_off + static_cast<size_t>(n_cig) * 4u <= bsz) {
                rlen = std::max(1, cigar_ref_len(reinterpret_cast<const uint32_t*>(rec.data() + cig_off), n_cig));
            }
            int32_t k0 = std::clamp(pos >> 14, 0, n_intv - 1);
            int32_t k1 = std::clamp((pos + rlen - 1) >> 14, 0, n_intv - 1);
            uint64_t end_voff = cur.tell_voff();
            for (int32_t k = k0; k <= k1; ++k) {
                if (bai.ioffset[static_cast<size_t>(k)] == 0) {
                    bai.ioffset[static_cast<size_t>(k)] = voff;
                }
                uint32_t bid = static_cast<uint32_t>(4681 + k);
                auto& chs = bai.bins[bid];
                if (chs.empty()) chs.push_back({voff, end_voff});
                else chs.back().end = end_voff;
            }
        }
        bai.loaded = true;
    }

    void parse_header_rg(const std::string& text) {
        bool found_pl = false;
        bool found_sm = false;
        size_t pos = 0;
        while (pos < text.size()) {
            size_t eol = text.find('\n', pos);
            if (eol == std::string::npos) eol = text.size();
            size_t len = eol - pos;
            if (len > 0 && text[pos + len - 1] == '\r') --len;
            if (len >= 3 && text.compare(pos, 3, "@RG") == 0) {
                size_t p = pos + 3;
                size_t end = pos + len;
                while (p < end) {
                    while (p < end && text[p] == '\t') ++p;
                    size_t next = text.find('\t', p);
                    if (next == std::string::npos || next > end) next = end;
                    if (!found_pl && next - p >= 3 && text.compare(p, 3, "PL:") == 0) {
                        std::string pl = text.substr(p + 3, next - (p + 3));
                        for (char& c : pl) if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
                        if (pl.find("PACBIO") != std::string::npos) platform = Platform::PACBIO;
                        else if (pl.find("ONT") != std::string::npos || pl.find("NANOPORE") != std::string::npos) platform = Platform::ONT;
                        else platform = Platform::ILLUMINA;
                        found_pl = true;
                    }
                    if (!found_sm && next - p >= 3 && text.compare(p, 3, "SM:") == 0) {
                        std::string sm = text.substr(p + 3, next - (p + 3));
                        for (char& c : sm) {
                            if (static_cast<unsigned char>(c) <= 32) c = '_';
                        }
                        if (!sm.empty()) {
                            sample_name = sm;
                            found_sm = true;
                        }
                    }
                    p = next;
                }
            }
            pos = eol + 1;
        }
    }

    static inline int32_t cigar_ref_len(const uint32_t* cigar, uint32_t n) {
        int32_t rlen = 0;
        for (uint32_t i = 0; i < n; ++i) {
            uint32_t op = cigar[i] & 0xFu;
            if (op == 0 || op == 2 || op == 3 || op == 7 || op == 8) {
                rlen += static_cast<int32_t>(cigar[i] >> 4);
            }
        }
        return rlen;
    }

    static inline void parse_aux(
        const uint8_t* aux, size_t aux_len,
        int16_t& as_score, int16_t& xs_score,
        std::vector<uint32_t>& long_cigar, bool want_cg
    ) {
        size_t p = 0;
        while (p + 3 <= aux_len) {
            uint8_t t0 = aux[p], t1 = aux[p + 1], vt = aux[p + 2];
            p += 3;
            auto read_int_val = [&](uint8_t type, int64_t& val) -> bool {
                switch (type) {
                    case 'c': if (p + 1 > aux_len) return false; val = static_cast<int8_t>(aux[p]); p += 1; return true;
                    case 'C': if (p + 1 > aux_len) return false; val = aux[p]; p += 1; return true;
                    case 's': if (p + 2 > aux_len) return false; { int16_t v; std::memcpy(&v, aux + p, 2); val = v; p += 2; return true; }
                    case 'S': if (p + 2 > aux_len) return false; { uint16_t v; std::memcpy(&v, aux + p, 2); val = v; p += 2; return true; }
                    case 'i': if (p + 4 > aux_len) return false; { int32_t v; std::memcpy(&v, aux + p, 4); val = v; p += 4; return true; }
                    case 'I': if (p + 4 > aux_len) return false; { uint32_t v; std::memcpy(&v, aux + p, 4); val = v; p += 4; return true; }
                    default: return false;
                }
            };

            if (vt == 'A') {
                if (p + 1 > aux_len) break;
                p += 1;
            } else if (vt == 'c' || vt == 'C' || vt == 's' || vt == 'S' || vt == 'i' || vt == 'I') {
                int64_t v = 0;
                if (!read_int_val(vt, v)) break;
                if (t0 == 'A' && t1 == 'S') as_score = static_cast<int16_t>(std::clamp<int64_t>(v, -32768, 32767));
                else if (t0 == 'X' && t1 == 'S') xs_score = static_cast<int16_t>(std::clamp<int64_t>(v, -32768, 32767));
            } else if (vt == 'f') {
                if (p + 4 > aux_len) break;
                p += 4;
            } else if (vt == 'Z' || vt == 'H') {
                while (p < aux_len && aux[p] != 0) ++p;
                if (p < aux_len) ++p;
            } else if (vt == 'B') {
                if (p + 5 > aux_len) break;
                uint8_t sub = aux[p];
                uint32_t cnt = 0;
                std::memcpy(&cnt, aux + p + 1, 4);
                p += 5;
                size_t esz = (sub == 'c' || sub == 'C') ? 1 : ((sub == 's' || sub == 'S') ? 2 : 4);
                if (p + static_cast<size_t>(cnt) * esz > aux_len) break;
                if (want_cg && t0 == 'C' && t1 == 'G' && (sub == 'I' || sub == 'i')) {
                    long_cigar.resize(cnt);
                    std::memcpy(long_cigar.data(), aux + p, static_cast<size_t>(cnt) * 4);
                }
                p += static_cast<size_t>(cnt) * esz;
            } else {
                break;
            }
        }
    }

    // Fetch all primary, non-duplicate, mapped reads overlapping [q_beg, q_end) into batch.
    // Thread-safe: each caller passes its own ReadBatch (and uses stack-local BgzfCursor).
    void fetch_region(int32_t q_beg, int32_t q_end, ReadBatch& batch, uint8_t min_mapq = 0, bool parse_as_xs = true) const {
        batch.clear();
        if (q_beg < 0) q_beg = 0;
        if (q_end <= q_beg) return;

        uint64_t start_voff = first_rec_voff;
        if (bai.loaded) {
            if (!bai.get_start_voff(q_beg, q_end, start_voff)) {
                return; // Definitely empty region
            }
        }

        static constexpr char BAM_SEQ_TBL[16] = {
            '=', 'A', 'C', 'M', 'G', 'R', 'S', 'V',
            'T', 'W', 'Y', 'H', 'K', 'D', 'B', 'N'
        };

        BgzfCursor cur;
        cur.init(data, file_size, start_voff);
        std::vector<uint8_t> rec;
        rec.reserve(4096);
        std::vector<uint32_t> cg_buf;

        uint32_t block_size = 0;
        // Per-256bp-bin read counter to gracefully downsample extreme (>400x) pericentromeric satellite pileups
        int32_t cur_pos_bin = -1;
        uint32_t cur_bin_cnt = 0;
        const uint32_t bin_cap = (platform == Platform::ILLUMINA) ? 450u : 180u;

        while (cur.read_bytes(&block_size, 4)) {
            if (block_size < 32) break;
            if (rec.size() < block_size) rec.resize(block_size);
            if (!cur.read_bytes(rec.data(), block_size)) break;

            int32_t refID, pos, next_refID, next_pos, tlen;
            uint8_t l_read_name, mapq;
            uint16_t bin, n_cigar_op, flag;
            uint32_t l_seq;
            std::memcpy(&refID, rec.data() + 0, 4);
            std::memcpy(&pos, rec.data() + 4, 4);
            l_read_name = rec[8];
            mapq = rec[9];
            std::memcpy(&bin, rec.data() + 10, 2);
            std::memcpy(&n_cigar_op, rec.data() + 12, 2);
            std::memcpy(&flag, rec.data() + 14, 2);
            std::memcpy(&l_seq, rec.data() + 16, 4);
            std::memcpy(&next_refID, rec.data() + 20, 4);
            std::memcpy(&next_pos, rec.data() + 24, 4);
            std::memcpy(&tlen, rec.data() + 28, 4);

            if (refID != chr20_tid) {
                if (refID > chr20_tid || refID < 0) break;
                continue;
            }
            if (pos >= q_end) break;

            // Filter unmapped, secondary, QC-fail, duplicate, supplementary
            if (flag & 0xF04u) continue;
            if (mapq < min_mapq) continue;
            if (l_seq == 0 || n_cigar_op == 0) continue;

            // Deterministic pair-consistent cap ONLY on extreme (>300x-500x) satellite pileups
            int32_t pbin = pos >> 8;
            if (pbin != cur_pos_bin) { cur_pos_bin = pbin; cur_bin_cnt = 0; }
            ++cur_bin_cnt;
            uint64_t qh = fnv1a_hash(rec.data() + 32, l_read_name > 0 ? l_read_name - 1 : 0);
            if (cur_bin_cnt > bin_cap) {
                if (cur_bin_cnt > bin_cap * 16u) {
                    if ((qh & 63ULL) != 0ULL) continue;
                } else if (cur_bin_cnt > bin_cap * 4u) {
                    if ((qh & 15ULL) != 0ULL) continue;
                } else {
                    if ((qh & 3ULL) != 0ULL) continue;
                }
            }

            size_t cigar_byte_off = 32u + l_read_name;
            size_t seq_byte_off = cigar_byte_off + static_cast<size_t>(n_cigar_op) * 4u;
            size_t qual_byte_off = seq_byte_off + ((static_cast<size_t>(l_seq) + 1u) >> 1);
            size_t aux_byte_off = qual_byte_off + l_seq;
            if (aux_byte_off > block_size) continue;

            const uint32_t* cigar_ptr = reinterpret_cast<const uint32_t*>(rec.data() + cigar_byte_off);
            uint32_t actual_n_cigar = n_cigar_op;

            // Check for SAMv1 long CIGAR (CG:B,I,...) placeholder: [l_seq S, ref_len N]
            bool has_cg_placeholder = (n_cigar_op == 2 &&
                                       (cigar_ptr[0] & 0xFu) == 4u &&
                                       (cigar_ptr[0] >> 4) == l_seq &&
                                       (cigar_ptr[1] & 0xFu) == 3u);

            int16_t as_sc = -1, xs_sc = -1;
            cg_buf.clear();
            if (has_cg_placeholder || (parse_as_xs && aux_byte_off < block_size)) {
                parse_aux(rec.data() + aux_byte_off, block_size - aux_byte_off,
                          as_sc, xs_sc, cg_buf, has_cg_placeholder);
                if (has_cg_placeholder && !cg_buf.empty()) {
                    cigar_ptr = cg_buf.data();
                    actual_n_cigar = static_cast<uint32_t>(cg_buf.size());
                }
            }

            int32_t rlen = cigar_ref_len(cigar_ptr, actual_n_cigar);
            int32_t ref_end = pos + rlen;
            if (ref_end <= q_beg) continue;

            ReadMeta rm;
            rm.pos = pos;
            rm.ref_end = ref_end;
            rm.qname_hash = qh;
            rm.cigar_off = static_cast<uint64_t>(batch.cigars.size());
            rm.cigar_len = actual_n_cigar;
            rm.seq_off = static_cast<uint64_t>(batch.seqs.size());
            rm.seq_len = l_seq;
            rm.flag = flag;
            rm.mapq = mapq;
            rm.hp = 0;
            rm.as_score = as_sc;
            rm.xs_score = xs_sc;
            rm.mate_pos = (next_refID == chr20_tid) ? next_pos : -1;
            rm.tlen = tlen;

            // Record left/right soft+hard clips
            if (actual_n_cigar > 0) {
                uint32_t op0 = cigar_ptr[0] & 0xFu;
                if (op0 == 4 || op0 == 5) rm.left_clip = static_cast<int32_t>(cigar_ptr[0] >> 4);
                uint32_t opL = cigar_ptr[actual_n_cigar - 1] & 0xFu;
                if (opL == 4 || opL == 5) rm.right_clip = static_cast<int32_t>(cigar_ptr[actual_n_cigar - 1] >> 4);
            }

            batch.cigars.insert(batch.cigars.end(), cigar_ptr, cigar_ptr + actual_n_cigar);

            const uint8_t* sp = rec.data() + seq_byte_off;
            size_t old_seq_sz = batch.seqs.size();
            batch.seqs.resize(old_seq_sz + l_seq);
            char* dst_seq = batch.seqs.data() + old_seq_sz;
            uint32_t i = 0;
            for (; i + 1 < l_seq; i += 2) {
                uint8_t b = sp[i >> 1];
                dst_seq[i] = BAM_SEQ_TBL[b >> 4];
                dst_seq[i + 1] = BAM_SEQ_TBL[b & 0xFu];
            }
            if (i < l_seq) {
                dst_seq[i] = BAM_SEQ_TBL[sp[i >> 1] >> 4];
            }

            const uint8_t* qp = rec.data() + qual_byte_off;
            size_t old_qual_sz = batch.quals.size();
            batch.quals.resize(old_qual_sz + l_seq);
            uint8_t* dst_qual = batch.quals.data() + old_qual_sz;
            if (qp[0] == 255) {
                std::memset(dst_qual, 20, l_seq);
            } else {
                std::memcpy(dst_qual, qp, l_seq);
            }

            batch.reads.push_back(rm);
        }
    }
};

} // namespace helix
