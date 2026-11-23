#pragma once
#include <cstdint>
#include <cstring>
#include <algorithm>

namespace helix {

struct HuffTable {
    static constexpr int FAST_BITS = 10;
    static constexpr int FAST_MASK = (1 << FAST_BITS) - 1;
    static constexpr int SUB_BITS = 5;
    static constexpr int SUB_SIZE = 1 << SUB_BITS;

    // Entry encoding:
    // Direct (bit 15 == 0): (sym << 4) | len   (len in 1..10, 0 = invalid)
    // Indirect (bit 15 == 1): 0x8000 | sub_table_index
    uint16_t fast[1 << FAST_BITS];
    uint16_t sub[288 * SUB_SIZE];
    int sub_used = 0;

    static inline uint32_t reverse_bits(uint32_t code, int len) {
        uint32_t r = 0;
        for (int i = 0; i < len; ++i) {
            r = (r << 1) | (code & 1u);
            code >>= 1;
        }
        return r;
    }

    bool build(const uint8_t* lens, int num_syms) {
        int count[16] = {};
        int max_len = 0;
        for (int i = 0; i < num_syms; ++i) {
            if (lens[i] > 15) return false;
            if (lens[i] > 0) {
                count[lens[i]]++;
                if (lens[i] > max_len) max_len = lens[i];
            }
        }
        std::memset(fast, 0, sizeof(fast));
        sub_used = 0;
        if (max_len == 0) {
            // Empty tree (valid e.g. for unused distance table)
            return true;
        }

        int next_code[16] = {};
        int code = 0;
        for (int bits = 1; bits <= 15; ++bits) {
            code = (code + count[bits - 1]) << 1;
            next_code[bits] = code;
        }

        for (int sym = 0; sym < num_syms; ++sym) {
            int len = lens[sym];
            if (len == 0) continue;
            uint32_t c = static_cast<uint32_t>(next_code[len]++);
            uint32_t rev = reverse_bits(c, len);
            if (len <= FAST_BITS) {
                uint16_t entry = static_cast<uint16_t>((sym << 4) | len);
                uint32_t step = 1u << len;
                for (uint32_t idx = rev; idx < (1u << FAST_BITS); idx += step) {
                    fast[idx] = entry;
                }
            } else {
                uint32_t prefix = rev & FAST_MASK;
                uint32_t suffix = rev >> FAST_BITS;
                int sub_idx;
                if ((fast[prefix] & 0x8000u) == 0) {
                    if (sub_used >= 288) return false;
                    sub_idx = sub_used++;
                    std::memset(&sub[sub_idx * SUB_SIZE], 0, SUB_SIZE * sizeof(uint16_t));
                    fast[prefix] = static_cast<uint16_t>(0x8000u | sub_idx);
                } else {
                    sub_idx = fast[prefix] & 0x7FFFu;
                }
                int rem_len = len - FAST_BITS;
                uint16_t entry = static_cast<uint16_t>((sym << 4) | rem_len);
                uint32_t step = 1u << rem_len;
                uint16_t* tbl = &sub[sub_idx * SUB_SIZE];
                for (uint32_t idx = suffix; idx < SUB_SIZE; idx += step) {
                    tbl[idx] = entry;
                }
            }
        }
        return true;
    }
};

struct InflateWorkspace {
    HuffTable litlen;
    HuffTable dist;
    HuffTable fixed_litlen;
    HuffTable fixed_dist;
    bool fixed_init = false;

    void init_fixed() {
        if (fixed_init) return;
        uint8_t ll[288];
        for (int i = 0; i <= 143; ++i) ll[i] = 8;
        for (int i = 144; i <= 255; ++i) ll[i] = 9;
        for (int i = 256; i <= 279; ++i) ll[i] = 7;
        for (int i = 280; i <= 287; ++i) ll[i] = 8;
        fixed_litlen.build(ll, 288);
        uint8_t dl[32];
        for (int i = 0; i < 32; ++i) dl[i] = 5;
        fixed_dist.build(dl, 32);
        fixed_init = true;
    }
};

struct BitReader {
    const uint8_t* ptr;
    const uint8_t* end;
    uint64_t buf = 0;
    int cnt = 0;

    BitReader(const uint8_t* p, const uint8_t* e) : ptr(p), end(e) {}

    inline void refill() {
        if (cnt <= 31 && ptr + 4 <= end) {
            uint32_t v;
            std::memcpy(&v, ptr, 4);
            buf |= static_cast<uint64_t>(v) << cnt;
            ptr += 4;
            cnt += 32;
        } else {
            while (cnt <= 56 && ptr < end) {
                buf |= static_cast<uint64_t>(*ptr++) << cnt;
                cnt += 8;
            }
        }
    }

    inline uint32_t read_bits(int n) {
        if (cnt < n) refill();
        uint32_t v = static_cast<uint32_t>(buf & ((1ULL << n) - 1));
        buf >>= n;
        cnt -= n;
        return v;
    }

    inline int decode_huff(const HuffTable& t) {
        if (cnt < 15) refill();
        uint16_t e = t.fast[buf & HuffTable::FAST_MASK];
        if ((e & 0x8000u) == 0) {
            int len = e & 0xF;
            if (len == 0 || len > cnt) return -1;
            buf >>= len;
            cnt -= len;
            return e >> 4;
        }
        int sub_idx = e & 0x7FFFu;
        buf >>= HuffTable::FAST_BITS;
        cnt -= HuffTable::FAST_BITS;
        if (cnt < 0) return -1;
        uint16_t se = t.sub[sub_idx * HuffTable::SUB_SIZE + (buf & (HuffTable::SUB_SIZE - 1))];
        int rem_len = se & 0xF;
        if (rem_len == 0 || rem_len > cnt) return -1;
        buf >>= rem_len;
        cnt -= rem_len;
        return se >> 4;
    }

    inline void align_byte() {
        int drop = cnt & 7;
        buf >>= drop;
        cnt -= drop;
        // Push unused full bytes back to ptr
        int back = cnt >> 3;
        ptr -= back;
        buf = 0;
        cnt = 0;
    }
};

// Inflate raw DEFLATE stream into out[0..out_cap). Returns decoded length, or -1 on error.
inline int inflate_raw(const uint8_t* in, size_t in_len, uint8_t* out, size_t out_cap, InflateWorkspace& ws) {
    static constexpr uint16_t LEN_BASE[29] = {
        3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258
    };
    static constexpr uint8_t LEN_EXTRA[29] = {
        0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0
    };
    static constexpr uint16_t DIST_BASE[30] = {
        1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,
        1025,1537,2049,3073,4097,6145,8193,12289,16385,24577
    };
    static constexpr uint8_t DIST_EXTRA[30] = {
        0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13
    };
    static constexpr uint8_t CL_ORDER[19] = {
        16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15
    };

    BitReader br(in, in + in_len);
    size_t out_pos = 0;
    uint32_t bfinal = 0;

    do {
        bfinal = br.read_bits(1);
        uint32_t btype = br.read_bits(2);
        if (btype == 0) {
            br.align_byte();
            if (br.ptr + 4 > br.end) return -1;
            uint16_t len = static_cast<uint16_t>(br.ptr[0] | (br.ptr[1] << 8));
            uint16_t nlen = static_cast<uint16_t>(br.ptr[2] | (br.ptr[3] << 8));
            br.ptr += 4;
            if ((len ^ 0xFFFFu) != nlen) return -1;
            if (br.ptr + len > br.end || out_pos + len > out_cap) return -1;
            std::memcpy(out + out_pos, br.ptr, len);
            br.ptr += len;
            out_pos += len;
        } else if (btype == 1 || btype == 2) {
            const HuffTable* ll_tbl;
            const HuffTable* d_tbl;
            if (btype == 1) {
                ws.init_fixed();
                ll_tbl = &ws.fixed_litlen;
                d_tbl = &ws.fixed_dist;
            } else {
                int hlit = static_cast<int>(br.read_bits(5)) + 257;
                int hdist = static_cast<int>(br.read_bits(5)) + 1;
                int hclen = static_cast<int>(br.read_bits(4)) + 4;
                if (hlit > 286 || hdist > 30) return -1;

                uint8_t cl_lens[19] = {};
                for (int i = 0; i < hclen; ++i) {
                    cl_lens[CL_ORDER[i]] = static_cast<uint8_t>(br.read_bits(3));
                }
                if (!ws.litlen.build(cl_lens, 19)) return -1;

                uint8_t lengths[320];
                int total = hlit + hdist;
                int idx = 0;
                while (idx < total) {
                    int sym = br.decode_huff(ws.litlen);
                    if (sym < 0) return -1;
                    if (sym < 16) {
                        lengths[idx++] = static_cast<uint8_t>(sym);
                    } else if (sym == 16) {
                        if (idx == 0) return -1;
                        int rep = static_cast<int>(br.read_bits(2)) + 3;
                        if (idx + rep > total) return -1;
                        uint8_t prev = lengths[idx - 1];
                        for (int k = 0; k < rep; ++k) lengths[idx++] = prev;
                    } else if (sym == 17) {
                        int rep = static_cast<int>(br.read_bits(3)) + 3;
                        if (idx + rep > total) return -1;
                        for (int k = 0; k < rep; ++k) lengths[idx++] = 0;
                    } else if (sym == 18) {
                        int rep = static_cast<int>(br.read_bits(7)) + 11;
                        if (idx + rep > total) return -1;
                        for (int k = 0; k < rep; ++k) lengths[idx++] = 0;
                    } else {
                        return -1;
                    }
                }
                if (!ws.litlen.build(lengths, hlit)) return -1;
                if (!ws.dist.build(lengths + hlit, hdist)) return -1;
                ll_tbl = &ws.litlen;
                d_tbl = &ws.dist;
            }

            while (true) {
                int sym = br.decode_huff(*ll_tbl);
                if (sym < 0) return -1;
                if (sym < 256) {
                    if (out_pos >= out_cap) return -1;
                    out[out_pos++] = static_cast<uint8_t>(sym);
                } else if (sym == 256) {
                    break;
                } else {
                    int li = sym - 257;
                    if (li >= 29) return -1;
                    size_t len = LEN_BASE[li];
                    if (LEN_EXTRA[li]) len += br.read_bits(LEN_EXTRA[li]);

                    int dsym = br.decode_huff(*d_tbl);
                    if (dsym < 0 || dsym >= 30) return -1;
                    size_t dist = DIST_BASE[dsym];
                    if (DIST_EXTRA[dsym]) dist += br.read_bits(DIST_EXTRA[dsym]);

                    if (dist == 0 || dist > out_pos || out_pos + len > out_cap) return -1;
                    uint8_t* dst = out + out_pos;
                    const uint8_t* src = dst - dist;
                    if (dist >= 8 && out_pos + len + 8 <= out_cap) {
                        size_t rem = len;
                        while (rem > 0) {
                            std::memcpy(dst, src, 8);
                            dst += 8;
                            src += 8;
                            rem = (rem > 8) ? (rem - 8) : 0;
                        }
                    } else if (dist >= len) {
                        std::memcpy(dst, src, len);
                    } else {
                        for (size_t k = 0; k < len; ++k) dst[k] = src[k];
                    }
                    out_pos += len;
                }
            }
        } else {
            return -1;
        }
    } while (!bfinal);

    return static_cast<int>(out_pos);
}

// Parse and decompress one BGZF block starting at data[offset..file_size).
// Outputs compressed block size (comp_size) and uncompressed size (uncomp_size) into out[65536].
inline bool decode_bgzf_block(
    const uint8_t* data, size_t file_size, size_t offset,
    uint8_t* out, size_t& comp_size, size_t& uncomp_size,
    InflateWorkspace& ws
) {
    if (offset + 18 > file_size) return false;
    const uint8_t* p = data + offset;
    if (p[0] != 31 || p[1] != 139 || p[2] != 8) return false;
    uint8_t flg = p[3];
    size_t pos = 10;
    size_t bsize = 0;
    bool has_bc = false;

    if (flg & 4) {
        if (offset + pos + 2 > file_size) return false;
        uint16_t xlen = static_cast<uint16_t>(p[pos] | (p[pos + 1] << 8));
        pos += 2;
        if (offset + pos + xlen > file_size) return false;
        size_t xend = pos + xlen;
        while (pos + 4 <= xend) {
            uint8_t si1 = p[pos];
            uint8_t si2 = p[pos + 1];
            uint16_t slen = static_cast<uint16_t>(p[pos + 2] | (p[pos + 3] << 8));
            pos += 4;
            if (si1 == 'B' && si2 == 'C' && slen == 2 && pos + 2 <= xend) {
                bsize = static_cast<size_t>(p[pos] | (p[pos + 1] << 8)) + 1;
                has_bc = true;
            }
            pos += slen;
        }
        pos = xend;
    }
    if (!has_bc || bsize < 18 || offset + bsize > file_size) return false;

    if (flg & 8) {
        while (pos < bsize && p[pos] != 0) ++pos;
        ++pos;
    }
    if (flg & 16) {
        while (pos < bsize && p[pos] != 0) ++pos;
        ++pos;
    }
    if (flg & 2) pos += 2;
    if (pos + 8 > bsize) return false;

    size_t deflate_len = bsize - 8 - pos;
    int decoded = inflate_raw(p + pos, deflate_len, out, 65536, ws);
    if (decoded < 0) return false;

    // Verify ISIZE matches decoded length
    uint32_t isize;
    std::memcpy(&isize, p + bsize - 4, 4);
    if (static_cast<uint32_t>(decoded) != isize) return false;

    comp_size = bsize;
    uncomp_size = static_cast<size_t>(decoded);
    return true;
}

} // namespace helix
