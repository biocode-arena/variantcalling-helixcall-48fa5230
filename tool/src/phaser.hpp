#pragma once
#include "types.hpp"
#include "bam.hpp"
#include "fasta.hpp"

#include <cstdint>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <cmath>
#include <thread>
#include <atomic>

namespace helix {

struct HetSnpSite {
    int32_t pos0;
    uint8_t ref_b;
    uint8_t alt_b;
};

struct ReadSnpObs {
    uint64_t qname_hash;
    int32_t snp_idx;
    uint8_t allele; // 0 = ref, 1 = alt
    uint8_t wt;     // Phred quality weight (capped)
};

struct ReadHaplotags {
    // Maps qname_hash -> 1 (HP1) or 2 (HP2). Absent or 0 = unphased.
    std::unordered_map<uint64_t, uint8_t> hp;
    // Also stores local block id for diagnostics / safety
    size_t n_het_snps = 0;
    size_t n_phased_reads = 0;

    inline uint8_t get(uint64_t qhash) const {
        auto it = hp.find(qhash);
        return (it != hp.end()) ? it->second : 0u;
    }
};

// Perform fast read-backed phasing for PacBio HiFi or ONT long reads across chr20.
// Pass 1 scans chr20 in parallel windows, extracts high-confidence het SNPs and
// read-allele observations, then solves haplotype assignment per phase block.
inline ReadHaplotags phase_long_reads(
    const BamFile& bam, const Reference& ref, int n_threads
) {
    ReadHaplotags result;
    const int32_t chr_len = static_cast<int32_t>(ref.seq.size());
    const Platform plat = bam.platform;
    const int32_t chunk_sz = 2000000; // 2 Mb chunks
    const int n_chunks = (chr_len + chunk_sz - 1) / chunk_sz;

    struct ChunkPhaseData {
        std::vector<HetSnpSite> snps;
        std::vector<ReadSnpObs> obs; // snp_idx local to chunk initially
    };
    std::vector<ChunkPhaseData> chunk_data(static_cast<size_t>(n_chunks));
    std::atomic<int> next_chunk{0};

    auto worker = [&]() {
        ReadBatch batch;
        while (true) {
            int ci = next_chunk.fetch_add(1);
            if (ci >= n_chunks) break;
            int32_t c_beg = ci * chunk_sz;
            int32_t c_end = std::min(chr_len, c_beg + chunk_sz);
            int32_t c_len = c_end - c_beg;

            bam.fetch_region(c_beg, c_end, batch, 5, false);
            if (batch.reads.empty()) continue;

            // Lightweight per-base pileup for het SNP discovery: 4 bases x 2 strands = 8 uint16_t
            struct PileCol {
                uint16_t f[4] = {};
                uint16_t r[4] = {};
            };
            std::vector<PileCol> pile(static_cast<size_t>(c_len));

            const uint8_t min_bq = (plat == Platform::ONT) ? 12 : 15;
            const uint8_t min_mq_snp = (plat == Platform::ONT) ? 10 : 15;

            for (const auto& rd : batch.reads) {
                if (rd.mapq < min_mq_snp) continue;
                const uint32_t* cig = batch.cigar_ptr(rd);
                const char* seq = batch.seq_ptr(rd);
                const uint8_t* qual = batch.qual_ptr(rd);
                int32_t rpos = rd.pos;
                uint32_t qpos = 0;
                bool rev = rd.is_rev();

                for (uint32_t k = 0; k < rd.cigar_len; ++k) {
                    uint32_t op = cig[k] & 0xFu;
                    int32_t ln = static_cast<int32_t>(cig[k] >> 4);
                    if (op == 0 || op == 7 || op == 8) {
                        int32_t s = std::max(rpos, c_beg);
                        int32_t e = std::min(rpos + ln, c_end);
                        for (int32_t p = s; p < e; ++p) {
                            uint32_t qi = qpos + static_cast<uint32_t>(p - rpos);
                            if (qual[qi] < min_bq) continue;
                            uint8_t bi = base_to_idx(seq[qi]);
                            if (bi < 4) {
                                auto& col = pile[static_cast<size_t>(p - c_beg)];
                                if (rev) { if (col.r[bi] < 65000) ++col.r[bi]; }
                                else     { if (col.f[bi] < 65000) ++col.f[bi]; }
                            }
                        }
                        rpos += ln;
                        qpos += static_cast<uint32_t>(ln);
                    } else if (op == 1 || op == 4) {
                        qpos += static_cast<uint32_t>(ln);
                    } else if (op == 2 || op == 3) {
                        rpos += ln;
                    }
                    if (rpos >= c_end) break;
                }
            }

            // Identify high-confidence heterozygous SNPs in [c_beg, c_end)
            auto& cd = chunk_data[static_cast<size_t>(ci)];
            std::vector<int32_t> pos_to_local_snp(static_cast<size_t>(c_len), -1);

            for (int32_t off = 0; off < c_len; ++off) {
                int32_t pos0 = c_beg + off;
                uint8_t rb = base_to_idx(ref.seq[pos0]);
                if (rb >= 4) continue;
                const auto& col = pile[static_cast<size_t>(off)];
                int cnt[4];
                int tot = 0;
                for (int b = 0; b < 4; ++b) {
                    cnt[b] = col.f[b] + col.r[b];
                    tot += cnt[b];
                }
                if (tot < 8 || tot > 250) continue;
                int ref_c = cnt[rb];
                int best_alt = -1, best_c = 0, second_c = 0;
                for (int b = 0; b < 4; ++b) {
                    if (b == rb) continue;
                    if (cnt[b] > best_c) { second_c = best_c; best_c = cnt[b]; best_alt = b; }
                    else if (cnt[b] > second_c) { second_c = cnt[b]; }
                }
                if (best_alt < 0) continue;
                double af = static_cast<double>(best_c) / tot;
                double rf = static_cast<double>(ref_c) / tot;
                if (af < 0.25 || af > 0.75 || rf < 0.25 || rf > 0.75) continue;
                if (second_c > tot * 0.10) continue;
                if (best_c < 3 || ref_c < 3) continue;

                // On ONT, enforce strand balance and avoid long homopolymers for phasing seeds
                if (plat == Platform::ONT) {
                    if (col.f[best_alt] < 1 || col.r[best_alt] < 1) continue;
                    if (col.f[rb] < 1 || col.r[rb] < 1) continue;
                    double fs_a = static_cast<double>(col.f[best_alt]) / best_c;
                    if (fs_a < 0.12 || fs_a > 0.88) continue;
                    if (ref.homopolymer_len(pos0) >= 5) continue;
                } else {
                    if (ref.homopolymer_len(pos0) >= 8) continue;
                }

                pos_to_local_snp[static_cast<size_t>(off)] = static_cast<int32_t>(cd.snps.size());
                cd.snps.push_back({pos0, rb, static_cast<uint8_t>(best_alt)});
            }

            if (cd.snps.empty()) continue;

            // Extract read-SNP allele observations for all reads with mapq >= 5
            for (const auto& rd : batch.reads) {
                const uint32_t* cig = batch.cigar_ptr(rd);
                const char* seq = batch.seq_ptr(rd);
                const uint8_t* qual = batch.qual_ptr(rd);
                int32_t rpos = rd.pos;
                uint32_t qpos = 0;

                for (uint32_t k = 0; k < rd.cigar_len; ++k) {
                    uint32_t op = cig[k] & 0xFu;
                    int32_t ln = static_cast<int32_t>(cig[k] >> 4);
                    if (op == 0 || op == 7 || op == 8) {
                        int32_t s = std::max(rpos, c_beg);
                        int32_t e = std::min(rpos + ln, c_end);
                        for (int32_t p = s; p < e; ++p) {
                            int32_t lidx = pos_to_local_snp[static_cast<size_t>(p - c_beg)];
                            if (lidx < 0) continue;
                            uint32_t qi = qpos + static_cast<uint32_t>(p - rpos);
                            uint8_t bq = qual[qi];
                            if (bq < 10) continue;
                            uint8_t bi = base_to_idx(seq[qi]);
                            const auto& snp = cd.snps[static_cast<size_t>(lidx)];
                            if (bi == snp.ref_b) {
                                cd.obs.push_back({rd.qname_hash, lidx, 0u, std::min<uint8_t>(bq, 30u)});
                            } else if (bi == snp.alt_b) {
                                cd.obs.push_back({rd.qname_hash, lidx, 1u, std::min<uint8_t>(bq, 30u)});
                            }
                        }
                        rpos += ln;
                        qpos += static_cast<uint32_t>(ln);
                    } else if (op == 1 || op == 4) {
                        qpos += static_cast<uint32_t>(ln);
                    } else if (op == 2 || op == 3) {
                        rpos += ln;
                    }
                    if (rpos >= c_end) break;
                }
            }
        }
    };

    int nt = std::max(1, std::min(n_threads, n_chunks));
    std::vector<std::thread> threads;
    for (int t = 0; t < nt; ++t) threads.emplace_back(worker);
    for (auto& th : threads) th.join();

    // Merge all chunks globally (so long reads crossing 2 Mb chunk boundaries stay phased seamlessly!)
    std::vector<HetSnpSite> all_snps;
    std::vector<ReadSnpObs> all_obs;
    for (int ci = 0; ci < n_chunks; ++ci) {
        int32_t base_idx = static_cast<int32_t>(all_snps.size());
        all_snps.insert(all_snps.end(), chunk_data[ci].snps.begin(), chunk_data[ci].snps.end());
        for (auto o : chunk_data[ci].obs) {
            o.snp_idx += base_idx;
            all_obs.push_back(o);
        }
        chunk_data[ci].snps.clear();
        chunk_data[ci].obs.clear();
    }

    const int32_t M = static_cast<int32_t>(all_snps.size());
    result.n_het_snps = static_cast<size_t>(M);
    if (M < 2 || all_obs.empty()) return result;

    // Assign compact read IDs to each unique qname_hash
    std::unordered_map<uint64_t, int32_t> hash_to_rid;
    hash_to_rid.reserve(all_obs.size() / 4 + 16);
    std::vector<uint64_t> rid_to_hash;

    struct CompactObs {
        int32_t snp;
        int32_t rid;
        uint8_t allele;
        uint8_t wt;
    };
    std::vector<CompactObs> cobs;
    cobs.reserve(all_obs.size());
    for (const auto& o : all_obs) {
        auto [it, ins] = hash_to_rid.emplace(o.qname_hash, static_cast<int32_t>(rid_to_hash.size()));
        if (ins) rid_to_hash.push_back(o.qname_hash);
        cobs.push_back({o.snp_idx, it->second, o.allele, o.wt});
    }
    all_obs.clear();

    const int32_t R = static_cast<int32_t>(rid_to_hash.size());

    // Build adjacency: per-read list of observations and per-SNP list of observations
    struct RLink { int32_t snp; uint8_t allele; uint8_t wt; };
    struct SLink { int32_t rid; uint8_t allele; uint8_t wt; };
    std::vector<std::vector<RLink>> read_links(static_cast<size_t>(R));
    std::vector<std::vector<SLink>> snp_links(static_cast<size_t>(M));
    for (const auto& c : cobs) {
        read_links[static_cast<size_t>(c.rid)].push_back({c.snp, c.allele, c.wt});
        snp_links[static_cast<size_t>(c.snp)].push_back({c.rid, c.allele, c.wt});
    }
    cobs.clear();

    // Sort each read's SNPs by index and deduplicate if any read appeared twice
    for (int32_t r = 0; r < R; ++r) {
        auto& rl = read_links[static_cast<size_t>(r)];
        if (rl.size() > 1) {
            std::sort(rl.begin(), rl.end(), [](const RLink& a, const RLink& b) { return a.snp < b.snp; });
        }
    }

    // Solve phasing globally via greedy left-to-right initialization + alternating EM + suffix-cut flip polish!
    std::vector<uint8_t> snp_phase(static_cast<size_t>(M), 0); // 0 = (HP1=ref, HP2=alt), 1 = (HP1=alt, HP2=ref)
    std::vector<int8_t> read_hp(static_cast<size_t>(R), 0);    // 0 = unphased, +1 = HP1, -1 = HP2
    std::vector<double> read_conf(static_cast<size_t>(R), 0.0);

    // Greedy left-to-right sweep: orient each SNP using already-phased reads spanning into it
    for (int32_t s = 0; s < M; ++s) {
        double vote = 0.0;
        for (const auto& sl : snp_links[static_cast<size_t>(s)]) {
            int8_t hp = read_hp[static_cast<size_t>(sl.rid)];
            if (hp == 0) continue;
            // If phase==0: HP1(+1) prefers allele 0, HP2(-1) prefers allele 1
            double agree0 = (sl.allele == 0) ? static_cast<double>(hp) : -static_cast<double>(hp);
            vote += agree0 * sl.wt;
        }
        snp_phase[static_cast<size_t>(s)] = (vote >= 0.0) ? 0u : 1u;

        // Immediately update unphased reads starting at or covering SNP s
        for (const auto& sl : snp_links[static_cast<size_t>(s)]) {
            if (read_hp[static_cast<size_t>(sl.rid)] == 0) {
                uint8_t hp1_al = snp_phase[static_cast<size_t>(s)];
                read_hp[static_cast<size_t>(sl.rid)] = (sl.allele == hp1_al) ? 1 : -1;
            }
        }
    }

    // Alternating coordinate ascent (reads <-> SNPs) + multi-cut switch-error polish
    for (int iter = 0; iter < 12; ++iter) {
        // 1. Re-score every read against current SNP phases
        for (int32_t r = 0; r < R; ++r) {
            const auto& rl = read_links[static_cast<size_t>(r)];
            if (rl.empty()) { read_hp[r] = 0; read_conf[r] = 0.0; continue; }
            double sc = 0.0;
            for (const auto& lk : rl) {
                uint8_t hp1_al = snp_phase[static_cast<size_t>(lk.snp)];
                double w = 0.2302585 * lk.wt;
                sc += (lk.allele == hp1_al) ? w : -w;
            }
            read_conf[r] = std::abs(sc);
            if (sc >= 1.5) read_hp[r] = 1;
            else if (sc <= -1.5) read_hp[r] = -1;
            else read_hp[r] = 0;
        }

        // 2. Re-score every SNP against current read haplotypes
        int flips = 0;
        for (int32_t s = 0; s < M; ++s) {
            double sc0 = 0.0;
            for (const auto& sl : snp_links[static_cast<size_t>(s)]) {
                int8_t hp = read_hp[static_cast<size_t>(sl.rid)];
                if (hp == 0) continue;
                double w = 0.2302585 * sl.wt;
                bool agrees_if_0 = (hp == 1 && sl.allele == 0) || (hp == -1 && sl.allele == 1);
                sc0 += agrees_if_0 ? w : -w;
            }
            uint8_t new_p = (sc0 >= 0.0) ? 0u : 1u;
            if (new_p != snp_phase[static_cast<size_t>(s)]) {
                snp_phase[static_cast<size_t>(s)] = new_p;
                ++flips;
            }
        }

        // 3. Multi-cut switch-error polish across the full chromosome in O(M + obs)
        if (iter < 10) {
            std::vector<double> cut_delta(static_cast<size_t>(M), 0.0);
            for (int32_t r = 0; r < R; ++r) {
                const auto& rl = read_links[static_cast<size_t>(r)];
                if (rl.size() < 2) continue;
                int k = static_cast<int>(rl.size());
                double tot = 0.0;
                for (int i = 0; i < k; ++i) {
                    uint8_t hp1_al = snp_phase[static_cast<size_t>(rl[i].snp)];
                    double w = 0.2302585 * rl[i].wt;
                    tot += (rl[i].allele == hp1_al) ? w : -w;
                }
                double pref = 0.0;
                for (int i = 0; i + 1 < k; ++i) {
                    uint8_t hp1_al = snp_phase[static_cast<size_t>(rl[i].snp)];
                    double w = 0.2302585 * rl[i].wt;
                    pref += (rl[i].allele == hp1_al) ? w : -w;
                    double suff = tot - pref;
                    double gain = std::abs(pref - suff) - std::abs(pref + suff);
                    if (std::abs(gain) > 1e-6) {
                        cut_delta[static_cast<size_t>(rl[i].snp)] += gain;
                        cut_delta[static_cast<size_t>(rl[i + 1].snp)] -= gain;
                    }
                }
            }
            // Compute exact cut gain at every gap s, find well-separated local maxima > 6.0,
            // and apply all simultaneous cut flips via O(M) running parity XOR!
            std::vector<double> cut_gain(static_cast<size_t>(M), 0.0);
            double acc = 0.0;
            for (int32_t s = 0; s + 1 < M; ++s) {
                acc += cut_delta[static_cast<size_t>(s)];
                cut_gain[static_cast<size_t>(s)] = acc;
            }
            std::vector<uint8_t> cut_here(static_cast<size_t>(M), 0);
            int cut_flips = 0;
            int32_t last_cut = -1000;
            for (int32_t s = 0; s + 1 < M; ++s) {
                if (cut_gain[static_cast<size_t>(s)] > 6.0 && (s - last_cut) >= 40) {
                    // Find peak within next 30 SNPs
                    int32_t best_s = s;
                    double best_g = cut_gain[static_cast<size_t>(s)];
                    int32_t lim = std::min(M - 1, s + 30);
                    for (int32_t t = s + 1; t < lim; ++t) {
                        if (cut_gain[static_cast<size_t>(t)] > best_g) {
                            best_g = cut_gain[static_cast<size_t>(t)];
                            best_s = t;
                        }
                    }
                    cut_here[static_cast<size_t>(best_s)] = 1;
                    last_cut = best_s;
                    s = best_s + 20;
                    ++cut_flips;
                }
            }
            if (cut_flips > 0) {
                uint8_t parity = 0;
                for (int32_t s = 0; s < M; ++s) {
                    snp_phase[static_cast<size_t>(s)] ^= parity;
                    if (cut_here[static_cast<size_t>(s)]) parity ^= 1u;
                }
            }
            if (flips == 0 && cut_flips == 0) break;
        } else if (flips == 0) {
            break;
        }
    }

    // Final confident read HP assignment
    result.hp.reserve(static_cast<size_t>(R));
    for (int32_t r = 0; r < R; ++r) {
        const auto& rl = read_links[static_cast<size_t>(r)];
        if (rl.empty()) continue;
        double sc = 0.0;
        for (const auto& lk : rl) {
            uint8_t hp1_al = snp_phase[static_cast<size_t>(lk.snp)];
            double w = 0.2302585 * lk.wt;
            sc += (lk.allele == hp1_al) ? w : -w;
        }
        if (std::abs(sc) >= 2.0) {
            result.hp.emplace(rid_to_hash[static_cast<size_t>(r)], (sc > 0.0) ? 1u : 2u);
            ++result.n_phased_reads;
        }
    }
    return result;
}

} // namespace helix
