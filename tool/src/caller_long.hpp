#pragma once
#include "types.hpp"
#include "bam.hpp"
#include "fasta.hpp"
#include "pairhmm.hpp"
#include "assembler.hpp"
#include "phaser.hpp"
#include "genotyper.hpp"

#include <cmath>
#include <vector>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>

namespace helix {

struct LongPileCol {
    uint16_t dp = 0;
    uint16_t ins_cnt = 0;
    uint16_t del_cnt = 0;
    uint16_t big_indel_cnt = 0; // >= 2 bp indels (for split tandem-repeat detection)
    uint16_t ins_fwd = 0;
    uint16_t del_fwd = 0;
    uint8_t max_del_len = 0;
    uint16_t base_cnt[4] = {};
    uint16_t base_fwd[4] = {};
    uint16_t hp1_dp = 0;
    uint16_t hp2_dp = 0;
    uint16_t hp1_nonref = 0;
    uint16_t hp2_nonref = 0;
    uint16_t hp1_indel = 0;
    uint16_t hp2_indel = 0;
};

struct LongReadCursor {
    int ridx = 0;
    uint32_t k = 0;
    int32_t rpos = 0;
    uint32_t qpos = 0;

    bool advance_to(const ReadBatch& batch, int32_t target_rpos) {
        const auto& rd = batch.reads[static_cast<size_t>(ridx)];
        if (rd.ref_end <= target_rpos) return false;
        if (rpos > target_rpos) {
            k = 0;
            rpos = rd.pos;
            qpos = 0;
        }
        const uint32_t* cig = batch.cigar_ptr(rd);
        while (k < rd.cigar_len) {
            uint32_t op = cig[k] & 0xFu;
            int32_t ln = static_cast<int32_t>(cig[k] >> 4);
            if (op == 0 || op == 7 || op == 8) {
                if (rpos + ln > target_rpos) return true;
                rpos += ln;
                qpos += static_cast<uint32_t>(ln);
            } else if (op == 1 || op == 4) {
                qpos += static_cast<uint32_t>(ln);
            } else if (op == 2 || op == 3) {
                if (rpos + ln > target_rpos) return true;
                rpos += ln;
            }
            ++k;
        }
        return false;
    }

    bool slice_window(const ReadBatch& batch, int32_t win_start, int32_t win_end, WindowRead& out) {
        const auto& rd = batch.reads[static_cast<size_t>(ridx)];
        if (rd.pos > win_start || rd.ref_end < win_end) return false;
        if (!advance_to(batch, win_start)) return false;

        const uint32_t* cig = batch.cigar_ptr(rd);
        const char* seq = batch.seq_ptr(rd);
        const uint8_t* qual = batch.qual_ptr(rd);

        uint32_t ck = k;
        int32_t cr = rpos;
        uint32_t cq = qpos;
        int32_t q_beg = -1, q_end = -1;

        while (ck < rd.cigar_len && cr <= win_end) {
            uint32_t op = cig[ck] & 0xFu;
            int32_t ln = static_cast<int32_t>(cig[ck] >> 4);
            if (op == 0 || op == 7 || op == 8) {
                if (q_beg < 0 && cr + ln > win_start) {
                    q_beg = static_cast<int32_t>(cq) + std::max(0, win_start - cr);
                }
                if (cr < win_end && cr + ln >= win_end) {
                    q_end = static_cast<int32_t>(cq) + (win_end - cr);
                    break;
                }
                cr += ln;
                cq += static_cast<uint32_t>(ln);
            } else if (op == 1) {
                if (q_beg < 0 && cr == win_start) q_beg = static_cast<int32_t>(cq);
                cq += static_cast<uint32_t>(ln);
                if (cr == win_end) q_end = static_cast<int32_t>(cq);
            } else if (op == 2 || op == 3) {
                if (q_beg < 0 && cr + ln > win_start) {
                    q_beg = static_cast<int32_t>(cq);
                }
                if (cr < win_end && cr + ln >= win_end) {
                    q_end = static_cast<int32_t>(cq);
                    break;
                }
                cr += ln;
            } else if (op == 4) {
                if (cr > win_start && cr < win_end) return false;
                cq += static_cast<uint32_t>(ln);
            }
            ++ck;
        }

        if (q_beg < 0 || q_end < q_beg) return false;
        int32_t slen = q_end - q_beg;
        int32_t wlen = win_end - win_start;
        if (slen < 10 || slen > wlen + 120 || slen < std::max(10, wlen - 120)) return false;

        out.seq.assign(seq + q_beg, static_cast<size_t>(slen));
        out.qual.assign(qual + q_beg, qual + q_end);
        out.approx_offset = 0;
        out.ref_beg = win_start;
        out.ref_end = win_end;
        out.mapq = rd.mapq;
        out.hp = rd.hp;
        out.is_rev = rd.is_rev();
        out.spans_full = true;
        out.has_soft_clip = false;
        out.weight = 1.0f;
        return true;
    }

    uint8_t base_at(const ReadBatch& batch, int32_t pos0, uint8_t& out_bq) {
        const auto& rd = batch.reads[static_cast<size_t>(ridx)];
        if (rd.pos > pos0 || rd.ref_end <= pos0) return 4;
        if (!advance_to(batch, pos0)) return 4;
        const uint32_t* cig = batch.cigar_ptr(rd);
        uint32_t op = cig[k] & 0xFu;
        if (op == 0 || op == 7 || op == 8) {
            uint32_t qi = qpos + static_cast<uint32_t>(pos0 - rpos);
            out_bq = batch.qual_ptr(rd)[qi];
            return base_to_idx(batch.seq_ptr(rd)[qi]);
        }
        return 4;
    }
};

// Fast haplotype-phased Bayesian SNP caller for clean isolated long-read SNPs
inline void call_isolated_long_snp(
    int32_t pos0, Platform plat, const Reference& ref,
    const ReadBatch& batch, std::vector<LongReadCursor>& cursors,
    const std::vector<int>& active_cidx,
    std::vector<VcfRecord>& out_records
) {
    uint8_t ref_b = base_to_idx(ref.seq[pos0]);
    if (ref_b >= 4) return;

    struct Obs {
        uint8_t base;
        uint8_t bq;
        uint8_t mapq;
        uint8_t hp;
        bool is_rev;
    };
    std::vector<Obs> obs;
    obs.reserve(active_cidx.size());

    const uint8_t min_bq = (plat == Platform::ONT) ? 8 : 10;
    const int max_q = (plat == Platform::ONT) ? 28 : 35;

    for (int ci : active_cidx) {
        auto& cur = cursors[static_cast<size_t>(ci)];
        uint8_t bq = 0;
        uint8_t b = cur.base_at(batch, pos0, bq);
        if (b < 4 && bq >= min_bq) {
            const auto& rd = batch.reads[static_cast<size_t>(cur.ridx)];
            obs.push_back({b, bq, rd.mapq, rd.hp, rd.is_rev()});
        }
    }
    if (obs.size() < 3) return;

    int cnt[4] = {}, fwd[4] = {}, rev[4] = {};
    double mq_sum[4] = {};
    for (const auto& o : obs) {
        ++cnt[o.base];
        if (o.is_rev) ++rev[o.base]; else ++fwd[o.base];
        mq_sum[o.base] += o.mapq;
    }

    std::vector<uint8_t> alleles;
    alleles.push_back(ref_b);
    for (uint8_t b = 0; b < 4; ++b) {
        if (b == ref_b) continue;
        if (cnt[b] >= 2 && (cnt[b] * 10 >= static_cast<int>(obs.size()) || obs.size() <= 10)) {
            alleles.push_back(b);
        }
    }
    if (alleles.size() < 2) return;

    const auto& pt = phred_tables();
    const int A = static_cast<int>(alleles.size());
    const double eta = (plat == Platform::ONT) ? 0.025 : 0.015;
    const double one_m_eta = 1.0 - eta;
    const double c_floor = (plat == Platform::ONT) ? 0.006 : 0.001;

    double gl[4][4] = {};
    for (const auto& o : obs) {
        int q = std::clamp<int>(o.bq, 6, max_q);
        double pm = pt.match_prob[q];
        double px = pt.mismatch_prob[q];
        double m = std::pow(10.0, -0.1 * std::min<int>(o.mapq, 60));
        double m_cap = (o.mapq >= 3) ? 0.06 : 0.12;
        double m_eff = std::clamp(std::max(std::min(m, m_cap), c_floor), c_floor, m_cap);

        double pa[4];
        double best_p = 0.0;
        for (int a = 0; a < A; ++a) {
            pa[a] = (o.base == alleles[static_cast<size_t>(a)]) ? pm : px;
            if (pa[a] > best_p) best_p = pa[a];
        }
        double pe[4];
        for (int a = 0; a < A; ++a) {
            pe[a] = (1.0 - m_eff) * pa[a] + m_eff * best_p;
        }
        const double alpha_hom = (plat == Platform::ONT) ? 0.012 : 0.005;
        for (int a1 = 0; a1 < A; ++a1) {
            for (int a2 = 0; a2 < A; ++a2) {
                double p;
                if (a1 == a2 && a1 > 0) p = (1.0 - alpha_hom) * pe[a1] + alpha_hom * pe[0];
                else if (o.hp == 1)     p = one_m_eta * pe[a1] + eta * pe[a2];
                else if (o.hp == 2)     p = one_m_eta * pe[a2] + eta * pe[a1];
                else                    p = 0.5 * pe[a1] + 0.5 * pe[a2];
                gl[a1][a2] += std::log(std::max(1e-300, p));
            }
        }
    }

    double best_post = -1e18, second_post = -1e18;
    int best_u = 0, best_v = 0;
    double post_00 = gl[0][0];
    double log_theta = std::log(1.0e-3);
    double log_hom = std::log(5.0e-4);

    for (int u = 0; u < A; ++u) {
        for (int v = u; v < A; ++v) {
            double ll = (u == v) ? gl[u][v] : (log_add_exp(gl[u][v], gl[v][u]) - std::log(2.0));
            double pr = 0.0;
            if (u == 0 && v == 0) pr = 0.0;
            else if (u == 0) pr = log_theta;
            else if (u == v) pr = log_hom;
            else pr = 2.0 * log_theta + std::log(2.0);
            double post = ll + pr;
            if (post > best_post) {
                second_post = best_post;
                best_post = post;
                best_u = u;
                best_v = v;
            } else if (post > second_post) {
                second_post = post;
            }
        }
    }

    if (best_u == 0 && best_v == 0) return;
    double qual = 10.0 * (best_post - post_00) / std::log(10.0);
    double gq = 10.0 * (best_post - second_post) / std::log(10.0);
    double min_qual = (plat == Platform::ONT) ? 9.0 : 6.0;
    if (qual < min_qual) return;

    int alt_idx = (best_u > 0) ? best_u : best_v;
    uint8_t ab = alleles[static_cast<size_t>(alt_idx)];
    double fs = fisher_strand_phred(fwd[ref_b], rev[ref_b], fwd[ab], rev[ab]);
    double sor = compute_sor(fwd[ref_b], rev[ref_b], fwd[ab], rev[ab]);
    double mean_mq_ref = (cnt[ref_b] > 0) ? (mq_sum[ref_b] / cnt[ref_b]) : 60.0;
    double mean_mq_alt = (cnt[ab] > 0) ? (mq_sum[ab] / cnt[ab]) : 0.0;

    if (plat == Platform::ONT) {
        if (cnt[ab] >= 4 && (fwd[ab] == 0 || rev[ab] == 0) && (fwd[ref_b] >= 3 && rev[ref_b] >= 3)) return;
        if (fs > 22.0 && sor > 2.8 && qual < 140.0) return;
        if (fs > 45.0 && sor > 4.0) return;
    } else {
        if (cnt[ab] >= 5 && (fwd[ab] == 0 || rev[ab] == 0) && fs > 40.0 && sor > 4.0) return;
    }
    if (cnt[ref_b] >= 4 && mean_mq_ref >= 50.0 && mean_mq_alt <= 12.0) return;

    VcfRecord rec;
    rec.pos = pos0 + 1;
    rec.ref = std::string(1, idx_to_base(ref_b));
    rec.qual = std::min(999.0, qual);
    rec.filter = "PASS";
    rec.gq = std::clamp<int>(static_cast<int>(std::round(gq)), 0, 99);
    rec.dp = static_cast<int>(obs.size());
    rec.ad.push_back(cnt[ref_b]);
    if (best_u == 0) {
        rec.alts.push_back(std::string(1, idx_to_base(alleles[static_cast<size_t>(best_v)])));
        rec.gt1 = 0; rec.gt2 = 1;
        rec.ad.push_back(cnt[alleles[static_cast<size_t>(best_v)]]);
    } else if (best_u == best_v) {
        rec.alts.push_back(std::string(1, idx_to_base(alleles[static_cast<size_t>(best_u)])));
        rec.gt1 = 1; rec.gt2 = 1;
        rec.ad.push_back(cnt[alleles[static_cast<size_t>(best_u)]]);
    } else {
        rec.alts.push_back(std::string(1, idx_to_base(alleles[static_cast<size_t>(best_u)])));
        rec.alts.push_back(std::string(1, idx_to_base(alleles[static_cast<size_t>(best_v)])));
        rec.gt1 = 1; rec.gt2 = 2;
        rec.ad.push_back(cnt[alleles[static_cast<size_t>(best_u)]]);
        rec.ad.push_back(cnt[alleles[static_cast<size_t>(best_v)]]);
    }
    out_records.push_back(std::move(rec));
}

// Process a long-read (PacBio HiFi or ONT) chunk [chunk_beg, chunk_end)
inline void call_long_chunk(
    const BamFile& bam, const Reference& ref,
    const ReadHaplotags& haplotags,
    int32_t chunk_beg, int32_t chunk_end,
    std::vector<VcfRecord>& out_records
) {
    const Platform plat = bam.platform;
    const int32_t chr_len = static_cast<int32_t>(ref.seq.size());
    const int32_t PAD = 250;
    const int32_t fetch_beg = std::max(0, chunk_beg - PAD);
    const int32_t fetch_end = std::min(chr_len, chunk_end + PAD);
    const int32_t flen = fetch_end - fetch_beg;

    ReadBatch batch;
    bam.fetch_region(fetch_beg, fetch_end, batch, /*min_mapq=*/1, /*parse_as_xs=*/false);
    if (batch.reads.empty()) return;

    const int n_reads = static_cast<int>(batch.reads.size());
    for (auto& rd : batch.reads) {
        rd.hp = haplotags.get(rd.qname_hash);
    }

    // 1. Fast pileup pass with haplotype-partitioned stats & deletion spans
    std::vector<LongPileCol> pile(static_cast<size_t>(flen));
    const uint8_t min_bq_pile = (plat == Platform::ONT) ? 8 : 10;

    for (int i = 0; i < n_reads; ++i) {
        const auto& rd = batch.reads[static_cast<size_t>(i)];
        const uint32_t* cig = batch.cigar_ptr(rd);
        const char* seq = batch.seq_ptr(rd);
        const uint8_t* qual = batch.qual_ptr(rd);
        int32_t rpos = rd.pos;
        uint32_t qpos = 0;
        bool rev = rd.is_rev();
        uint8_t hp = rd.hp;

        for (uint32_t k = 0; k < rd.cigar_len; ++k) {
            uint32_t op = cig[k] & 0xFu;
            int32_t ln = static_cast<int32_t>(cig[k] >> 4);
            if (op == 0 || op == 7 || op == 8) {
                int32_t s = std::max(rpos, fetch_beg);
                int32_t e = std::min(rpos + ln, fetch_end);
                for (int32_t p = s; p < e; ++p) {
                    uint32_t qi = qpos + static_cast<uint32_t>(p - rpos);
                    auto& col = pile[static_cast<size_t>(p - fetch_beg)];
                    ++col.dp;
                    if (hp == 1) ++col.hp1_dp;
                    else if (hp == 2) ++col.hp2_dp;
                    if (qual[qi] < min_bq_pile) continue;
                    uint8_t bi = base_to_idx(seq[qi]);
                    if (bi < 4) {
                        ++col.base_cnt[bi];
                        if (!rev) ++col.base_fwd[bi];
                        if (seq[qi] != ref.seq[p]) {
                            if (hp == 1) ++col.hp1_nonref;
                            else if (hp == 2) ++col.hp2_nonref;
                        }
                    }
                }
                rpos += ln;
                qpos += static_cast<uint32_t>(ln);
            } else if (op == 1) {
                if (rpos >= fetch_beg && rpos < fetch_end) {
                    auto& col = pile[static_cast<size_t>(rpos - fetch_beg)];
                    ++col.ins_cnt;
                    if (ln >= 2) ++col.big_indel_cnt;
                    if (!rev) ++col.ins_fwd;
                    if (hp == 1) ++col.hp1_indel;
                    else if (hp == 2) ++col.hp2_indel;
                }
                qpos += static_cast<uint32_t>(ln);
            } else if (op == 2) {
                if (rpos >= fetch_beg && rpos < fetch_end) {
                    auto& col = pile[static_cast<size_t>(rpos - fetch_beg)];
                    ++col.del_cnt;
                    if (ln >= 2) ++col.big_indel_cnt;
                    if (!rev) ++col.del_fwd;
                    if (hp == 1) ++col.hp1_indel;
                    else if (hp == 2) ++col.hp2_indel;
                    col.max_del_len = std::max<uint8_t>(col.max_del_len, static_cast<uint8_t>(std::min(100, ln)));
                }
                int32_t s = std::max(rpos, fetch_beg);
                int32_t e = std::min(rpos + ln, fetch_end);
                for (int32_t p = s; p < e; ++p) {
                    ++pile[static_cast<size_t>(p - fetch_beg)].dp;
                }
                rpos += ln;
            } else if (op == 3) {
                rpos += ln;
            } else if (op == 4) {
                qpos += static_cast<uint32_t>(ln);
            }
            if (rpos >= fetch_end) break;
        }
    }

    // 2. Detect active sites & build expanded, cleanly merged active regions
    struct ActiveRegion {
        int32_t core_start;
        int32_t core_end;
        int32_t win_start;
        int32_t win_end;
        bool complex;
    };
    std::vector<ActiveRegion> raw_regions;
    for (int32_t off = 0; off < flen; ++off) {
        int32_t pos0 = fetch_beg + off;
        if (pos0 < chunk_beg - 60 || pos0 >= chunk_end + 60) continue;
        uint8_t rb = base_to_idx(ref.seq[pos0]);
        if (rb >= 4) continue;
        const auto& col = pile[static_cast<size_t>(off)];
        if (col.dp < 3) continue;

        int best_alt = 0;
        for (int b = 0; b < 4; ++b) {
            if (b != rb && col.base_cnt[b] > best_alt) best_alt = col.base_cnt[b];
        }
        double snp_af = static_cast<double>(best_alt) / col.dp;
        int ind_tot = col.ins_cnt + col.del_cnt;
        double ind_af = static_cast<double>(ind_tot) / col.dp;

        double hp_ind_af = 0.0;
        if (col.hp1_dp >= 3) hp_ind_af = std::max(hp_ind_af, static_cast<double>(col.hp1_indel) / col.hp1_dp);
        if (col.hp2_dp >= 3) hp_ind_af = std::max(hp_ind_af, static_cast<double>(col.hp2_indel) / col.hp2_dp);

        // Sliding 15-bp window sum of >= 2 bp indels (catches minimap2/pbmm2 split tandem-repeat indels!)
        int big_sum15 = 0;
        if (col.big_indel_cnt >= 1) {
            int32_t wl = std::max(0, off - 7);
            int32_t wr = std::min(flen - 1, off + 7);
            for (int32_t x = wl; x <= wr; ++x) big_sum15 += pile[static_cast<size_t>(x)].big_indel_cnt;
        }
        double big15_af = static_cast<double>(big_sum15) / col.dp;

        bool snp_trig = false;
        bool indel_trig = false;
        if (plat == Platform::PACBIO) {
            snp_trig = (best_alt >= 2 && snp_af >= 0.12);
            indel_trig = ((col.ins_cnt >= 2 || col.del_cnt >= 2) && (ind_af >= 0.12 || hp_ind_af >= 0.30)) ||
                         (col.big_indel_cnt >= 1 && big_sum15 >= 3 && big15_af >= 0.14);
        } else {
            snp_trig = (best_alt >= 3 && snp_af >= 0.14);
            indel_trig = ((col.ins_cnt >= 3 || col.del_cnt >= 3) && (ind_af >= 0.20 || hp_ind_af >= 0.36)) ||
                         (col.big_indel_cnt >= 1 && big_sum15 >= 4 && big15_af >= 0.18);
        }
        if (snp_trig || indel_trig) {
            int32_t c_end = pos0 + 1;
            if (col.del_cnt >= 2 && col.max_del_len > 0) {
                c_end = std::max(c_end, std::min(chr_len, pos0 + static_cast<int32_t>(col.max_del_len) + 2));
            }
            bool is_cplx = indel_trig || (c_end - pos0 > 1);
            if (!raw_regions.empty() && pos0 <= raw_regions.back().core_end + 30 &&
                (c_end - raw_regions.back().core_start) <= 200) {
                raw_regions.back().core_end = std::max(raw_regions.back().core_end, c_end);
                raw_regions.back().complex = true;
            } else {
                raw_regions.push_back({pos0, c_end, pos0, c_end, is_cplx});
            }
        }
    }
    if (raw_regions.empty()) return;

    for (auto& reg : raw_regions) {
        if (!reg.complex && reg.core_end - reg.core_start == 1) {
            int32_t p = reg.core_start;
            int hp_l = ref.homopolymer_len(p);
            if (hp_l >= (plat == Platform::ONT ? 4 : 6)) {
                reg.complex = true;
            } else {
                int32_t l = std::max(fetch_beg, p - 8);
                int32_t r = std::min(fetch_end - 1, p + 8);
                for (int32_t x = l; x <= r; ++x) {
                    const auto& c = pile[static_cast<size_t>(x - fetch_beg)];
                    if (c.dp > 0 && (c.ins_cnt + c.del_cnt) * 8 >= c.dp) {
                        reg.complex = true;
                        break;
                    }
                }
            }
        }
        if (reg.complex) {
            RepeatInfo rl = ref.repeat_at(reg.core_start);
            if (rl.run_len >= 3) reg.core_start = std::min(reg.core_start, std::max(0, rl.start - 1));
            RepeatInfo rr = ref.repeat_at(reg.core_end - 1);
            if (rr.run_len >= 3) reg.core_end = std::max(reg.core_end, std::min(chr_len, rr.end + 1));
            for (int32_t x = std::max(0, reg.core_start - 5); x < std::min(chr_len, reg.core_end + 5); ++x) {
                RepeatInfo rx = ref.repeat_at(x);
                if (rx.run_len >= 5 && rx.start <= reg.core_end + 2 && rx.end >= reg.core_start - 2) {
                    reg.core_start = std::min(reg.core_start, std::max(0, rx.start - 1));
                    reg.core_end = std::max(reg.core_end, std::min(chr_len, rx.end + 1));
                }
            }
            if (reg.core_end - reg.core_start > 260) reg.core_end = reg.core_start + 260;
            reg.win_start = std::max(0, reg.core_start - 22);
            reg.win_end = std::min(chr_len, reg.core_end + 22);
        } else {
            reg.win_start = reg.core_start;
            reg.win_end = reg.core_end;
        }
    }

    std::vector<ActiveRegion> regions;
    for (auto& reg : raw_regions) {
        if (!regions.empty() && reg.complex && regions.back().complex &&
            reg.core_start <= regions.back().core_end + 10 &&
            (reg.core_end - regions.back().core_start) <= 280) {
            regions.back().core_end = std::max(regions.back().core_end, reg.core_end);
            regions.back().win_start = std::min(regions.back().win_start, reg.win_start);
            regions.back().win_end = std::max(regions.back().win_end, reg.win_end);
        } else {
            regions.push_back(reg);
        }
    }

    std::sort(regions.begin(), regions.end(), [](const ActiveRegion& a, const ActiveRegion& b) {
        return a.win_start < b.win_start;
    });

    std::vector<LongReadCursor> cursors;
    cursors.reserve(static_cast<size_t>(n_reads));
    for (int i = 0; i < n_reads; ++i) {
        cursors.push_back({i, 0, batch.reads[static_cast<size_t>(i)].pos, 0});
    }

    PairHMMWorkspace hmm_ws;
    int r_head = 0;

    for (const auto& reg : regions) {
        if (reg.core_end <= chunk_beg - 30 || reg.core_start >= chunk_end + 30) continue;

        int32_t win_start = reg.win_start;
        int32_t win_end = reg.win_end;

        while (r_head < n_reads && batch.reads[static_cast<size_t>(r_head)].ref_end <= win_start - 500) {
            ++r_head;
        }
        std::vector<int> cov_cidx;
        for (int i = r_head; i < n_reads; ++i) {
            const auto& rd = batch.reads[static_cast<size_t>(i)];
            if (rd.pos >= win_end) break;
            if (rd.pos <= win_start && rd.ref_end >= win_end) {
                cov_cidx.push_back(i);
            }
        }
        if (cov_cidx.size() < 3) continue;
        if (cov_cidx.size() > 120) {
            std::vector<int> sub;
            sub.reserve(120);
            double step = static_cast<double>(cov_cidx.size()) / 120.0;
            for (int k = 0; k < 120; ++k) sub.push_back(cov_cidx[static_cast<size_t>(k * step)]);
            cov_cidx.swap(sub);
        }

        if (!reg.complex) {
            if (reg.core_start >= chunk_beg && reg.core_start < chunk_end) {
                call_isolated_long_snp(reg.core_start, plat, ref, batch, cursors, cov_cidx, out_records);
            }
            continue;
        }

        // Haplotype-Partitioned POA Consensus + Repeat-Aware Phased Pair-HMM + Per-Site Marginalization
        std::string ref_slice = ref.seq.substr(static_cast<size_t>(win_start), static_cast<size_t>(win_end - win_start));
        int Rlen = static_cast<int>(ref_slice.size());
        if (Rlen < 15) continue;

        std::vector<WindowRead> wreads;
        wreads.reserve(cov_cidx.size());
        for (int ci : cov_cidx) {
            WindowRead wr;
            if (cursors[static_cast<size_t>(ci)].slice_window(batch, win_start, win_end, wr)) {
                wreads.push_back(std::move(wr));
            }
        }
        if (wreads.size() < 3) continue;

        if (wreads.size() > 80) {
            std::vector<WindowRead> sub;
            sub.reserve(80);
            double step = static_cast<double>(wreads.size()) / 80.0;
            for (int k = 0; k < 80; ++k) sub.push_back(std::move(wreads[static_cast<size_t>(k * step)]));
            wreads.swap(sub);
        }

        std::vector<std::string> hp1_seqs, hp2_seqs, all_seqs;
        for (const auto& wr : wreads) {
            all_seqs.push_back(wr.seq);
            if (wr.hp == 1) hp1_seqs.push_back(wr.seq);
            else if (wr.hp == 2) hp2_seqs.push_back(wr.seq);
        }

        std::vector<std::string> haps;
        std::unordered_set<std::string> hap_set;
        auto add_hap = [&](const std::string& s) {
            if (s.size() < 12 || s.size() > ref_slice.size() + 120) return;
            if (s.find('N') != std::string::npos) return;
            if (hap_set.insert(s).second) haps.push_back(s);
        };
        add_hap(ref_slice);

        // 1. Haplotype-partitioned POA consensuses
        if (hp1_seqs.size() >= 2) add_hap(SimplePOA::build_consensus(hp1_seqs, ref_slice));
        if (hp2_seqs.size() >= 2) add_hap(SimplePOA::build_consensus(hp2_seqs, ref_slice));
        add_hap(SimplePOA::build_consensus(all_seqs, ref_slice));

        // 2. Exact top substrings (fast & exact for HiFi and clean ONT windows)
        {
            std::unordered_map<std::string, int> sc;
            for (const auto& s : all_seqs) ++sc[s];
            std::vector<std::pair<int, std::string>> top;
            int min_c = (plat == Platform::PACBIO) ? 2 : 3;
            for (const auto& kv : sc) {
                if (kv.second >= min_c && kv.first != ref_slice) top.push_back({kv.second, kv.first});
            }
            std::sort(top.begin(), top.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
            for (size_t i = 0; i < top.size() && haps.size() < 10; ++i) add_hap(top[i].second);
        }

        // 3. Unphased length-mode POA fallback
        if (hp1_seqs.size() < 3 || hp2_seqs.size() < 3) {
            std::unordered_map<int, std::vector<std::string>> by_len;
            for (const auto& s : all_seqs) by_len[static_cast<int>(s.size())].push_back(s);
            std::vector<std::pair<size_t, int>> len_modes;
            for (const auto& kv : by_len) if (kv.second.size() >= 3) len_modes.push_back({kv.second.size(), kv.first});
            std::sort(len_modes.begin(), len_modes.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
            for (size_t i = 0; i < len_modes.size() && i < 3 && haps.size() < 12; ++i) {
                add_hap(SimplePOA::build_consensus(by_len[len_modes[i].second], ref_slice));
            }
        }

        // 4. Pileup high-AF single-base SNP rescue inside core
        for (int32_t p = reg.core_start; p < reg.core_end && haps.size() < 14; ++p) {
            const auto& col = pile[static_cast<size_t>(p - fetch_beg)];
            uint8_t rb = base_to_idx(ref.seq[p]);
            if (rb >= 4 || col.dp < 4) continue;
            for (int b = 0; b < 4; ++b) {
                if (b == rb) continue;
                if (col.base_cnt[b] >= 3 && col.base_cnt[b] * 5 >= col.dp) {
                    std::string s = ref_slice;
                    s[static_cast<size_t>(p - win_start)] = idx_to_base(static_cast<uint8_t>(b));
                    add_hap(s);
                }
            }
        }

        if (haps.size() < 2) continue;

        const int K = static_cast<int>(haps.size());
        std::vector<HapProfile> profiles(static_cast<size_t>(K));
        int max_diff = 0;
        for (int h = 0; h < K; ++h) {
            profiles[static_cast<size_t>(h)].build(haps[static_cast<size_t>(h)], plat);
            max_diff = std::max(max_diff, std::abs(static_cast<int>(haps[static_cast<size_t>(h)].size()) - Rlen));
        }

        const int nr = static_cast<int>(wreads.size());
        std::vector<double> raw_ll(static_cast<size_t>(nr * K), 0.0);
        int band_half = std::max(24, max_diff + 16);

        for (int r = 0; r < nr; ++r) {
            const auto& wr = wreads[static_cast<size_t>(r)];
            int ej = (Rlen > 65) ? 0 : -1;
            for (int h = 0; h < K; ++h) {
                raw_ll[static_cast<size_t>(r * K + h)] = hmm_ws.compute_log_likelihood(
                    wr.seq.data(), wr.qual.data(), static_cast<int>(wr.seq.size()),
                    profiles[static_cast<size_t>(h)], plat, ej, band_half
                );
            }
        }

        std::vector<std::vector<RawEdit>> hap_edits(static_cast<size_t>(K));
        for (int h = 1; h < K; ++h) {
            hap_edits[static_cast<size_t>(h)] = align_hap_to_ref(ref_slice, win_start, haps[static_cast<size_t>(h)], ref.seq);
        }

        marginalize_and_genotype_window(
            plat, ref, chunk_beg, chunk_end,
            haps, hap_edits, wreads, raw_ll,
            nullptr, nullptr, out_records
        );
    }
}

} // namespace helix
