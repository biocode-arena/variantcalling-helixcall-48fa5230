#pragma once
#include "types.hpp"
#include "bam.hpp"
#include "fasta.hpp"
#include "pairhmm.hpp"
#include "assembler.hpp"
#include "genotyper.hpp"

#include <cmath>
#include <vector>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <numeric>

namespace helix {

struct ShortPileCol {
    uint16_t dp = 0;
    uint16_t ins_cnt = 0;
    uint16_t del_cnt = 0;
    uint16_t sclip_fwd = 0;
    uint16_t sclip_rev = 0;
    uint8_t max_del_len = 0;
    uint8_t max_ins_len = 0;
    uint16_t base_cnt[4] = {};
    uint16_t base_fwd[4] = {};
    uint32_t bq_sum[4] = {};
};

inline bool is_low_complexity_clip(const char* s, int len) {
    if (len < 6) return false;
    int cnt[4] = {};
    for (int i = 0; i < len; ++i) {
        uint8_t b = base_to_idx(s[i]);
        if (b < 4) ++cnt[b];
    }
    int mx = std::max(std::max(cnt[0], cnt[1]), std::max(cnt[2], cnt[3]));
    return mx * 10 >= len * 8; // >= 80% single nucleotide (poly-G / poly-A / poly-T stall)
}

// Extract the substring of a short read covering [win_start, win_end),
// retaining ONLY clean, moderate-length indel soft clips (<= 45 bp, <= 35% read len, high BQ, non-poly-G)
// whose breakpoint sits inside the active core.
inline bool extract_short_window_read(
    const ReadBatch& batch, int ridx,
    int32_t win_start, int32_t win_end,
    int32_t core_start, int32_t core_end,
    WindowRead& out
) {
    const auto& rd = batch.reads[static_cast<size_t>(ridx)];
    const uint32_t* cig = batch.cigar_ptr(rd);
    const char* seq = batch.seq_ptr(rd);
    const uint8_t* qual = batch.qual_ptr(rd);

    // Total aligned query length across whole read (reject heavily clipped chimeric/stall reads for clip rescue)
    int32_t total_aligned_q = 0;
    for (uint32_t k = 0; k < rd.cigar_len; ++k) {
        uint32_t op = cig[k] & 0xFu;
        if (op == 0 || op == 7 || op == 8) total_aligned_q += static_cast<int32_t>(cig[k] >> 4);
    }
    bool allow_clip_rescue = (total_aligned_q >= 65 && total_aligned_q * 10 >= static_cast<int32_t>(rd.seq_len) * 6);

    int32_t rpos = rd.pos;
    uint32_t qpos = 0;
    int32_t q_start = -1, q_end = -1;
    int32_t first_aligned_rpos = -1;
    int32_t last_aligned_rpos = -1;
    int32_t aligned_bp_in_win = 0;
    bool has_sc_in_core = false;

    for (uint32_t k = 0; k < rd.cigar_len; ++k) {
        uint32_t op = cig[k] & 0xFu;
        int32_t ln = static_cast<int32_t>(cig[k] >> 4);
        if (op == 4) { // Soft clip
            if (allow_clip_rescue && ln <= 55) {
                if (k == 0 && rpos >= core_start - 10 && rpos <= core_end + 10) {
                    int32_t s0 = static_cast<int32_t>(qpos);
                    int32_t e0 = static_cast<int32_t>(qpos) + ln;
                    while (s0 < e0 && qual[s0] < 20) ++s0;
                    int32_t clen = e0 - s0;
                    if (clen >= 2 && !is_low_complexity_clip(seq + s0, clen)) {
                        int bq_sum = 0;
                        for (int32_t t = s0; t < e0; ++t) bq_sum += qual[t];
                        if (bq_sum >= clen * 24) {
                            q_start = s0;
                            first_aligned_rpos = std::max(win_start, rpos - clen);
                            has_sc_in_core = true;
                        }
                    }
                } else if (k + 1 == rd.cigar_len && rpos >= core_start - 10 && rpos <= core_end + 10) {
                    int32_t s0 = static_cast<int32_t>(qpos);
                    int32_t e0 = static_cast<int32_t>(qpos) + ln;
                    while (e0 > s0 && qual[e0 - 1] < 20) --e0;
                    int32_t clen = e0 - s0;
                    if (clen >= 2 && !is_low_complexity_clip(seq + s0, clen)) {
                        int bq_sum = 0;
                        for (int32_t t = s0; t < e0; ++t) bq_sum += qual[t];
                        if (bq_sum >= clen * 24) {
                            if (q_start < 0) { q_start = s0; first_aligned_rpos = rpos; }
                            q_end = e0;
                            last_aligned_rpos = std::min(win_end, rpos + clen);
                            has_sc_in_core = true;
                        }
                    }
                }
            }
            qpos += static_cast<uint32_t>(ln);
        } else if (op == 0 || op == 7 || op == 8) {
            int32_t ov_s = std::max(rpos, win_start);
            int32_t ov_e = std::min(rpos + ln, win_end);
            if (ov_s < ov_e) {
                int32_t qs = static_cast<int32_t>(qpos) + (ov_s - rpos);
                int32_t qe = static_cast<int32_t>(qpos) + (ov_e - rpos);
                if (q_start < 0) {
                    q_start = qs;
                    first_aligned_rpos = ov_s;
                }
                q_end = qe;
                last_aligned_rpos = std::max(last_aligned_rpos, ov_e);
                aligned_bp_in_win += (ov_e - ov_s);
            }
            rpos += ln;
            qpos += static_cast<uint32_t>(ln);
        } else if (op == 1) {
            if (rpos >= win_start && rpos <= win_end) {
                if (q_start < 0) {
                    q_start = static_cast<int32_t>(qpos);
                    first_aligned_rpos = rpos;
                }
                q_end = static_cast<int32_t>(qpos) + ln;
                last_aligned_rpos = std::max(last_aligned_rpos, rpos);
            }
            qpos += static_cast<uint32_t>(ln);
        } else if (op == 2 || op == 3) {
            int32_t ov_e = std::min(rpos + ln, win_end);
            if (rpos < win_end && ov_e > win_start && q_start >= 0) {
                last_aligned_rpos = std::max(last_aligned_rpos, ov_e);
            }
            rpos += ln;
        }
    }

    if (q_start < 0 || q_end <= q_start) return false;
    int32_t slen = q_end - q_start;
    if (slen < 12 || (aligned_bp_in_win < 12 && !has_sc_in_core)) return false;

    out.seq.assign(seq + q_start, static_cast<size_t>(slen));
    out.qual.assign(qual + q_start, qual + q_end);
    // Down-weight aligned bases immediately adjacent (within 18 bp) to a large (>= 30 bp) soft clip
    // (NovaSeq poly-G / G-quadruplex stall and chimeric read breakpoints have severe localized base errors)
    if (rd.left_clip >= 30) {
        int32_t bad_end_r = rd.pos + 18;
        for (int32_t k = 0; k < slen; ++k) {
            if (first_aligned_rpos + k < bad_end_r) out.qual[static_cast<size_t>(k)] = std::min<uint8_t>(out.qual[static_cast<size_t>(k)], 11);
        }
    }
    if (rd.right_clip >= 30) {
        int32_t bad_beg_r = rd.ref_end - 18;
        for (int32_t k = 0; k < slen; ++k) {
            if (first_aligned_rpos + k >= bad_beg_r) out.qual[static_cast<size_t>(k)] = std::min<uint8_t>(out.qual[static_cast<size_t>(k)], 11);
        }
    }
    out.approx_offset = std::max(0, first_aligned_rpos - win_start);
    out.ref_beg = first_aligned_rpos;
    out.ref_end = std::max(last_aligned_rpos, first_aligned_rpos + 1);
    out.mapq = rd.mapq;
    out.hp = rd.hp;
    out.is_rev = rd.is_rev();
    out.has_soft_clip = has_sc_in_core;
    out.spans_full = (!has_sc_in_core && rd.pos <= win_start && rd.ref_end >= win_end);
    out.weight = 1.0f;
    out.as_minus_xs = (rd.as_score >= 0 && rd.xs_score >= 0) ? static_cast<int16_t>(rd.as_score - rd.xs_score) : 100;
    int32_t mid_q = (q_start + q_end) / 2;
    out.read_cycle_mean = rd.is_rev() ? (static_cast<int32_t>(rd.seq_len) - 1 - mid_q) : mid_q;
    return true;
}

inline bool try_stitch_mates(
    const ReadBatch& batch, int r1_idx, int r2_idx,
    int32_t win_start, int32_t win_end,
    WindowRead& merged
) {
    const auto& r1 = batch.reads[static_cast<size_t>(r1_idx)];
    const auto& r2 = batch.reads[static_cast<size_t>(r2_idx)];
    auto simple_cigar = [&](const ReadMeta& rd) {
        const uint32_t* cig = batch.cigar_ptr(rd);
        for (uint32_t k = 0; k < rd.cigar_len; ++k) {
            uint32_t op = cig[k] & 0xFu;
            if (op == 1 || op == 2 || op == 3) return false;
        }
        return true;
    };
    if (!simple_cigar(r1) || !simple_cigar(r2)) return false;

    int32_t wlen = win_end - win_start;
    std::vector<char> b1(static_cast<size_t>(wlen), 0), b2(static_cast<size_t>(wlen), 0);
    std::vector<uint8_t> q1(static_cast<size_t>(wlen), 0), q2(static_cast<size_t>(wlen), 0);

    auto fill_simple = [&](const ReadMeta& rd, std::vector<char>& bb, std::vector<uint8_t>& qq) {
        const uint32_t* cig = batch.cigar_ptr(rd);
        const char* seq = batch.seq_ptr(rd);
        const uint8_t* qual = batch.qual_ptr(rd);
        int32_t rpos = rd.pos;
        uint32_t qpos = 0;
        for (uint32_t k = 0; k < rd.cigar_len; ++k) {
            uint32_t op = cig[k] & 0xFu;
            int32_t ln = static_cast<int32_t>(cig[k] >> 4);
            if (op == 0 || op == 7 || op == 8) {
                int32_t s = std::max(rpos, win_start);
                int32_t e = std::min(rpos + ln, win_end);
                for (int32_t p = s; p < e; ++p) {
                    uint32_t qi = qpos + static_cast<uint32_t>(p - rpos);
                    uint8_t bq = qual[qi];
                    if ((rd.left_clip >= 30 && p < rd.pos + 18) ||
                        (rd.right_clip >= 30 && p >= rd.ref_end - 18)) {
                        bq = std::min<uint8_t>(bq, 11);
                    }
                    bb[static_cast<size_t>(p - win_start)] = seq[qi];
                    qq[static_cast<size_t>(p - win_start)] = bq;
                }
                rpos += ln;
                qpos += static_cast<uint32_t>(ln);
            } else if (op == 4) {
                qpos += static_cast<uint32_t>(ln);
            }
        }
    };
    fill_simple(r1, b1, q1);
    fill_simple(r2, b2, q2);

    int32_t first = -1, last = -1;
    for (int32_t i = 0; i < wlen; ++i) {
        if (b1[static_cast<size_t>(i)] || b2[static_cast<size_t>(i)]) {
            if (first < 0) first = i;
            last = i + 1;
        }
    }
    if (first < 0 || last - first < 12) return false;
    for (int32_t i = first; i < last; ++i) {
        if (!b1[static_cast<size_t>(i)] && !b2[static_cast<size_t>(i)]) return false;
    }

    merged.seq.resize(static_cast<size_t>(last - first));
    merged.qual.resize(static_cast<size_t>(last - first));
    for (int32_t i = first; i < last; ++i) {
        size_t idx = static_cast<size_t>(i);
        char c1 = b1[idx], c2 = b2[idx];
        uint8_t v1 = q1[idx], v2 = q2[idx];
        char out_c;
        uint8_t out_q;
        if (c1 && c2) {
            if (c1 == c2) {
                out_c = c1;
                out_q = std::min<uint8_t>(42, std::max(v1, v2));
            } else if (v1 > v2) {
                out_c = c1;
                out_q = static_cast<uint8_t>(std::max<int>(2, v1 - v2));
            } else if (v2 > v1) {
                out_c = c2;
                out_q = static_cast<uint8_t>(std::max<int>(2, v2 - v1));
            } else {
                out_c = c1;
                out_q = 2;
            }
        } else if (c1) {
            out_c = c1; out_q = v1;
        } else {
            out_c = c2; out_q = v2;
        }
        merged.seq[static_cast<size_t>(i - first)] = out_c;
        merged.qual[static_cast<size_t>(i - first)] = out_q;
    }
    merged.approx_offset = first;
    merged.ref_beg = win_start + first;
    merged.ref_end = win_start + last;
    merged.mapq = std::max(r1.mapq, r2.mapq);
    merged.hp = 0;
    merged.is_rev = r1.is_rev();
    merged.has_soft_clip = false;
    merged.spans_full = (first == 0 && last == wlen);
    merged.weight = 1.0f;
    merged.as_minus_xs = std::max<int16_t>(
        (r1.as_score >= 0 && r1.xs_score >= 0) ? static_cast<int16_t>(r1.as_score - r1.xs_score) : 100,
        (r2.as_score >= 0 && r2.xs_score >= 0) ? static_cast<int16_t>(r2.as_score - r2.xs_score) : 100
    );
    merged.read_cycle_mean = 75;
    return true;
}

// Fast exact Bayesian caller for clean, isolated, non-repeat SNPs
inline void call_isolated_short_snp(
    int32_t pos0, const Reference& ref,
    const ReadBatch& batch, const std::vector<int>& covering_reads,
    const std::vector<int>& mate_of,
    std::vector<VcfRecord>& out_records
) {
    uint8_t ref_b = base_to_idx(ref.seq[pos0]);
    if (ref_b >= 4) return;

    struct Obs {
        uint8_t base;
        uint8_t bq;
        uint8_t mapq;
        bool is_rev;
        int16_t as_minus_xs;
    };
    std::vector<Obs> obs;
    obs.reserve(covering_reads.size());

    auto get_base_at = [&](int ridx, uint8_t& out_bq) -> uint8_t {
        char ch = 'N';
        int bq = lookup_read_bq_at(batch, ridx, pos0, ch);
        if (bq < 0) return 4;
        const auto& rd = batch.reads[static_cast<size_t>(ridx)];
        if ((rd.left_clip >= 30 && pos0 < rd.pos + 18) ||
            (rd.right_clip >= 30 && pos0 >= rd.ref_end - 18)) {
            bq = std::min(bq, 11);
        }
        out_bq = static_cast<uint8_t>(bq);
        return base_to_idx(ch);
    };

    std::unordered_set<int> handled;
    for (int ridx : covering_reads) {
        if (handled.count(ridx)) continue;
        uint8_t bq1 = 0;
        uint8_t b1 = get_base_at(ridx, bq1);
        const auto& rd1 = batch.reads[static_cast<size_t>(ridx)];
        int16_t amx1 = (rd1.as_score >= 0 && rd1.xs_score >= 0) ? static_cast<int16_t>(rd1.as_score - rd1.xs_score) : 100;

        int midx = mate_of[static_cast<size_t>(ridx)];
        if (midx >= 0 && batch.reads[static_cast<size_t>(midx)].pos <= pos0 &&
            batch.reads[static_cast<size_t>(midx)].ref_end > pos0) {
            handled.insert(midx);
            uint8_t bq2 = 0;
            uint8_t b2 = get_base_at(midx, bq2);
            const auto& rd2 = batch.reads[static_cast<size_t>(midx)];
            int16_t amx2 = (rd2.as_score >= 0 && rd2.xs_score >= 0) ? static_cast<int16_t>(rd2.as_score - rd2.xs_score) : 100;
            if (b1 < 4 && b2 < 4) {
                if (b1 == b2) {
                    obs.push_back({b1, std::min<uint8_t>(42, std::max(bq1, bq2)), std::max(rd1.mapq, rd2.mapq),
                                   (bq1 >= bq2) ? rd1.is_rev() : rd2.is_rev(), std::max(amx1, amx2)});
                } else if (bq1 > bq2) {
                    obs.push_back({b1, static_cast<uint8_t>(std::max<int>(2, bq1 - bq2)), rd1.mapq, rd1.is_rev(), amx1});
                } else if (bq2 > bq1) {
                    obs.push_back({b2, static_cast<uint8_t>(std::max<int>(2, bq2 - bq1)), rd2.mapq, rd2.is_rev(), amx2});
                }
                continue;
            }
        }
        if (b1 < 4 && bq1 >= 6) {
            obs.push_back({b1, std::min<uint8_t>(42, bq1), rd1.mapq, rd1.is_rev(), amx1});
        }
    }

    if (obs.size() < 2) return;

    int cnt[4] = {}, fwd[4] = {}, rev[4] = {};
    int hq_fwd[4] = {}, hq_rev[4] = {};
    double mq_sum[4] = {}, bq_sum[4] = {}, amx_sum[4] = {};
    for (const auto& o : obs) {
        if (o.bq < 6) continue;
        ++cnt[o.base];
        if (o.is_rev) ++rev[o.base]; else ++fwd[o.base];
        if (o.bq >= 20) { if (o.is_rev) ++hq_rev[o.base]; else ++hq_fwd[o.base]; }
        mq_sum[o.base] += o.mapq;
        bq_sum[o.base] += o.bq;
        amx_sum[o.base] += o.as_minus_xs;
    }

    std::vector<uint8_t> alleles;
    alleles.push_back(ref_b);
    for (uint8_t b = 0; b < 4; ++b) {
        if (b == ref_b) continue;
        if (cnt[b] >= 2 || (obs.size() <= 3 && cnt[b] >= 1 && bq_sum[b] >= 30.0)) {
            alleles.push_back(b);
        }
    }
    if (alleles.size() < 2) return;

    const auto& pt = phred_tables();
    const int A = static_cast<int>(alleles.size());
    double gl[4][4] = {};

    double total_mq = 0.0;
    int n_mq = 0;
    for (const auto& o : obs) { if (o.bq >= 6) { total_mq += o.mapq; ++n_mq; } }
    double site_mean_mq = (n_mq > 0) ? (total_mq / n_mq) : 60.0;
    double alpha_hom = (site_mean_mq < 50.0) ? 0.015 : 0.004;

    for (const auto& o : obs) {
        if (o.bq < 6) continue;
        int q = std::clamp<int>(o.bq, 6, 42);
        double pm = pt.match_prob[q];
        double px = pt.mismatch_prob[q];
        double c_floor = (o.mapq >= 55) ? 0.0004 : 0.006;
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
        for (int a1 = 0; a1 < A; ++a1) {
            for (int a2 = a1; a2 < A; ++a2) {
                double p;
                if (a1 == a2 && a1 > 0) {
                    p = (1.0 - alpha_hom) * pe[a1] + alpha_hom * pe[0];
                } else {
                    p = 0.5 * pe[a1] + 0.5 * pe[a2];
                }
                gl[a1][a2] += std::log(std::max(1e-300, p));
            }
        }
    }

    double best_post = -1e18, second_post = -1e18;
    int best_a1 = 0, best_a2 = 0;
    double post_00 = gl[0][0];
    double log_theta = std::log(1.0e-3);
    double log_hom = std::log(5.0e-4);

    for (int a1 = 0; a1 < A; ++a1) {
        for (int a2 = a1; a2 < A; ++a2) {
            double pr = 0.0;
            if (a1 == 0 && a2 == 0) pr = 0.0;
            else if (a1 == 0 && a2 > 0) pr = log_theta;
            else if (a1 == a2) pr = log_hom;
            else pr = 2.0 * log_theta + std::log(2.0);
            double lp = gl[a1][a2] + pr;
            if (lp > best_post) {
                second_post = best_post;
                best_post = lp;
                best_a1 = a1;
                best_a2 = a2;
            } else if (lp > second_post) {
                second_post = lp;
            }
        }
    }

    if (best_a1 == 0 && best_a2 == 0) return;

    double qual = 10.0 * (best_post - post_00) / std::log(10.0);
    double gq = 10.0 * (best_post - second_post) / std::log(10.0);
    if (qual < 4.0) return;

    int alt_idx = (best_a1 > 0) ? best_a1 : best_a2;
    uint8_t ab = alleles[static_cast<size_t>(alt_idx)];
    double fs = fisher_strand_phred(fwd[ref_b], rev[ref_b], fwd[ab], rev[ab]);
    double sor = compute_sor(fwd[ref_b], rev[ref_b], fwd[ab], rev[ab]);
    double mean_mq_ref = (cnt[ref_b] > 0) ? (mq_sum[ref_b] / cnt[ref_b]) : 60.0;
    double mean_mq_alt = (cnt[ab] > 0) ? (mq_sum[ab] / cnt[ab]) : 0.0;
    double mean_bq_ref = (cnt[ref_b] > 0) ? (bq_sum[ref_b] / cnt[ref_b]) : 35.0;
    double mean_bq_alt = (cnt[ab] > 0) ? (bq_sum[ab] / cnt[ab]) : 0.0;
    double mean_amx_alt = (cnt[ab] > 0) ? (amx_sum[ab] / cnt[ab]) : 100.0;

    // DRAGEN-style BQD + high-BQ Strand Confirmation + FRD filters (calibrated for both 35x and 10x!)
    if (cnt[ab] >= 3 && (hq_fwd[ab] == 0 || hq_rev[ab] == 0)) {
        int opp_ref = (hq_fwd[ab] == 0) ? fwd[ref_b] : rev[ref_b];
        if (opp_ref >= 5 && mean_bq_alt < 26.5) return;
        if (opp_ref >= 8 && mean_bq_alt < 31.0 && fs > 14.0 && sor > 2.4) return;
        if (cnt[ab] >= 5 && opp_ref >= 10 && fs > 25.0 && sor > 3.2) return;
    }
    if (cnt[ab] >= 3 && mean_bq_alt < 19.5 && (mean_bq_ref >= 24.0 || mean_bq_ref - mean_bq_alt >= 6.0) && qual < 180.0) return;
    if (fs > 65.0 && sor > 4.5) return;
    if (cnt[ref_b] >= 4 && mean_mq_ref >= 45.0 && mean_mq_alt <= 18.0 && mean_amx_alt < 12.0) return;
    if (cnt[ref_b] >= 5 && mean_mq_ref >= 50.0 && mean_mq_alt <= 12.0) return;
    if (mean_bq_alt < 15.0 && qual < 30.0) return;
    double af = static_cast<double>(cnt[ab]) / static_cast<double>(obs.size());
    if (obs.size() >= 18 && af < 0.12 && qual < 35.0) return;

    VcfRecord rec;
    rec.pos = pos0 + 1;
    rec.ref = std::string(1, idx_to_base(ref_b));
    rec.qual = std::min(999.0, qual);
    rec.filter = "PASS";
    rec.gq = std::clamp<int>(static_cast<int>(std::round(gq)), 0, 99);
    rec.dp = static_cast<int>(obs.size());
    rec.ad.push_back(cnt[ref_b]);
    if (best_a1 == 0) {
        rec.alts.push_back(std::string(1, idx_to_base(alleles[static_cast<size_t>(best_a2)])));
        rec.gt1 = 0; rec.gt2 = 1;
        rec.ad.push_back(cnt[alleles[static_cast<size_t>(best_a2)]]);
    } else if (best_a1 == best_a2) {
        rec.alts.push_back(std::string(1, idx_to_base(alleles[static_cast<size_t>(best_a1)])));
        rec.gt1 = 1; rec.gt2 = 1;
        rec.ad.push_back(cnt[alleles[static_cast<size_t>(best_a1)]]);
    } else {
        rec.alts.push_back(std::string(1, idx_to_base(alleles[static_cast<size_t>(best_a1)])));
        rec.alts.push_back(std::string(1, idx_to_base(alleles[static_cast<size_t>(best_a2)])));
        rec.gt1 = 1; rec.gt2 = 2;
        rec.ad.push_back(cnt[alleles[static_cast<size_t>(best_a1)]]);
        rec.ad.push_back(cnt[alleles[static_cast<size_t>(best_a2)]]);
    }
    out_records.push_back(std::move(rec));
}

// Process a full Illumina genomic chunk [chunk_beg, chunk_end)
inline void call_short_chunk(
    const BamFile& bam, const Reference& ref,
    int32_t chunk_beg, int32_t chunk_end,
    std::vector<VcfRecord>& out_records
) {
    const int32_t chr_len = static_cast<int32_t>(ref.seq.size());
    const int32_t PAD = 350;
    const int32_t fetch_beg = std::max(0, chunk_beg - PAD);
    const int32_t fetch_end = std::min(chr_len, chunk_end + PAD);
    const int32_t flen = fetch_end - fetch_beg;

    ReadBatch batch;
    batch.reserve_for_short(static_cast<size_t>(flen / 4));
    bam.fetch_region(fetch_beg, fetch_end, batch, /*min_mapq=*/1, /*parse_as_xs=*/true);
    if (batch.reads.empty()) return;

    const int n_reads = static_cast<int>(batch.reads.size());

    // 1. Identify overlapping mate pairs
    std::vector<int> mate_of(static_cast<size_t>(n_reads), -1);
    {
        std::unordered_map<uint64_t, int> seen_mate;
        seen_mate.reserve(static_cast<size_t>(n_reads));
        for (int i = 0; i < n_reads; ++i) {
            const auto& rd = batch.reads[static_cast<size_t>(i)];
            if (!rd.is_paired()) continue;
            auto it = seen_mate.find(rd.qname_hash);
            if (it != seen_mate.end()) {
                int j = it->second;
                const auto& rj = batch.reads[static_cast<size_t>(j)];
                if (rj.ref_end > rd.pos && rd.ref_end > rj.pos) {
                    mate_of[static_cast<size_t>(j)] = i;
                    mate_of[static_cast<size_t>(i)] = j;
                }
                seen_mate.erase(it);
            } else {
                seen_mate.emplace(rd.qname_hash, i);
            }
        }
    }

    // 2. Fast pileup pass to locate active sites & max indel spans
    std::vector<ShortPileCol> pile(static_cast<size_t>(flen));
    for (int i = 0; i < n_reads; ++i) {
        const auto& rd = batch.reads[static_cast<size_t>(i)];
        int32_t ov_skip_end = -1;
        int m = mate_of[static_cast<size_t>(i)];
        if (m >= 0 && m < i) ov_skip_end = batch.reads[static_cast<size_t>(m)].ref_end;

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
                int32_t s = std::max(rpos, fetch_beg);
                if (ov_skip_end > s) s = ov_skip_end;
                int32_t e = std::min(rpos + ln, fetch_end);
                for (int32_t p = s; p < e; ++p) {
                    uint32_t qi = qpos + static_cast<uint32_t>(p - rpos);
                    uint8_t bq = qual[qi];
                    if (bq < 6) continue;
                    uint8_t bi = base_to_idx(seq[qi]);
                    if (bi < 4) {
                        auto& col = pile[static_cast<size_t>(p - fetch_beg)];
                        ++col.dp;
                        ++col.base_cnt[bi];
                        if (!rev) ++col.base_fwd[bi];
                        col.bq_sum[bi] += bq;
                    }
                }
                rpos += ln;
                qpos += static_cast<uint32_t>(ln);
            } else if (op == 1) {
                if (rpos >= fetch_beg && rpos < fetch_end && rpos >= ov_skip_end) {
                    auto& col = pile[static_cast<size_t>(rpos - fetch_beg)];
                    ++col.ins_cnt;
                    col.max_ins_len = std::max<uint8_t>(col.max_ins_len, static_cast<uint8_t>(std::min(100, ln)));
                }
                qpos += static_cast<uint32_t>(ln);
            } else if (op == 2) {
                if (rpos >= fetch_beg && rpos < fetch_end && rpos >= ov_skip_end) {
                    auto& col = pile[static_cast<size_t>(rpos - fetch_beg)];
                    ++col.del_cnt;
                    col.max_del_len = std::max<uint8_t>(col.max_del_len, static_cast<uint8_t>(std::min(100, ln)));
                }
                rpos += ln;
            } else if (op == 3) {
                rpos += ln;
            } else if (op == 4) {
                // Only record clean, moderate-length soft clips (4..45 bp, high BQ, non-poly-G)
                if (ln >= 4 && ln <= 45 && rpos >= fetch_beg && rpos < fetch_end) {
                    int check_n = std::min(ln, 12);
                    uint32_t s0 = (k == 0) ? (qpos + static_cast<uint32_t>(ln - check_n)) : qpos;
                    int hq = 0;
                    for (int t = 0; t < check_n; ++t) if (qual[s0 + static_cast<uint32_t>(t)] >= 24) ++hq;
                    if (hq * 2 >= check_n && !is_low_complexity_clip(seq + s0, check_n)) {
                        auto& col = pile[static_cast<size_t>(rpos - fetch_beg)];
                        if (rev) ++col.sclip_rev; else ++col.sclip_fwd;
                    }
                }
                qpos += static_cast<uint32_t>(ln);
            }
        }
    }

    // 3. Detect active sites & build expanded, cleanly merged active regions
    struct ActiveRegion {
        int32_t core_start;
        int32_t core_end; // exclusive
        int32_t win_start;
        int32_t win_end;
        bool complex;
    };
    std::vector<ActiveRegion> raw_regions;
    for (int32_t off = 0; off < flen; ++off) {
        int32_t pos0 = fetch_beg + off;
        if (pos0 < chunk_beg - 80 || pos0 >= chunk_end + 80) continue;
        uint8_t rb = base_to_idx(ref.seq[pos0]);
        if (rb >= 4) continue;
        const auto& col = pile[static_cast<size_t>(off)];
        if (col.dp < 2 && col.ins_cnt < 2 && col.del_cnt < 2) continue;

        int best_alt = 0;
        uint32_t best_bq = 0;
        for (int b = 0; b < 4; ++b) {
            if (b == rb) continue;
            if (col.base_cnt[b] > best_alt) {
                best_alt = col.base_cnt[b];
                best_bq = col.bq_sum[b];
            }
        }

        int sclip_tot = col.sclip_fwd + col.sclip_rev;
        // Include 3-bp local indel & soft-clip sums so split repeat indels and indel+clip loci trigger at both 35x and 10x
        int ins_sum3 = col.ins_cnt;
        int del_sum3 = col.del_cnt;
        int sc_sum5 = sclip_tot;
        for (int d = -2; d <= 2; ++d) {
            if (d == 0) continue;
            int32_t j = off + d;
            if (j < 0 || j >= flen) continue;
            const auto& nc = pile[static_cast<size_t>(j)];
            sc_sum5 += nc.sclip_fwd + nc.sclip_rev;
            if (d >= -1 && d <= 1) {
                ins_sum3 += nc.ins_cnt;
                del_sum3 += nc.del_cnt;
            }
        }

        bool snp_trig = (best_alt >= 2 && (best_alt * 10 >= col.dp || col.dp <= 20) && best_bq >= 22) ||
                        (col.dp <= 3 && best_alt == col.dp && best_alt >= 1 && best_bq >= 25);
        bool indel_trig = (col.ins_cnt >= 2 && (col.ins_cnt * 20 >= col.dp || col.dp <= 40)) ||
                          (col.del_cnt >= 2 && (col.del_cnt * 20 >= col.dp || col.dp <= 40)) ||
                          (col.ins_cnt >= 1 && ins_sum3 >= 2 && (ins_sum3 * 16 >= col.dp || col.dp <= 32)) ||
                          (col.del_cnt >= 1 && del_sum3 >= 2 && (del_sum3 * 16 >= col.dp || col.dp <= 32)) ||
                          ((col.ins_cnt + col.del_cnt >= 1) && (col.ins_cnt + col.del_cnt + sc_sum5 >= 3) && (col.dp <= 20 || (col.ins_cnt + col.del_cnt + sc_sum5) * 8 >= col.dp));
        bool clip_trig = (sclip_tot >= 4 && col.sclip_fwd >= 1 && col.sclip_rev >= 1 && (sclip_tot * 8 >= col.dp || col.dp <= 15)) ||
                         (sclip_tot >= 6 && sclip_tot * 5 >= col.dp);

        if (snp_trig || indel_trig || clip_trig) {
            int32_t c_end = pos0 + 1;
            if (col.del_cnt >= 2 && col.max_del_len > 0) {
                c_end = std::max(c_end, std::min(chr_len, pos0 + static_cast<int32_t>(col.max_del_len) + 2));
            }
            bool is_cplx = indel_trig || clip_trig || (c_end - pos0 > 1);
            if (!raw_regions.empty() && pos0 <= raw_regions.back().core_end + 25 &&
                (c_end - raw_regions.back().core_start) <= 180) {
                raw_regions.back().core_end = std::max(raw_regions.back().core_end, c_end);
                raw_regions.back().complex = true;
            } else {
                raw_regions.push_back({pos0, c_end, pos0, c_end, is_cplx});
            }
        }
    }
    if (raw_regions.empty()) return;

    // Expand repeats & flanks, then merge any overlapping complex regions cleanly
    for (auto& reg : raw_regions) {
        if (!reg.complex && (reg.core_end - reg.core_start == 1)) {
            int32_t p = reg.core_start;
            RepeatInfo ri = ref.repeat_at(p);
            if (ri.run_len >= 5) {
                reg.complex = true;
            } else {
                int32_t l = std::max(fetch_beg, p - 12);
                int32_t r = std::min(fetch_end - 1, p + 12);
                for (int32_t x = l; x <= r; ++x) {
                    const auto& c = pile[static_cast<size_t>(x - fetch_beg)];
                    if (c.ins_cnt >= 1 || c.del_cnt >= 1 || (c.sclip_fwd + c.sclip_rev) >= 3) {
                        reg.complex = true;
                        break;
                    }
                }
            }
        }
        if (reg.complex) {
            RepeatInfo r_left = ref.repeat_at(reg.core_start);
            if (r_left.run_len >= 4) reg.core_start = std::min(reg.core_start, std::max(0, r_left.start - 1));
            RepeatInfo r_right = ref.repeat_at(reg.core_end - 1);
            if (r_right.run_len >= 4) reg.core_end = std::max(reg.core_end, std::min(chr_len, r_right.end + 1));
            for (int32_t x = std::max(0, reg.core_start - 5); x < std::min(chr_len, reg.core_end + 5); ++x) {
                RepeatInfo rx = ref.repeat_at(x);
                if (rx.run_len >= 6 && rx.start <= reg.core_end + 2 && rx.end >= reg.core_start - 2) {
                    reg.core_start = std::min(reg.core_start, std::max(0, rx.start - 1));
                    reg.core_end = std::max(reg.core_end, std::min(chr_len, rx.end + 1));
                }
            }
            if (reg.core_end - reg.core_start > 280) reg.core_end = reg.core_start + 280;
            reg.win_start = std::max(0, reg.core_start - 30);
            reg.win_end = std::min(chr_len, reg.core_end + 30);
        } else {
            reg.win_start = reg.core_start;
            reg.win_end = reg.core_end;
        }
    }

    // Merge overlapping expanded regions so two windows never duplicate calls
    std::vector<ActiveRegion> regions;
    for (auto& reg : raw_regions) {
        if (!regions.empty() && reg.complex && regions.back().complex &&
            reg.core_start <= regions.back().core_end + 12 &&
            (reg.core_end - regions.back().core_start) <= 300) {
            regions.back().core_end = std::max(regions.back().core_end, reg.core_end);
            regions.back().win_start = std::min(regions.back().win_start, reg.win_start);
            regions.back().win_end = std::max(regions.back().win_end, reg.win_end);
        } else {
            regions.push_back(reg);
        }
    }

    PairHMMWorkspace hmm_ws;
    int r_head = 0;

    for (const auto& reg : regions) {
        if (reg.core_end <= chunk_beg - 30 || reg.core_start >= chunk_end + 30) continue;

        int32_t win_start = reg.win_start;
        int32_t win_end = reg.win_end;

        while (r_head < n_reads && batch.reads[static_cast<size_t>(r_head)].ref_end <= win_start - 300) {
            ++r_head;
        }

        std::vector<int> cov_reads;
        for (int i = r_head; i < n_reads; ++i) {
            const auto& rd = batch.reads[static_cast<size_t>(i)];
            if (rd.pos >= win_end + 15) break;
            if (rd.ref_end > win_start - 15 && rd.pos < win_end + 15) {
                cov_reads.push_back(i);
            }
        }
        if (cov_reads.empty()) continue;
        // Cap extreme coverage (> 300 reads) upfront to guarantee bounded O(1) runtime in satellite repeats
        if (cov_reads.size() > 300) {
            std::vector<int> sub;
            sub.reserve(300);
            double step = static_cast<double>(cov_reads.size()) / 300.0;
            for (int k = 0; k < 300; ++k) sub.push_back(cov_reads[static_cast<size_t>(k * step)]);
            cov_reads.swap(sub);
        }

        if (!reg.complex) {
            if (reg.core_start >= chunk_beg && reg.core_start < chunk_end) {
                call_isolated_short_snp(reg.core_start, ref, batch, cov_reads, mate_of, out_records);
            }
            continue;
        }

        // =====================================================================
        // Local Haplotype Assembly + Repeat-Aware Pair-HMM + Per-Site Marginalization
        // =====================================================================
        std::string ref_slice = ref.seq.substr(static_cast<size_t>(win_start), static_cast<size_t>(win_end - win_start));
        int Rlen = static_cast<int>(ref_slice.size());
        if (Rlen < 20) continue;

        std::vector<WindowRead> wreads;
        std::vector<int> wr_ridx;
        wreads.reserve(cov_reads.size());
        wr_ridx.reserve(cov_reads.size());
        std::unordered_set<int> used_ridx;

        for (int ridx : cov_reads) {
            if (used_ridx.count(ridx)) continue;
            int midx = mate_of[static_cast<size_t>(ridx)];
            bool mate_in_win = (midx >= 0 &&
                                !used_ridx.count(midx) &&
                                batch.reads[static_cast<size_t>(midx)].ref_end > win_start &&
                                batch.reads[static_cast<size_t>(midx)].pos < win_end);
            if (mate_in_win) {
                WindowRead merged;
                if (try_stitch_mates(batch, ridx, midx, win_start, win_end, merged)) {
                    used_ridx.insert(ridx);
                    used_ridx.insert(midx);
                    wreads.push_back(std::move(merged));
                    wr_ridx.push_back(ridx);
                    continue;
                }
                // Extract both mates; ONLY apply 0.5 weight if BOTH actually cover the window cleanly!
                WindowRead wr1, wr2;
                bool ok1 = extract_short_window_read(batch, ridx, win_start, win_end, reg.core_start, reg.core_end, wr1);
                bool ok2 = extract_short_window_read(batch, midx, win_start, win_end, reg.core_start, reg.core_end, wr2);
                used_ridx.insert(ridx);
                used_ridx.insert(midx);
                if (ok1 && ok2) {
                    // Only split 0.5/0.5 weight if BOTH mates actually span the active core!
                    // If one mate terminates inside a repeat core, the spanning mate carries full fragment weight 1.0.
                    bool span1 = (wr1.ref_beg <= reg.core_start && wr1.ref_end >= reg.core_end);
                    bool span2 = (wr2.ref_beg <= reg.core_start && wr2.ref_end >= reg.core_end);
                    if (span1 && span2) {
                        wr1.weight = 0.5f;
                        wr2.weight = 0.5f;
                        wreads.push_back(std::move(wr1)); wr_ridx.push_back(ridx);
                        wreads.push_back(std::move(wr2)); wr_ridx.push_back(midx);
                    } else if (span1) {
                        wreads.push_back(std::move(wr1)); wr_ridx.push_back(ridx);
                    } else if (span2) {
                        wreads.push_back(std::move(wr2)); wr_ridx.push_back(midx);
                    } else {
                        wr1.weight = 0.5f;
                        wr2.weight = 0.5f;
                        wreads.push_back(std::move(wr1)); wr_ridx.push_back(ridx);
                        wreads.push_back(std::move(wr2)); wr_ridx.push_back(midx);
                    }
                } else if (ok1) {
                    wreads.push_back(std::move(wr1)); wr_ridx.push_back(ridx);
                } else if (ok2) {
                    wreads.push_back(std::move(wr2)); wr_ridx.push_back(midx);
                }
                continue;
            }
            WindowRead wr;
            if (extract_short_window_read(batch, ridx, win_start, win_end, reg.core_start, reg.core_end, wr)) {
                wreads.push_back(std::move(wr));
                wr_ridx.push_back(ridx);
            }
            used_ridx.insert(ridx);
        }
        if (wreads.size() < 2) continue;

        if (wreads.size() > 120) {
            std::vector<WindowRead> sub;
            std::vector<int> sub_idx;
            sub.reserve(120);
            sub_idx.reserve(120);
            double step = static_cast<double>(wreads.size()) / 120.0;
            for (int k = 0; k < 120; ++k) {
                size_t si = static_cast<size_t>(k * step);
                sub.push_back(std::move(wreads[si]));
                sub_idx.push_back(wr_ridx[si]);
            }
            wreads.swap(sub);
            wr_ridx.swap(sub_idx);
        }

        // Candidate Haplotype Generation (3 complementary sources)
        std::vector<std::string> haps;
        std::unordered_set<std::string> hap_set;
        auto add_hap = [&](const std::string& s) {
            if (s.size() < 15 || s.size() > ref_slice.size() + 100) return;
            if (hap_set.insert(s).second) haps.push_back(s);
        };
        add_hap(ref_slice);

        // Source 1: Exact full-spanning read substrings
        std::unordered_map<std::string, int> span_counts;
        int total_spanning = 0;
        int n_soft_clipped = 0;
        for (const auto& wr : wreads) {
            if (wr.has_soft_clip) ++n_soft_clipped;
            if (wr.spans_full) {
                ++total_spanning;
                if (wr.seq.find('N') == std::string::npos) ++span_counts[wr.seq];
            }
        }
        {
            std::vector<std::pair<int, std::string>> sc_list;
            int min_span = (total_spanning <= 8) ? 1 : 2;
            for (const auto& kv : span_counts) {
                if (kv.second >= min_span && kv.first != ref_slice) sc_list.push_back({kv.second, kv.first});
            }
            std::sort(sc_list.begin(), sc_list.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
            for (size_t i = 0; i < sc_list.size() && haps.size() < 10; ++i) add_hap(sc_list[i].second);
        }

        // Source 2: CIGAR-extracted candidate edits (single + co-occurring multi-edit + top disjoint combinations)
        {
            std::unordered_map<std::string, std::pair<RawEdit, int>> edit_counts;
            std::vector<std::vector<RawEdit>> per_read_edits;
            per_read_edits.reserve(cov_reads.size());

            for (int ridx : cov_reads) {
                const auto& rd = batch.reads[static_cast<size_t>(ridx)];
                const uint32_t* cig = batch.cigar_ptr(rd);
                const char* seq = batch.seq_ptr(rd);
                const uint8_t* qual = batch.qual_ptr(rd);
                int32_t rpos = rd.pos;
                uint32_t qpos = 0;
                std::vector<RawEdit> redits;

                for (uint32_t k = 0; k < rd.cigar_len; ++k) {
                    uint32_t op = cig[k] & 0xFu;
                    int32_t ln = static_cast<int32_t>(cig[k] >> 4);
                    if (op == 0 || op == 7 || op == 8) {
                        int32_t s = std::max(rpos, reg.core_start - 3);
                        int32_t e = std::min(rpos + ln, reg.core_end + 3);
                        for (int32_t p = s; p < e; ++p) {
                            uint32_t qi = qpos + static_cast<uint32_t>(p - rpos);
                            if (qual[qi] < 13) continue;
                            char rb = ref.seq[p];
                            char qb = seq[qi];
                            if (qb != rb && base_to_idx(qb) < 4) {
                                redits.push_back({p, std::string(1, rb), std::string(1, qb)});
                            }
                        }
                        rpos += ln;
                        qpos += static_cast<uint32_t>(ln);
                    } else if (op == 1) {
                        if (rpos >= reg.core_start - 3 && rpos <= reg.core_end + 3 && ln <= 80 && rpos > 0) {
                            std::string ins(seq + qpos, static_cast<size_t>(ln));
                            if (ins.find('N') == std::string::npos) {
                                char anchor = ref.seq[rpos - 1];
                                RawEdit ev{rpos - 1, std::string(1, anchor), std::string(1, anchor) + ins};
                                normalize_edit(ev, ref.seq);
                                if (ev.pos0 >= win_start && ev.pos0 + static_cast<int32_t>(ev.ref.size()) <= win_end) {
                                    redits.push_back(ev);
                                }
                            }
                        }
                        qpos += static_cast<uint32_t>(ln);
                    } else if (op == 2) {
                        if (rpos >= reg.core_start - 3 && rpos <= reg.core_end + 3 && ln <= 80 && rpos > 0 && rpos + ln <= chr_len) {
                            char anchor = ref.seq[rpos - 1];
                            RawEdit ev{rpos - 1, std::string(1, anchor) + ref.seq.substr(static_cast<size_t>(rpos), static_cast<size_t>(ln)), std::string(1, anchor)};
                            normalize_edit(ev, ref.seq);
                            if (ev.pos0 >= win_start && ev.pos0 + static_cast<int32_t>(ev.ref.size()) <= win_end) {
                                redits.push_back(ev);
                            }
                        }
                        rpos += ln;
                    } else if (op == 3) {
                        rpos += ln;
                    } else if (op == 4) {
                        qpos += static_cast<uint32_t>(ln);
                    }
                }
                for (const auto& ev : redits) {
                    std::string key = std::to_string(ev.pos0) + ":" + ev.ref + ">" + ev.alt;
                    auto it = edit_counts.find(key);
                    if (it == edit_counts.end()) edit_counts.emplace(std::move(key), std::make_pair(ev, 1));
                    else it->second.second += 1;
                }
                if (redits.size() >= 2 && redits.size() <= 5) per_read_edits.push_back(std::move(redits));
            }

            int min_ed = (wreads.size() <= 10) ? 1 : 2;
            std::vector<std::pair<int, RawEdit>> top_edits;
            for (const auto& kv : edit_counts) {
                if (kv.second.second >= min_ed) top_edits.push_back({kv.second.second, kv.second.first});
            }
            std::sort(top_edits.begin(), top_edits.end(), [](const auto& a, const auto& b) { return a.first > b.first; });

            for (size_t i = 0; i < top_edits.size() && i < 10 && haps.size() < 16; ++i) {
                add_hap(apply_edits_slice(ref.seq, win_start, win_end, {top_edits[i].second}));
            }
            std::unordered_map<std::string, int> combo_cnt;
            for (auto& re : per_read_edits) {
                std::sort(re.begin(), re.end());
                bool ok = true;
                for (size_t i = 1; i < re.size(); ++i) {
                    if (re[i].pos0 < re[i - 1].pos0 + static_cast<int32_t>(re[i - 1].ref.size())) { ok = false; break; }
                }
                if (!ok) continue;
                ++combo_cnt[apply_edits_slice(ref.seq, win_start, win_end, re)];
            }
            std::vector<std::pair<int, std::string>> combos;
            for (const auto& kv : combo_cnt) if (kv.second >= 2) combos.push_back({kv.second, kv.first});
            std::sort(combos.begin(), combos.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
            for (size_t i = 0; i < combos.size() && haps.size() < 18; ++i) add_hap(combos[i].second);

            // Generate all non-empty disjoint subsets of up to top 4 strong edits so every cis-combination exists!
            std::vector<RawEdit> strong;
            for (size_t i = 0; i < top_edits.size() && strong.size() < 4; ++i) {
                if (top_edits[i].first >= 2) strong.push_back(top_edits[i].second);
            }
            if (strong.size() >= 2) {
                int M = static_cast<int>(strong.size());
                for (int mask = 3; mask < (1 << M) && haps.size() < 22; ++mask) {
                    if (__builtin_popcount(static_cast<unsigned>(mask)) < 2) continue;
                    std::vector<RawEdit> sub_e;
                    for (int b = 0; b < M; ++b) if (mask & (1 << b)) sub_e.push_back(strong[static_cast<size_t>(b)]);
                    std::sort(sub_e.begin(), sub_e.end());
                    bool ok = true;
                    for (size_t i = 1; i < sub_e.size(); ++i) {
                        if (sub_e[i].pos0 < sub_e[i - 1].pos0 + static_cast<int32_t>(sub_e[i - 1].ref.size())) { ok = false; break; }
                    }
                    if (ok) add_hap(apply_edits_slice(ref.seq, win_start, win_end, sub_e));
                }
            }
        }

        // Source 3: Local de Bruijn Graph Assembler
        if (n_soft_clipped >= 2 || total_spanning * 2 < static_cast<int>(wreads.size()) || haps.size() <= 1) {
            std::vector<std::string> rseqs;
            std::vector<std::vector<uint8_t>> rquals;
            rseqs.reserve(wreads.size());
            rquals.reserve(wreads.size());
            for (const auto& wr : wreads) {
                rseqs.push_back(wr.seq);
                rquals.push_back(wr.qual);
            }
            int min_ew = (wreads.size() <= 10) ? 1 : 2;
            auto dbg_haps = LocalDBGAssembler::assemble(ref_slice, rseqs, rquals, min_ew, 6);
            for (const auto& dh : dbg_haps) if (haps.size() < 20) add_hap(dh);
        }

        if (haps.size() < 2) continue;

        const int K = static_cast<int>(haps.size());
        std::vector<HapProfile> profiles(static_cast<size_t>(K));
        int max_hap_len_diff = 0;
        for (int h = 0; h < K; ++h) {
            profiles[static_cast<size_t>(h)].build(haps[static_cast<size_t>(h)], Platform::ILLUMINA);
            int d = std::abs(static_cast<int>(haps[static_cast<size_t>(h)].size()) - Rlen);
            if (d > max_hap_len_diff) max_hap_len_diff = d;
        }

        const int nr = static_cast<int>(wreads.size());
        std::vector<double> raw_ll(static_cast<size_t>(nr * K), 0.0);
        int band_half = std::max(24, max_hap_len_diff + 16);

        for (int r = 0; r < nr; ++r) {
            const auto& wr = wreads[static_cast<size_t>(r)];
            int ej = (Rlen > 65 && !wr.has_soft_clip) ? wr.approx_offset : -1;
            for (int h = 0; h < K; ++h) {
                raw_ll[static_cast<size_t>(r * K + h)] = hmm_ws.compute_log_likelihood(
                    wr.seq.data(), wr.qual.data(), static_cast<int>(wr.seq.size()),
                    profiles[static_cast<size_t>(h)], Platform::ILLUMINA, ej, band_half
                );
            }
        }

        std::vector<std::vector<RawEdit>> hap_edits(static_cast<size_t>(K));
        for (int h = 1; h < K; ++h) {
            hap_edits[static_cast<size_t>(h)] = align_hap_to_ref(ref_slice, win_start, haps[static_cast<size_t>(h)], ref.seq);
        }

        // GATK-style Per-Site Allele Likelihood Marginalization & Genotyping!
        marginalize_and_genotype_window(
            Platform::ILLUMINA, ref, chunk_beg, chunk_end,
            haps, hap_edits, wreads, raw_ll,
            &batch, &wr_ridx, out_records
        );
    }
}

} // namespace helix
