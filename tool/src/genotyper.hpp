#pragma once
#include "types.hpp"
#include "fasta.hpp"
#include "pairhmm.hpp"
#include "assembler.hpp"

#include <cmath>
#include <vector>
#include <string>
#include <unordered_map>
#include <algorithm>

namespace helix {

inline double log_add_exp(double a, double b) {
    if (a < b) std::swap(a, b);
    if (b <= -1e15) return a;
    double d = b - a;
    if (d < -40.0) return a;
    return a + std::log1p(std::exp(d));
}

// Compute Symmetric Odds Ratio (SOR) for 2x2 strand table (GATK formula)
inline double compute_sor(int ref_f, int ref_r, int alt_f, int alt_r) {
    double rf = ref_f + 1.0, rr = ref_r + 1.0, af = alt_f + 1.0, ar = alt_r + 1.0;
    double r = (rf * ar) / (rr * af);
    double sym_ratio = r + 1.0 / r;
    double ref_ratio = std::min(rf, rr) / std::max(rf, rr);
    double alt_ratio = std::min(af, ar) / std::max(af, ar);
    return std::log(sym_ratio) + std::log(ref_ratio) - std::log(alt_ratio);
}

// Two-sided Fisher's exact test Phred-scaled strand bias (FS)
inline double fisher_strand_phred(int a, int b, int c, int d) {
    int n = a + b + c + d;
    if (n == 0) return 0.0;
    static const std::vector<double> lfact = []() {
        std::vector<double> lf(2048, 0.0);
        for (int i = 1; i < 2048; ++i) lf[i] = lf[i - 1] + std::log(static_cast<double>(i));
        return lf;
    }();
    auto lf = [&](int x) -> double {
        if (x < 2048) return lfact[static_cast<size_t>(x)];
        return std::lgamma(static_cast<double>(x + 1));
    };
    int r1 = a + b, r2 = c + d, c1 = a + c;
    double denom = lf(n) - lf(r1) - lf(r2) - lf(c1) - lf(n - c1);
    auto log_p = [&](int x) -> double {
        return -denom - lf(x) - lf(r1 - x) - lf(c1 - x) - lf(r2 - c1 + x);
    };
    double p_obs = log_p(a);
    int lo = std::max(0, c1 - r2);
    int hi = std::min(r1, c1);
    double log_sum = -1e18;
    for (int x = lo; x <= hi; ++x) {
        double lp = log_p(x);
        if (lp <= p_obs + 1e-9) {
            log_sum = log_add_exp(log_sum, lp);
        }
    }
    if (log_sum >= 0.0) return 0.0;
    return std::min(200.0, -10.0 * log_sum / std::log(10.0));
}

// Single-allele germline log-prior calibrated by variant type and repeat context
inline double allele_log_prior(const Reference& ref, int32_t pos0, const std::string& ref_al, const std::string& alt_al) {
    if (ref_al == alt_al) return 0.0;
    if (ref_al.size() == 1 && alt_al.size() == 1) {
        return std::log(1.0e-3); // SNP heterozygosity ~ 1/1000
    }
    if (ref_al.size() == alt_al.size()) {
        // MNV: count base differences
        int diffs = 0;
        for (size_t i = 0; i < ref_al.size(); ++i) if (ref_al[i] != alt_al[i]) ++diffs;
        return diffs * std::log(2.0e-3);
    }
    // Indel prior: elevated in homopolymers & STRs where biological mutation rate is higher
    RepeatInfo ri = ref.repeat_at(pos0);
    double p = 1.5e-4;
    if (ri.period == 1 && ri.run_len >= 8) p = 2.0e-3;
    else if (ri.period == 1 && ri.run_len >= 5) p = 8.0e-4;
    else if (ri.period >= 2 && ri.run_len >= 8) p = 1.5e-3;
    int diff = std::abs(static_cast<int>(alt_al.size()) - static_cast<int>(ref_al.size()));
    if (diff > 15) p *= 0.5;
    return std::log(p);
}

// Helper to look up base quality of a read at exact reference position pos0 (for Illumina BQD)
inline int lookup_read_bq_at(const ReadBatch& batch, int ridx, int32_t pos0, char& out_base) {
    const auto& rd = batch.reads[static_cast<size_t>(ridx)];
    if (rd.pos > pos0 || rd.ref_end <= pos0) return -1;
    const uint32_t* cig = batch.cigar_ptr(rd);
    const char* seq = batch.seq_ptr(rd);
    const uint8_t* qual = batch.qual_ptr(rd);
    int32_t rpos = rd.pos;
    uint32_t qpos = 0;
    for (uint32_t k = 0; k < rd.cigar_len; ++k) {
        uint32_t op = cig[k] & 0xFu;
        int32_t ln = static_cast<int32_t>(cig[k] >> 4);
        if (op == 0 || op == 7 || op == 8) {
            if (pos0 >= rpos && pos0 < rpos + ln) {
                uint32_t qi = qpos + static_cast<uint32_t>(pos0 - rpos);
                out_base = seq[qi];
                return static_cast<int>(qual[qi]);
            }
            rpos += ln;
            qpos += static_cast<uint32_t>(ln);
        } else if (op == 1 || op == 4) {
            qpos += static_cast<uint32_t>(ln);
        } else if (op == 2 || op == 3) {
            if (pos0 >= rpos && pos0 < rpos + ln) return -1;
            rpos += ln;
        }
        if (rpos > pos0) break;
    }
    return -1;
}

// GATK-style Per-Site Allele Likelihood Marginalization Genotyper.
// Given candidate haplotypes haps[0..K-1] (0=ref), their extracted edits hap_edits[0..K-1],
// window reads wreads[0..nr-1], and raw Pair-HMM log-likelihood matrix raw_ll[r*K + h],
// decomposes edits into disjoint candidate site clusters, marginalizes read-to-allele
// likelihoods per site, computes diploid genotype posteriors (unphased for Illumina,
// HP1/HP2-phased for PacBio/ONT), applies site-level QC filters (BQD/FRD/SB), and emits clean VCF records.
inline void marginalize_and_genotype_window(
    Platform plat,
    const Reference& ref,
    int32_t chunk_beg, int32_t chunk_end,
    const std::vector<std::string>& haps,
    const std::vector<std::vector<RawEdit>>& hap_edits,
    const std::vector<WindowRead>& wreads,
    const std::vector<double>& raw_ll, // size nr * K
    const ReadBatch* orig_batch,       // optional: for exact per-SNP BQ lookup on Illumina BQD
    const std::vector<int>* wr_ridx,   // optional: maps wreads[r] -> ReadBatch idx (-1 if stitched)
    std::vector<VcfRecord>& out_records
) {
    const int K = static_cast<int>(haps.size());
    const int nr = static_cast<int>(wreads.size());
    if (K < 2 || nr < 2) return;

    // 1. Prune clearly unsupported / artifactual multi-edit soft-clip haplotypes before site discovery
    std::vector<uint8_t> hap_alive(static_cast<size_t>(K), 0);
    hap_alive[0] = 1; // reference always alive
    for (int h = 1; h < K; ++h) {
        if (hap_edits[static_cast<size_t>(h)].empty()) continue;
        int n_pref = 0, n_clean_pref = 0;
        int pf = 0, pr = 0;
        for (int r = 0; r < nr; ++r) {
            double l0 = raw_ll[static_cast<size_t>(r * K + 0)];
            double lh = raw_ll[static_cast<size_t>(r * K + h)];
            if (lh > l0 + 0.5) {
                ++n_pref;
                if (!wreads[static_cast<size_t>(r)].has_soft_clip) ++n_clean_pref;
                if (wreads[static_cast<size_t>(r)].is_rev) ++pr; else ++pf;
            }
        }
        // Reject artifactual multi-SNP soft-clip / low-AF chimeric haplotypes
        int n_snps = 0;
        for (const auto& e : hap_edits[static_cast<size_t>(h)]) {
            if (e.ref.size() == 1 && e.alt.size() == 1) ++n_snps;
        }
        if (plat == Platform::ILLUMINA && n_snps >= 3 && n_clean_pref < 2) continue;
        if (plat == Platform::ILLUMINA && n_snps >= 3 && n_pref <= 2 && n_pref * 4 <= nr) continue;
        if (plat == Platform::ILLUMINA && n_snps >= 4 && (pf == 0 || pr == 0)) continue;
        if (n_pref >= 2 || (nr <= 8 && n_pref >= 1)) {
            hap_alive[static_cast<size_t>(h)] = 1;
        }
    }

    // 2. Collect all edits across surviving haplotypes and cluster overlapping intervals into disjoint sites
    struct EditSpan {
        int32_t beg;
        int32_t end;
    };
    std::vector<EditSpan> spans;
    for (int h = 1; h < K; ++h) {
        if (!hap_alive[static_cast<size_t>(h)]) continue;
        for (const auto& e : hap_edits[static_cast<size_t>(h)]) {
            spans.push_back({e.pos0, e.pos0 + static_cast<int32_t>(e.ref.size())});
        }
    }
    if (spans.empty()) return;

    std::sort(spans.begin(), spans.end(), [](const EditSpan& a, const EditSpan& b) {
        if (a.beg != b.beg) return a.beg < b.beg;
        return a.end < b.end;
    });

    std::vector<EditSpan> site_clusters;
    for (const auto& sp : spans) {
        if (!site_clusters.empty() && sp.beg < site_clusters.back().end) {
            site_clusters.back().end = std::max(site_clusters.back().end, sp.end);
        } else {
            site_clusters.push_back(sp);
        }
    }

    const bool use_phasing = (plat == Platform::PACBIO || plat == Platform::ONT);
    const double eta = (plat == Platform::ONT) ? 0.025 : 0.015;
    const double log_1m_eta = std::log(1.0 - eta);
    const double log_eta = std::log(eta);
    const double log_half = std::log(0.5);

    // 3. Independently marginalize & genotype each candidate site cluster!
    for (const auto& sc : site_clusters) {
        int32_t c_start = sc.beg;
        int32_t c_end = sc.end;
        if (c_end <= chunk_beg || c_start >= chunk_end) continue;

        std::string ref_al = ref.seq.substr(static_cast<size_t>(c_start), static_cast<size_t>(c_end - c_start));

        // Map every alive haplotype h to its allele string inside [c_start, c_end)
        std::vector<std::string> alleles;
        std::unordered_map<std::string, int> al_idx;
        alleles.push_back(ref_al);
        al_idx.emplace(ref_al, 0);

        std::vector<int> hap_to_al(static_cast<size_t>(K), -1);
        hap_to_al[0] = 0;

        for (int h = 1; h < K; ++h) {
            if (!hap_alive[static_cast<size_t>(h)]) continue;
            std::vector<RawEdit> local_ev;
            for (const auto& e : hap_edits[static_cast<size_t>(h)]) {
                int32_t e_end = e.pos0 + static_cast<int32_t>(e.ref.size());
                if (e.pos0 >= c_start && e_end <= c_end) {
                    local_ev.push_back(e);
                }
            }
            std::string al = apply_edits_slice(ref.seq, c_start, c_end, local_ev);
            auto [it, ins] = al_idx.emplace(al, static_cast<int>(alleles.size()));
            if (ins) alleles.push_back(al);
            hap_to_al[static_cast<size_t>(h)] = it->second;
        }

        const int A = static_cast<int>(alleles.size());
        if (A < 2) continue;

        // Determine site repeat tract so we know which reads actually cover the site
        bool has_indel_cand = false;
        for (int a = 1; a < A; ++a) if (alleles[static_cast<size_t>(a)].size() != ref_al.size()) has_indel_cand = true;
        int32_t req_start = c_start;
        int32_t req_end = c_end;
        if (has_indel_cand) {
            RepeatInfo ri = ref.repeat_at(c_start);
            if (ri.run_len >= 4) {
                req_start = std::min(req_start, ri.start);
                req_end = std::max(req_end, ri.end);
            }
        }

        // Select reads covering [c_start, c_end) and compute marginalized allele log-likelihoods!
        std::vector<int> cov_r;
        cov_r.reserve(static_cast<size_t>(nr));
        for (int r = 0; r < nr; ++r) {
            const auto& wr = wreads[static_cast<size_t>(r)];
            // Must overlap the site itself (for short reads, exclude distant reads in same window!)
            if (wr.ref_end <= c_start || wr.ref_beg >= c_end) {
                // Allow soft-clipped reads whose clip breakpoint sits right at the site
                if (!(wr.has_soft_clip && wr.ref_beg <= c_end + 8 && wr.ref_end >= c_start - 8)) {
                    continue;
                }
            }
            cov_r.push_back(r);
        }
        if (cov_r.size() < 2) continue;

        const int nc = static_cast<int>(cov_r.size());
        std::vector<double> eff_al(static_cast<size_t>(nc * A), -1e18);
        std::vector<double> raw_al_mat(static_cast<size_t>(nc * A), -1e18);

        for (int ci = 0; ci < nc; ++ci) {
            int r = cov_r[static_cast<size_t>(ci)];
            const auto& wr = wreads[static_cast<size_t>(r)];
            double best_a = -1e18;
            for (int a = 0; a < A; ++a) {
                double mll = -1e18;
                for (int h = 0; h < K; ++h) {
                    if (hap_to_al[static_cast<size_t>(h)] == a) {
                        double v = raw_ll[static_cast<size_t>(r * K + h)];
                        if (v > mll) mll = v;
                    }
                }
                raw_al_mat[static_cast<size_t>(ci * A + a)] = mll;
                if (mll > best_a) best_a = mll;
            }
            // MAPQ + Contamination/Outlier Floor Mixture!
            // Cap MAPQ damping gently at 0.06 (MQ>=3) / 0.12 (MQ 1..2) so true variants inside
            // segmental duplications (where both REF & ALT have MQ 3..15) retain full recall,
            // while FRD crushes foreign low-MQ ALT reads colliding with MQ=60 REF reads!
            double c_floor;
            if (plat == Platform::ILLUMINA) {
                if (has_indel_cand) {
                    // PCR-free Illumina non-repeat indel error rate is ~Q45 (Pair-HMM handles repeat slippage directly)
                    c_floor = (wr.mapq >= 55) ? 0.00005 : 0.005;
                } else {
                    c_floor = (wr.mapq >= 55) ? 0.0004 : 0.006;
                }
            } else if (plat == Platform::PACBIO) {
                c_floor = 0.001;
            } else {
                c_floor = 0.006;
            }
            double m = std::pow(10.0, -0.1 * std::min<int>(wr.mapq, 60));
            double m_cap = (wr.mapq >= 3) ? 0.06 : 0.12;
            double m_eff = std::clamp(std::max(std::min(m, m_cap), c_floor), c_floor, m_cap);
            double log_1m = std::log(1.0 - m_eff);
            double log_m = std::log(m_eff);
            for (int a = 0; a < A; ++a) {
                eff_al[static_cast<size_t>(ci * A + a)] = log_add_exp(
                    log_1m + raw_al_mat[static_cast<size_t>(ci * A + a)],
                    log_m + best_a
                );
            }
        }

        // Precompute allele priors
        std::vector<double> a_priors(static_cast<size_t>(A), 0.0);
        for (int a = 1; a < A; ++a) {
            a_priors[static_cast<size_t>(a)] = allele_log_prior(ref, c_start, ref_al, alleles[static_cast<size_t>(a)]);
        }

        // Compute mean MAPQ across covering reads to calibrate hom-alt contamination/slippage floor
        double site_mq_sum = 0.0;
        for (int ci = 0; ci < nc; ++ci) site_mq_sum += wreads[static_cast<size_t>(cov_r[static_cast<size_t>(ci)])].mapq;
        double site_mean_mq = site_mq_sum / std::max(1, nc);

        // Diploid genotype posteriors over unordered pairs (u <= v)
        RepeatInfo site_ri = ref.repeat_at(c_start);
        double alpha_hom;
        if (plat == Platform::ILLUMINA) {
            alpha_hom = (site_mean_mq < 50.0) ? 0.015 : 0.004;
        } else if (plat == Platform::PACBIO) {
            alpha_hom = 0.005;
        } else {
            alpha_hom = 0.012;
        }
        if (has_indel_cand) {
            if (site_ri.period == 1 && site_ri.run_len >= 15)      alpha_hom = std::max(alpha_hom, 0.045);
            else if (site_ri.period == 1 && site_ri.run_len >= 10) alpha_hom = std::max(alpha_hom, (plat == Platform::ONT) ? 0.035 : 0.025);
            else if (site_ri.run_len >= 16)                        alpha_hom = std::max(alpha_hom, (plat == Platform::ONT) ? 0.030 : 0.020);
        }
        const double log_1m_ah = std::log(1.0 - alpha_hom);
        const double log_ah = std::log(alpha_hom);

        auto pair_ll = [&](int hp1_a, int hp2_a) -> double {
            double gl = 0.0;
            if (hp1_a == hp2_a) {
                if (hp1_a == 0) {
                    for (int ci = 0; ci < nc; ++ci) {
                        int r = cov_r[static_cast<size_t>(ci)];
                        gl += wreads[static_cast<size_t>(r)].weight * eff_al[static_cast<size_t>(ci * A + 0)];
                    }
                } else {
                    for (int ci = 0; ci < nc; ++ci) {
                        int r = cov_r[static_cast<size_t>(ci)];
                        double la = eff_al[static_cast<size_t>(ci * A + hp1_a)];
                        double l0 = eff_al[static_cast<size_t>(ci * A + 0)];
                        gl += wreads[static_cast<size_t>(r)].weight * log_add_exp(log_1m_ah + la, log_ah + l0);
                    }
                }
                return gl;
            }
            for (int ci = 0; ci < nc; ++ci) {
                int r = cov_r[static_cast<size_t>(ci)];
                const auto& wr = wreads[static_cast<size_t>(r)];
                double l1 = eff_al[static_cast<size_t>(ci * A + hp1_a)];
                double l2 = eff_al[static_cast<size_t>(ci * A + hp2_a)];
                double lmix;
                if (use_phasing && wr.hp == 1)      lmix = log_add_exp(log_1m_eta + l1, log_eta + l2);
                else if (use_phasing && wr.hp == 2) lmix = log_add_exp(log_1m_eta + l2, log_eta + l1);
                else                                lmix = log_add_exp(l1, l2) + log_half;
                gl += wr.weight * lmix;
            }
            return gl;
        };

        double best_post = -1e18, second_post = -1e18;
        int best_u = 0, best_v = 0;
        double post_00 = -1e18;

        for (int u = 0; u < A; ++u) {
            for (int v = u; v < A; ++v) {
                double gl;
                if (!use_phasing || u == v) {
                    gl = pair_ll(u, v);
                } else {
                    gl = log_add_exp(pair_ll(u, v), pair_ll(v, u)) + log_half;
                }
                double pr = 0.0;
                if (u == 0 && v == 0) {
                    pr = 0.0;
                    post_00 = gl;
                } else if (u == 0) {
                    pr = a_priors[static_cast<size_t>(v)];
                } else if (u == v) {
                    pr = a_priors[static_cast<size_t>(u)] - std::log(2.0);
                } else {
                    pr = a_priors[static_cast<size_t>(u)] + a_priors[static_cast<size_t>(v)] + std::log(2.0);
                    // Compound het indels in same repeat tract are biologically common
                    if (site_ri.run_len >= 5 &&
                        alleles[static_cast<size_t>(u)].size() != ref_al.size() &&
                        alleles[static_cast<size_t>(v)].size() != ref_al.size()) {
                        pr += std::log(3.0);
                    }
                }
                double post = gl + pr;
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

        if (best_u == 0 && best_v == 0) continue;

        double qual = 10.0 * (best_post - post_00) / std::log(10.0);
        double gq = 10.0 * (best_post - second_post) / std::log(10.0);
        // Note: qual is post-prior (already includes -30 Phred prior), so QUAL=4 => P(variant|D) > 71.5%
        double min_qual = (plat == Platform::ONT) ? 9.0 : ((plat == Platform::PACBIO) ? 6.0 : 4.0);
        if (qual < min_qual) continue;

        // Trim minimal alleles ONLY across the called alleles (REF, alt1[, alt2])
        int32_t emit_pos0 = c_start;
        std::string emit_ref = ref_al;
        std::string al1 = alleles[static_cast<size_t>((best_u > 0) ? best_u : best_v)];
        std::string al2 = (best_u > 0 && best_v > best_u) ? alleles[static_cast<size_t>(best_v)] : al1;
        bool is_multiallelic = (best_u > 0 && best_v > best_u);

        if (is_multiallelic) {
            while (emit_ref.size() > 1 && al1.size() > 1 && al2.size() > 1 &&
                   emit_ref.back() == al1.back() && emit_ref.back() == al2.back()) {
                emit_ref.pop_back(); al1.pop_back(); al2.pop_back();
            }
            while (emit_ref.size() > 1 && al1.size() > 1 && al2.size() > 1 &&
                   emit_ref.front() == al1.front() && emit_ref.front() == al2.front()) {
                emit_ref.erase(emit_ref.begin()); al1.erase(al1.begin()); al2.erase(al2.begin());
                ++emit_pos0;
            }
        } else {
            RawEdit ev{emit_pos0, emit_ref, al1};
            normalize_edit(ev, ref.seq);
            emit_pos0 = ev.pos0;
            emit_ref = std::move(ev.ref);
            al1 = std::move(ev.alt);
        }

        if (emit_pos0 < chunk_beg || emit_pos0 >= chunk_end) continue;
        if (emit_ref.empty() || al1.empty() || al1 == emit_ref) continue;

        bool is_indel = (al1.size() != emit_ref.size()) || (is_multiallelic && al2.size() != emit_ref.size());
        bool is_pure_snp = (!is_indel && emit_ref.size() == 1);

        // Compute exact site-specific read support, strand bias, MAPQ, BQD, and FRD diagnostics!
        int ad_ref = 0, ad_a1 = 0, ad_a2 = 0;
        int ref_f = 0, ref_r = 0, alt_f = 0, alt_r = 0;
        int hq_alt_f = 0, hq_alt_r = 0;
        int alt_clean_reads = 0; // non-soft-clipped supporting reads
        double mq_ref_sum = 0.0, mq_alt_sum = 0.0, amx_alt_sum = 0.0;
        double bq_ref_sum = 0.0, bq_alt_sum = 0.0;
        int bq_ref_n = 0, bq_alt_n = 0;
        int a1_idx = (best_u > 0) ? best_u : best_v;
        int a2_idx = is_multiallelic ? best_v : a1_idx;

        for (int ci = 0; ci < nc; ++ci) {
            int r = cov_r[static_cast<size_t>(ci)];
            const auto& wr = wreads[static_cast<size_t>(r)];
            double l0 = raw_al_mat[static_cast<size_t>(ci * A + 0)];
            double l1 = raw_al_mat[static_cast<size_t>(ci * A + a1_idx)];
            double l2 = raw_al_mat[static_cast<size_t>(ci * A + a2_idx)];
            double best_alt_l = is_multiallelic ? std::max(l1, l2) : l1;

            int exact_bq = -1;
            bool strand_is_rev = wr.is_rev;
            if (is_pure_snp && orig_batch && wr_ridx && (*wr_ridx)[static_cast<size_t>(r)] >= 0) {
                char dummy = 'N';
                exact_bq = lookup_read_bq_at(*orig_batch, (*wr_ridx)[static_cast<size_t>(r)], emit_pos0, dummy);
            }
            if (is_pure_snp && exact_bq < 0 && !wr.has_soft_clip &&
                emit_pos0 >= wr.ref_beg && emit_pos0 < wr.ref_end) {
                int off = emit_pos0 - wr.ref_beg;
                if (off >= 0 && off < static_cast<int>(wr.qual.size())) exact_bq = wr.qual[static_cast<size_t>(off)];
            }

            if (best_alt_l > l0 + 0.5) {
                if (!is_multiallelic || l1 >= l2) ++ad_a1; else ++ad_a2;
                if (strand_is_rev) ++alt_r; else ++alt_f;
                if (!wr.has_soft_clip) ++alt_clean_reads;
                mq_alt_sum += wr.mapq;
                amx_alt_sum += wr.as_minus_xs;
                if (exact_bq >= 0) {
                    bq_alt_sum += exact_bq; ++bq_alt_n;
                    if (exact_bq >= 20) { if (strand_is_rev) ++hq_alt_r; else ++hq_alt_f; }
                } else {
                    if (strand_is_rev) ++hq_alt_r; else ++hq_alt_f;
                }
            } else if (l0 > best_alt_l + 0.5) {
                ++ad_ref;
                if (strand_is_rev) ++ref_r; else ++ref_f;
                mq_ref_sum += wr.mapq;
                if (exact_bq >= 0) { bq_ref_sum += exact_bq; ++bq_ref_n; }
            }
        }

        int alt_tot = alt_f + alt_r;
        int informative_dp = ad_ref + alt_tot;
        double fs = fisher_strand_phred(ref_f, ref_r, alt_f, alt_r);
        double sor = compute_sor(ref_f, ref_r, alt_f, alt_r);
        double mean_mq_ref = (ad_ref > 0) ? (mq_ref_sum / ad_ref) : 60.0;
        double mean_mq_alt = (alt_tot > 0) ? (mq_alt_sum / alt_tot) : 0.0;
        double mean_amx_alt = (alt_tot > 0) ? (amx_alt_sum / alt_tot) : 100.0;
        double mean_bq_ref = (bq_ref_n > 0) ? (bq_ref_sum / bq_ref_n) : 35.0;
        double mean_bq_alt = (bq_alt_n > 0) ? (bq_alt_sum / bq_alt_n) : 35.0;

        // Require >= 2 supporting alt reads unless very low depth (<= 4)
        if (alt_tot < 2 && nc >= 5) continue;
        // Never emit a pure SNP supported ONLY by soft-clipped reads!
        if (is_pure_snp && alt_clean_reads < 2 && nc >= 5) continue;

        if (plat == Platform::ILLUMINA) {
            // 1. Foreign Read Detection (FRD)
            if (ad_ref >= 4 && mean_mq_ref >= 45.0 && mean_mq_alt <= 18.0 && mean_amx_alt < 12.0) continue;
            if (ad_ref >= 5 && mean_mq_ref >= 50.0 && mean_mq_alt <= 12.0) continue;
            // 2. Base Quality Dropout (BQD) + high-BQ strand confirmation (kills NovaSeq CCCT & poly-G stall FPs!)
            if (is_pure_snp && alt_tot >= 3 && (hq_alt_f == 0 || hq_alt_r == 0)) {
                int opp_ref = (hq_alt_f == 0) ? ref_f : ref_r;
                if (opp_ref >= 5 && mean_bq_alt < 26.5) continue;
                if (opp_ref >= 8 && mean_bq_alt < 31.0 && fs > 14.0 && sor > 2.4) continue;
                if (alt_tot >= 5 && opp_ref >= 10 && fs > 25.0 && sor > 3.2) continue;
            }
            if (is_pure_snp && bq_alt_n >= 3 && mean_bq_alt < 19.5 && (mean_bq_ref >= 24.0 || mean_bq_ref - mean_bq_alt >= 6.0) && qual < 180.0) continue;
            // 3. Severe strand bias for indels/complex
            if (alt_tot >= 6 && (alt_f == 0 || alt_r == 0) && fs > 45.0 && sor > 4.5 && qual < 80.0) continue;
            // 4. Long homopolymer indel QUAL floor (depth-aware so 10x homopolymer indels retain recall)
            if (is_indel && informative_dp >= 20) {
                RepeatInfo ri = ref.repeat_at(emit_pos0);
                if (ri.period == 1 && ri.run_len >= 12 && qual < 10.0) continue;
                else if (ri.run_len >= 18 && qual < 8.0) continue;
            }
            // 5. Reject ultra-low AF noise on high-depth clean sites
            if (is_pure_snp && informative_dp >= 18 && static_cast<double>(alt_tot) / informative_dp < 0.12 && qual < 35.0) continue;
        } else if (plat == Platform::ONT) {
            if (alt_tot >= 4 && (alt_f == 0 || alt_r == 0) && ref_f >= 3 && ref_r >= 3) continue;
            if (fs > 22.0 && sor > 2.8 && qual < 140.0) continue;
            if (fs > 45.0 && sor > 4.0) continue;
            if (ad_ref >= 4 && mean_mq_ref >= 45.0 && mean_mq_alt <= 15.0) continue;
            if (is_indel) {
                RepeatInfo ri = ref.repeat_at(emit_pos0);
                if (ri.period == 1 && ri.run_len >= 9 && qual < 16.0) continue;
                if (ri.period == 1 && ri.run_len >= 6 && qual < 11.0) continue;
            }
        } else { // PACBIO HiFi
            if (alt_tot >= 5 && (alt_f == 0 || alt_r == 0) && fs > 40.0 && sor > 4.0) continue;
            if (ad_ref >= 4 && mean_mq_ref >= 45.0 && mean_mq_alt <= 15.0) continue;
        }

        VcfRecord rec;
        rec.pos = emit_pos0 + 1;
        rec.ref = std::move(emit_ref);
        rec.qual = std::min(999.0, qual);
        rec.filter = "PASS";
        rec.gq = std::clamp<int>(static_cast<int>(std::round(gq)), 0, 99);
        rec.dp = nc;
        rec.ad.push_back(ad_ref);
        if (is_multiallelic) {
            rec.alts.push_back(std::move(al1));
            rec.alts.push_back(std::move(al2));
            rec.gt1 = 1; rec.gt2 = 2;
            rec.ad.push_back(ad_a1);
            rec.ad.push_back(ad_a2);
        } else {
            rec.alts.push_back(std::move(al1));
            rec.gt1 = (best_u == 0) ? 0 : 1;
            rec.gt2 = 1;
            rec.ad.push_back(alt_tot);
        }
        out_records.push_back(std::move(rec));
    }
}

} // namespace helix
