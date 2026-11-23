#pragma once
#include "types.hpp"
#include "fasta.hpp"

#include <cmath>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include <limits>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

namespace helix {

struct PhredTables {
    double err_prob[100];
    double match_prob[100];
    double mismatch_prob[100];

    PhredTables() {
        for (int q = 0; q < 100; ++q) {
            double e = std::pow(10.0, -0.1 * q);
            if (e > 0.75) e = 0.75;
            err_prob[q] = e;
            match_prob[q] = 1.0 - e;
            mismatch_prob[q] = e / 3.0;
        }
    }
};

inline const PhredTables& phred_tables() {
    static const PhredTables tbl;
    return tbl;
}

struct HapProfile {
    std::string seq;
    std::vector<double> alpha_mm; // M -> M
    std::vector<double> alpha_mi; // M -> I (read insertion)
    std::vector<double> alpha_md; // M -> D (read deletion)
    std::vector<double> alpha_ii; // I -> I
    std::vector<double> alpha_im; // I -> M
    std::vector<double> alpha_dd; // D -> D
    std::vector<double> alpha_dm; // D -> M

    // Reversed contiguous arrays for AVX2 anti-diagonal Pair-HMM:
    // rev_seq[n - j] = seq[j - 1] (for j = 1..n), padded by 8 on both ends for safe unaligned AVX2 loads.
    static constexpr int PAD = 8;
    std::vector<uint8_t> rev_seq_pad;
    std::vector<double> rev_a_mm_pad;
    std::vector<double> rev_a_mi_pad;
    std::vector<double> rev_a_md_pad;
    std::vector<double> rev_a_ii_pad;
    std::vector<double> rev_a_im_pad;
    std::vector<double> rev_a_dd_pad;
    std::vector<double> rev_a_dm_pad;

    void build(const std::string& hseq, Platform platform) {
        seq = hseq;
        int n = static_cast<int>(seq.size());
        alpha_mm.resize(n + 1);
        alpha_mi.resize(n + 1);
        alpha_md.resize(n + 1);
        alpha_ii.resize(n + 1);
        alpha_im.resize(n + 1);
        alpha_dd.resize(n + 1);
        alpha_dm.resize(n + 1);

        // Precompute homopolymer run length at every position in O(n)
        std::vector<int> hp_len(n, 1);
        for (int i = 0; i < n; ) {
            int j = i + 1;
            while (j < n && seq[j] == seq[i]) ++j;
            int len = j - i;
            for (int k = i; k < j; ++k) hp_len[k] = len;
            i = j;
        }
        // Precompute STR (period 2..4) length at every position
        std::vector<int> str_len(n, 0);
        for (int period = 2; period <= 4; ++period) {
            for (int i = 0; i + 2 * period <= n; ++i) {
                bool match = true;
                for (int d = 0; d < period; ++d) {
                    if (seq[i + d] != seq[i + period + d]) { match = false; break; }
                }
                if (!match) continue;
                int j = i + 2 * period;
                while (j < n && seq[j] == seq[i + ((j - i) % period)]) ++j;
                int rlen = j - i;
                if (rlen >= 8) {
                    for (int k = i; k < j; ++k) {
                        if (rlen > str_len[k]) str_len[k] = rlen;
                    }
                }
                i = j - period;
            }
        }

        for (int j = 0; j <= n; ++j) {
            int idx = (j > 0) ? (j - 1) : 0;
            int hp = (n > 0) ? hp_len[idx] : 1;
            int sl = (n > 0) ? str_len[idx] : 0;
            if (j < n) {
                hp = std::max(hp, hp_len[j]);
                sl = std::max(sl, str_len[j]);
            }

            // Divide total repeat-tract indel error probability by repeat length L to account
            // for the L-fold forward-HMM path multiplicity inside homopolymers and STRs!
            double p_mi = 3.16e-5, p_md = 3.16e-5, p_ext = 0.10;
            if (platform == Platform::ILLUMINA) {
                p_mi = 3.16e-5; // Q45 non-repeat PCR-free
                p_md = 3.16e-5;
                p_ext = 0.10;   // Q10
                if (hp >= 13)      { p_mi = 0.009 / hp; p_md = 0.009 / hp; p_ext = 0.15; }
                else if (hp >= 10) { p_mi = 0.0035/ hp; p_md = 0.0035/ hp; p_ext = 0.13; }
                else if (hp >= 7)  { p_mi = 0.0012/ hp; p_md = 0.0012/ hp; p_ext = 0.11; }
                else if (hp >= 5)  { p_mi = 4e-4  / hp; p_md = 4e-4  / hp; p_ext = 0.10; }
                else if (hp >= 3)  { p_mi = 1.2e-4/ hp; p_md = 1.2e-4/ hp; p_ext = 0.10; }
                if (sl >= 20)      { double ps = 0.008 / sl; p_mi = std::max(p_mi, ps); p_md = std::max(p_md, ps); p_ext = std::max(p_ext, 0.16); }
                else if (sl >= 12) { double ps = 0.003 / sl; p_mi = std::max(p_mi, ps); p_md = std::max(p_md, ps); p_ext = std::max(p_ext, 0.14); }
                else if (sl >= 8)  { double ps = 8e-4  / sl; p_mi = std::max(p_mi, ps); p_md = std::max(p_md, ps); p_ext = std::max(p_ext, 0.12); }
            } else if (platform == Platform::PACBIO) {
                p_mi = 5.0e-4; // Q33
                p_md = 5.0e-4;
                p_ext = 0.10;
                if (hp >= 11)      { p_mi = 0.030 / hp; p_md = 0.030 / hp; p_ext = 0.15; }
                else if (hp >= 7)  { p_mi = 0.014 / hp; p_md = 0.014 / hp; p_ext = 0.13; }
                else if (hp >= 4)  { p_mi = 0.004 / hp; p_md = 0.004 / hp; p_ext = 0.11; }
                if (sl >= 16)      { double ps = 0.012 / sl; p_mi = std::max(p_mi, ps); p_md = std::max(p_md, ps); p_ext = std::max(p_ext, 0.15); }
            } else { // ONT R10.4.1
                p_mi = 0.003;
                p_md = 0.005;
                p_ext = 0.14;
                if (hp >= 10)      { p_mi = 0.055 / hp; p_md = 0.110 / hp; p_ext = 0.22; }
                else if (hp >= 7)  { p_mi = 0.038 / hp; p_md = 0.075 / hp; p_ext = 0.20; }
                else if (hp >= 5)  { p_mi = 0.022 / hp; p_md = 0.045 / hp; p_ext = 0.18; }
                else if (hp >= 3)  { p_mi = 0.010 / hp; p_md = 0.020 / hp; p_ext = 0.16; }
                if (sl >= 12)      { p_mi = std::max(p_mi, 0.035 / sl); p_md = std::max(p_md, 0.055 / sl); p_ext = std::max(p_ext, 0.20); }
            }

            p_mi = std::clamp(p_mi, 1e-6, 0.05);
            p_md = std::clamp(p_md, 1e-6, 0.05);
            double p_mm = std::max(1e-6, 1.0 - p_mi - p_md);

            alpha_mi[j] = p_mi;
            alpha_md[j] = p_md;
            alpha_mm[j] = p_mm;
            alpha_ii[j] = p_ext;
            alpha_im[j] = 1.0 - p_ext;
            alpha_dd[j] = p_ext;
            alpha_dm[j] = 1.0 - p_ext;
        }

        // Populate reversed padded arrays for AVX2 anti-diagonal Pair-HMM:
        // Slot PAD + (n - j) holds j's value (for j = 0..n).
        // Slot PAD + (n - j) of rev_seq_pad holds seq[j - 1] (for j = 1..n).
        size_t psz = static_cast<size_t>(n + 1 + 2 * PAD);
        rev_seq_pad.assign(psz, 0);
        rev_a_mm_pad.assign(psz, 0.0);
        rev_a_mi_pad.assign(psz, 0.0);
        rev_a_md_pad.assign(psz, 0.0);
        rev_a_ii_pad.assign(psz, 0.0);
        rev_a_im_pad.assign(psz, 0.0);
        rev_a_dd_pad.assign(psz, 0.0);
        rev_a_dm_pad.assign(psz, 0.0);

        for (int j = 0; j <= n; ++j) {
            size_t slot = static_cast<size_t>(PAD + n - j);
            if (j >= 1) rev_seq_pad[slot] = static_cast<uint8_t>(seq[j - 1]);
            rev_a_mm_pad[slot] = alpha_mm[j];
            rev_a_mi_pad[slot] = alpha_mi[j];
            rev_a_md_pad[slot] = alpha_md[j];
            rev_a_ii_pad[slot] = alpha_ii[j];
            rev_a_im_pad[slot] = alpha_im[j];
            rev_a_dd_pad[slot] = alpha_dd[j];
            rev_a_dm_pad[slot] = alpha_dm[j];
        }
    }
};

struct PairHMMWorkspace {
    // Rolling buffers for 3 consecutive anti-diagonals (d-2, d-1, d), each indexed by i in [0..m+PAD]
    std::vector<double> M0, I0, D0;
    std::vector<double> M1, I1, D1;
    std::vector<double> M2, I2, D2;
    // Per-read precomputed match/mismatch/base arrays (indexed by i in [1..m])
    std::vector<double> r_pm, r_px;
    std::vector<uint8_t> r_base;
    // Scalar fallback buffers for ultra-long reads (> 450 bp)
    std::vector<double> m_prev, i_prev, d_prev, m_curr, i_curr, d_curr;

    static inline int floor_div2(int x) { return (x >= 0) ? (x >> 1) : -(((-x) + 1) >> 1); }
    static inline int ceil_div2(int x)  { return (x >= 0) ? ((x + 1) >> 1) : -((-x) >> 1); }

    // Scalar rescaled fallback (used only if rlen > 450 to guarantee zero underflow for arbitrary lengths)
    double compute_scalar_rescaled(
        const char* rseq, const uint8_t* rqual, int rlen,
        const HapProfile& hap, Platform platform,
        int expected_j0, int band_half
    ) {
        int n = static_cast<int>(hap.seq.size());
        size_t sz = static_cast<size_t>(n + 1);
        if (m_prev.size() < sz) {
            m_prev.resize(sz); i_prev.resize(sz); d_prev.resize(sz);
            m_curr.resize(sz); i_curr.resize(sz); d_curr.resize(sz);
        }
        const auto& pt = phred_tables();
        int max_q = (platform == Platform::ILLUMINA) ? 42 : ((platform == Platform::PACBIO) ? 35 : 28);
        int min_q = (platform == Platform::ILLUMINA) ? 6 : 5;
        bool use_band = (expected_j0 >= 0 && band_half > 0 && (2 * band_half + 16) < n);
        const char* h = hap.seq.data();
        const double* a_mm = hap.alpha_mm.data();
        const double* a_mi = hap.alpha_mi.data();
        const double* a_md = hap.alpha_md.data();
        const double* a_ii = hap.alpha_ii.data();
        const double* a_im = hap.alpha_im.data();
        const double* a_dd = hap.alpha_dd.data();
        const double* a_dm = hap.alpha_dm.data();

        int j_lo_prev = use_band ? std::max(1, expected_j0 + 1 - band_half) : 1;
        int j_hi_prev = use_band ? std::min(n, expected_j0 + 1 + band_half) : n;
        double log_scale = 0.0;
        {
            char rb = rseq[0];
            int q = std::clamp<int>(rqual[0], min_q, max_q);
            double pm = pt.match_prob[q], px = pt.mismatch_prob[q];
            bool is_n = (rb == 'N');
            m_prev[j_lo_prev - 1] = i_prev[j_lo_prev - 1] = d_prev[j_lo_prev - 1] = 0.0;
            for (int j = j_lo_prev; j <= j_hi_prev; ++j) {
                m_prev[j] = is_n ? 0.25 : ((rb == h[j - 1]) ? pm : px);
                i_prev[j] = d_prev[j] = 0.0;
            }
            if (j_hi_prev < n) m_prev[j_hi_prev + 1] = i_prev[j_hi_prev + 1] = d_prev[j_hi_prev + 1] = 0.0;
        }
        for (int i = 2; i <= rlen; ++i) {
            int j_lo = use_band ? std::max(1, expected_j0 + i - band_half) : 1;
            int j_hi = use_band ? std::min(n, expected_j0 + i + band_half) : n;
            if (j_lo > j_hi) return -1e9;
            if (j_lo - 1 < j_lo_prev) m_prev[j_lo - 1] = i_prev[j_lo - 1] = d_prev[j_lo - 1] = 0.0;
            if (j_hi > j_hi_prev) {
                for (int z = std::max(j_lo - 1, j_hi_prev + 1); z <= j_hi; ++z)
                    m_prev[z] = i_prev[z] = d_prev[z] = 0.0;
            }
            char rb = rseq[i - 1];
            int q = std::clamp<int>(rqual[i - 1], min_q, max_q);
            double pm = pt.match_prob[q], px = pt.mismatch_prob[q];
            bool is_n = (rb == 'N');
            m_curr[j_lo - 1] = i_curr[j_lo - 1] = d_curr[j_lo - 1] = 0.0;
            double row_max = 0.0;
            for (int j = j_lo; j <= j_hi; ++j) {
                double emit = is_n ? 0.25 : ((rb == h[j - 1]) ? pm : px);
                double mv = emit * (a_mm[j - 1] * m_prev[j - 1] + a_im[j - 1] * i_prev[j - 1] + a_dm[j - 1] * d_prev[j - 1]);
                double iv = a_mi[j] * m_prev[j] + a_ii[j] * i_prev[j];
                double dv = a_md[j - 1] * m_curr[j - 1] + a_dd[j - 1] * d_curr[j - 1];
                m_curr[j] = mv; i_curr[j] = iv; d_curr[j] = dv;
                if (mv > row_max) row_max = mv;
            }
            if (row_max > 0.0 && (row_max < 1e-80 || row_max > 1e80)) {
                double inv = 1.0 / row_max;
                log_scale += std::log(row_max);
                for (int j = j_lo; j <= j_hi; ++j) { m_curr[j] *= inv; i_curr[j] *= inv; d_curr[j] *= inv; }
            }
            std::swap(m_prev, m_curr); std::swap(i_prev, i_curr); std::swap(d_prev, d_curr);
            j_lo_prev = j_lo; j_hi_prev = j_hi;
        }
        double total = 0.0;
        for (int j = j_lo_prev; j <= j_hi_prev; ++j) total += m_prev[j] + i_prev[j];
        return (total > 0.0) ? (std::log(total) + log_scale) : -1e9;
    }

    // Exact AVX2 4-wide double Anti-Diagonal Pair-HMM (zero loop-carried dependency, zero rescaling branches!)
    double compute_log_likelihood(
        const char* rseq, const uint8_t* rqual, int rlen,
        const HapProfile& hap, Platform platform,
        int expected_j0 = -1, int band_half = -1
    ) {
        int n = static_cast<int>(hap.seq.size());
        if (rlen == 0 || n == 0) return 0.0;
        if (rlen > 420) {
            return compute_scalar_rescaled(rseq, rqual, rlen, hap, platform, expected_j0, band_half);
        }

        const auto& pt = phred_tables();
        const int max_q = (platform == Platform::ILLUMINA) ? 42 : ((platform == Platform::PACBIO) ? 35 : 28);
        const int min_q = (platform == Platform::ILLUMINA) ? 6 : 5;
        const bool use_band = (expected_j0 >= 0 && band_half > 0 && (2 * band_half + 12) < n);

        const size_t rsz = static_cast<size_t>(rlen + 12);
        if (M0.size() < rsz) {
            M0.resize(rsz); I0.resize(rsz); D0.resize(rsz);
            M1.resize(rsz); I1.resize(rsz); D1.resize(rsz);
            M2.resize(rsz); I2.resize(rsz); D2.resize(rsz);
            r_pm.resize(rsz); r_px.resize(rsz); r_base.resize(rsz);
        }

        // Precompute per-read emission tables (slot i corresponds to read base rseq[i-1])
        for (int i = 1; i <= rlen; ++i) {
            uint8_t rb = static_cast<uint8_t>(rseq[i - 1]);
            int q = std::clamp<int>(rqual[i - 1], min_q, max_q);
            r_base[i] = rb;
            if (rb == 'N') {
                r_pm[i] = 0.25;
                r_px[i] = 0.25;
            } else {
                r_pm[i] = pt.match_prob[q];
                r_px[i] = pt.mismatch_prob[q];
            }
        }
        // Pad trailing read slots cleanly
        for (int i = rlen + 1; i < rlen + 8; ++i) {
            r_base[i] = 0; r_pm[i] = 0.0; r_px[i] = 0.0;
        }

        // Zero rolling diagonal buffers for indices 0..rlen+4
        const size_t zbytes = static_cast<size_t>(rlen + 5) * sizeof(double);
        std::memset(M0.data(), 0, zbytes);
        std::memset(I0.data(), 0, zbytes);
        std::memset(D0.data(), 0, zbytes);
        std::memset(M1.data(), 0, zbytes);
        std::memset(I1.data(), 0, zbytes);
        std::memset(D1.data(), 0, zbytes);
        std::memset(M2.data(), 0, zbytes);
        std::memset(I2.data(), 0, zbytes);
        std::memset(D2.data(), 0, zbytes);

        static constexpr double INIT_SCALE = 1e150;
        static const double LOG_INIT_SCALE = std::log(INIT_SCALE);

        double* m_d2 = M0.data(); double* i_d2 = I0.data(); double* d_d2 = D0.data();
        double* m_d1 = M1.data(); double* i_d1 = I1.data(); double* d_d1 = D1.data();
        double* m_d0 = M2.data(); double* i_d0 = I2.data(); double* d_d0 = D2.data();

        const uint8_t* rev_seq = hap.rev_seq_pad.data();
        const double* rev_mm = hap.rev_a_mm_pad.data();
        const double* rev_im = hap.rev_a_im_pad.data();
        const double* rev_dm = hap.rev_a_dm_pad.data();
        const double* rev_mi = hap.rev_a_mi_pad.data();
        const double* rev_ii = hap.rev_a_ii_pad.data();
        const double* rev_md = hap.rev_a_md_pad.data();
        const double* rev_dd = hap.rev_a_dd_pad.data();

        const uint8_t* rb_ptr = r_base.data();
        const double* pm_ptr = r_pm.data();
        const double* px_ptr = r_px.data();

        // Diagonal range d = i + j in [d_min .. d_max]
        int d_min = 2;
        int d_max = rlen + n;
        if (use_band) {
            d_min = std::max(2, expected_j0 + 2 - band_half);
            d_max = std::min(rlen + n, expected_j0 + 2 * rlen + band_half);
        }

        double total = 0.0;
        int prev_ilo1 = 1, prev_ihi1 = 0;

        for (int d = d_min; d <= d_max; ++d) {
            int i_lo = std::max(1, d - n);
            int i_hi = std::min(rlen, d - 1);
            if (use_band) {
                i_lo = std::max(i_lo, ceil_div2(d - expected_j0 - band_half));
                i_hi = std::min(i_hi, floor_div2(d - expected_j0 + band_half));
            }
            if (i_lo > i_hi) {
                // Zero stale cells from 2 diagonals ago before rotating
                if (prev_ilo1 <= prev_ihi1) {
                    int cl = std::max(0, prev_ilo1 - 1);
                    int ch = std::min(rlen + 1, prev_ihi1 + 1);
                    std::memset(m_d0 + cl, 0, static_cast<size_t>(ch - cl + 1) * sizeof(double));
                    std::memset(i_d0 + cl, 0, static_cast<size_t>(ch - cl + 1) * sizeof(double));
                    std::memset(d_d0 + cl, 0, static_cast<size_t>(ch - cl + 1) * sizeof(double));
                }
                double* tm = m_d2; double* ti = i_d2; double* td = d_d2;
                m_d2 = m_d1; i_d2 = i_d1; d_d2 = d_d1;
                m_d1 = m_d0; i_d1 = i_d0; d_d1 = d_d0;
                m_d0 = tm;   i_d0 = ti;   d_d0 = td;
                prev_ilo1 = 1; prev_ihi1 = 0;
                continue;
            }

            // Ensure boundary ghosts outside [i_lo..i_hi] in m_d0/i_d0/d_d0 are 0
            // (clear stale entries from d-3 that might sit right next to [i_lo..i_hi])
            m_d0[i_lo - 1] = 0.0; i_d0[i_lo - 1] = 0.0; d_d0[i_lo - 1] = 0.0;
            m_d0[i_hi + 1] = 0.0; i_d0[i_hi + 1] = 0.0; d_d0[i_hi + 1] = 0.0;
            if (i_lo - 2 >= 0) { m_d0[i_lo - 2] = 0.0; i_d0[i_lo - 2] = 0.0; d_d0[i_lo - 2] = 0.0; }
            if (i_hi + 2 <= rlen + 1) { m_d0[i_hi + 2] = 0.0; i_d0[i_hi + 2] = 0.0; d_d0[i_hi + 2] = 0.0; }

            // offset into rev_*_pad: slot = PAD + n - j = PAD + (n - d) + i
            const int base_off = HapProfile::PAD + n - d;

            int i = i_lo;
            if (i == 1) {
                // Row 1: semi-global start with constant INIT_SCALE
                uint8_t hb = rev_seq[base_off + 1];
                double emit = (rb_ptr[1] == hb) ? pm_ptr[1] : px_ptr[1];
                m_d0[1] = INIT_SCALE * emit;
                i_d0[1] = 0.0;
                d_d0[1] = 0.0;
                ++i;
            }

            const uint8_t* h_base = rev_seq + base_off;
            const double* p_mm = rev_mm + base_off + 1;
            const double* p_im = rev_im + base_off + 1;
            const double* p_dm = rev_dm + base_off + 1;
            const double* p_mi = rev_mi + base_off;
            const double* p_ii = rev_ii + base_off;
            const double* p_md = rev_md + base_off + 1;
            const double* p_dd = rev_dd + base_off + 1;

#if defined(__AVX2__)
            for (; i + 3 <= i_hi; i += 4) {
                // Compare 4 bytes rb_ptr[i..i+3] == h_base[i..i+3] -> 4-double blend mask
                uint32_t rb4, hb4;
                std::memcpy(&rb4, rb_ptr + i, 4);
                std::memcpy(&hb4, h_base + i, 4);
                __m128i v_rb = _mm_cvtsi32_si128(static_cast<int>(rb4));
                __m128i v_hb = _mm_cvtsi32_si128(static_cast<int>(hb4));
                __m128i eq8  = _mm_cmpeq_epi8(v_rb, v_hb);
                __m256i eq64 = _mm256_cvtepi8_epi64(eq8);
                __m256d mask = _mm256_castsi256_pd(eq64);

                __m256d v_pm = _mm256_loadu_pd(pm_ptr + i);
                __m256d v_px = _mm256_loadu_pd(px_ptr + i);
                __m256d emit = _mm256_blendv_pd(v_px, v_pm, mask);

                // M[i][j] = emit * (a_mm * M[i-1][j-1] + a_im * I[i-1][j-1] + a_dm * D[i-1][j-1])
                __m256d t_m = _mm256_mul_pd(_mm256_loadu_pd(p_mm + i), _mm256_loadu_pd(m_d2 + i - 1));
                t_m = _mm256_fmadd_pd(_mm256_loadu_pd(p_im + i), _mm256_loadu_pd(i_d2 + i - 1), t_m);
                t_m = _mm256_fmadd_pd(_mm256_loadu_pd(p_dm + i), _mm256_loadu_pd(d_d2 + i - 1), t_m);
                _mm256_storeu_pd(m_d0 + i, _mm256_mul_pd(emit, t_m));

                // I[i][j] = a_mi * M[i-1][j] + a_ii * I[i-1][j]
                __m256d t_i = _mm256_mul_pd(_mm256_loadu_pd(p_mi + i), _mm256_loadu_pd(m_d1 + i - 1));
                t_i = _mm256_fmadd_pd(_mm256_loadu_pd(p_ii + i), _mm256_loadu_pd(i_d1 + i - 1), t_i);
                _mm256_storeu_pd(i_d0 + i, t_i);

                // D[i][j] = a_md * M[i][j-1] + a_dd * D[i][j-1]
                __m256d t_d = _mm256_mul_pd(_mm256_loadu_pd(p_md + i), _mm256_loadu_pd(m_d1 + i));
                t_d = _mm256_fmadd_pd(_mm256_loadu_pd(p_dd + i), _mm256_loadu_pd(d_d1 + i), t_d);
                _mm256_storeu_pd(d_d0 + i, t_d);
            }
#endif
            for (; i <= i_hi; ++i) {
                double emit = (rb_ptr[i] == h_base[i]) ? pm_ptr[i] : px_ptr[i];
                m_d0[i] = emit * (p_mm[i] * m_d2[i - 1] + p_im[i] * i_d2[i - 1] + p_dm[i] * d_d2[i - 1]);
                i_d0[i] = p_mi[i] * m_d1[i - 1] + p_ii[i] * i_d1[i - 1];
                d_d0[i] = p_md[i] * m_d1[i]     + p_dd[i] * d_d1[i];
            }

            if (i_hi == rlen) {
                total += m_d0[rlen] + i_d0[rlen];
            }

            // Rotate rolling buffers: d2 <- d1, d1 <- d0, d0 <- old d2
            double* tm = m_d2; double* ti = i_d2; double* td = d_d2;
            m_d2 = m_d1; i_d2 = i_d1; d_d2 = d_d1;
            m_d1 = m_d0; i_d1 = i_d0; d_d1 = d_d0;
            m_d0 = tm;   i_d0 = ti;   d_d0 = td;
            prev_ilo1 = i_lo; prev_ihi1 = i_hi;
        }

        if (total <= 0.0 || !std::isfinite(total)) {
            return compute_scalar_rescaled(rseq, rqual, rlen, hap, platform, expected_j0, band_half);
        }
        return std::log(total) - LOG_INIT_SCALE;
    }
};

struct RawEdit {
    int32_t pos0; // 0-based genomic position
    std::string ref;
    std::string alt;
    bool operator==(const RawEdit& o) const { return pos0 == o.pos0 && ref == o.ref && alt == o.alt; }
    bool operator<(const RawEdit& o) const {
        if (pos0 != o.pos0) return pos0 < o.pos0;
        if (ref != o.ref) return ref < o.ref;
        return alt < o.alt;
    }
};

// Left-align and minimally trim a variant edit against full reference sequence (Tan et al. 2015).
inline void normalize_edit(RawEdit& ev, const std::string& full_ref) {
    int32_t pos0 = ev.pos0;
    std::string& r = ev.ref;
    std::string& a = ev.alt;
    if (r == a || a == "*" || a == ".") return;

    while (true) {
        if (r.back() == a.back()) {
            if (r.size() == 1 || a.size() == 1) {
                if (pos0 == 0) break;
                r.pop_back();
                a.pop_back();
                --pos0;
                char prev = full_ref[pos0];
                r.insert(r.begin(), prev);
                a.insert(a.begin(), prev);
            } else {
                r.pop_back();
                a.pop_back();
            }
        } else {
            break;
        }
    }
    while (r.size() > 1 && a.size() > 1 && r.front() == a.front()) {
        r.erase(r.begin());
        a.erase(a.begin());
        ++pos0;
    }
    ev.pos0 = pos0;
}

// Affine-gap global Needleman-Wunsch alignment of haplotype H against reference slice ref[win_start..win_start+ref_len).
inline std::vector<RawEdit> align_hap_to_ref(
    const std::string& ref_slice, int32_t win_start,
    const std::string& hap_seq, const std::string& full_ref
) {
    std::vector<RawEdit> edits;
    if (hap_seq == ref_slice) return edits;

    int R = static_cast<int>(ref_slice.size());
    int H = static_cast<int>(hap_seq.size());
    if (R == 0 || H == 0) return edits;

    if (R == H) {
        int mm = 0;
        for (int i = 0; i < R; ++i) if (ref_slice[i] != hap_seq[i]) ++mm;
        if (mm <= 2) {
            for (int i = 0; i < R; ++i) {
                if (ref_slice[i] != hap_seq[i]) {
                    edits.push_back({win_start + i, std::string(1, ref_slice[i]), std::string(1, hap_seq[i])});
                }
            }
            return edits;
        }
    }

    constexpr int MATCH = 2;
    constexpr int MISMATCH = -4;
    constexpr int GAP_OPEN = -6;
    constexpr int GAP_EXT = -1;
    constexpr int NEG_INF = -100000000;

    int cols = H + 1;
    std::vector<int> M((R + 1) * cols, NEG_INF);
    std::vector<int> I((R + 1) * cols, NEG_INF);
    std::vector<int> D((R + 1) * cols, NEG_INF);
    std::vector<uint8_t> bt((R + 1) * cols, 0);

    M[0] = 0;
    for (int j = 1; j <= H; ++j) {
        I[j] = GAP_OPEN + j * GAP_EXT;
        bt[j] = (j > 1) ? 4u : 0u;
    }
    for (int i = 1; i <= R; ++i) {
        D[i * cols] = GAP_OPEN + i * GAP_EXT;
        bt[i * cols] = (i > 1) ? 8u : 0u;
    }

    for (int i = 1; i <= R; ++i) {
        int row = i * cols;
        int prev_row = (i - 1) * cols;
        char rc = ref_slice[i - 1];
        for (int j = 1; j <= H; ++j) {
            int sub = (rc == hap_seq[j - 1]) ? MATCH : MISMATCH;
            int m_from_m = M[prev_row + j - 1];
            int m_from_i = I[prev_row + j - 1];
            int m_from_d = D[prev_row + j - 1];
            int best_m = m_from_m;
            uint8_t m_st = 0;
            if (m_from_i > best_m) { best_m = m_from_i; m_st = 1; }
            if (m_from_d > best_m) { best_m = m_from_d; m_st = 2; }
            M[row + j] = best_m + sub;

            int i_open = M[row + j - 1] + GAP_OPEN + GAP_EXT;
            int i_ext = I[row + j - 1] + GAP_EXT;
            uint8_t i_st = 0;
            if (i_ext >= i_open) { I[row + j] = i_ext; i_st = 1; }
            else { I[row + j] = i_open; i_st = 0; }

            int d_open = M[prev_row + j] + GAP_OPEN + GAP_EXT;
            int d_ext = D[prev_row + j] + GAP_EXT;
            uint8_t d_st = 0;
            if (d_ext >= d_open) { D[row + j] = d_ext; d_st = 1; }
            else { D[row + j] = d_open; d_st = 0; }

            bt[row + j] = static_cast<uint8_t>(m_st | (i_st << 2) | (d_st << 3));
        }
    }

    int i = R, j = H;
    int st = 0;
    int best_end = M[R * cols + H];
    if (I[R * cols + H] > best_end) { best_end = I[R * cols + H]; st = 1; }
    if (D[R * cols + H] > best_end) { best_end = D[R * cols + H]; st = 2; }

    struct Op { char c; char rb; char hb; int32_t rpos; };
    std::vector<Op> ops;
    ops.reserve(R + H);
    while (i > 0 || j > 0) {
        uint8_t b = bt[i * cols + j];
        if (st == 0) {
            ops.push_back({(ref_slice[i - 1] == hap_seq[j - 1]) ? '=' : 'X', ref_slice[i - 1], hap_seq[j - 1], win_start + i - 1});
            st = b & 3;
            --i; --j;
        } else if (st == 1) {
            ops.push_back({'I', '-', hap_seq[j - 1], win_start + i});
            st = ((b >> 2) & 1) ? 1 : 0;
            --j;
        } else {
            ops.push_back({'D', ref_slice[i - 1], '-', win_start + i - 1});
            st = ((b >> 3) & 1) ? 2 : 0;
            --i;
        }
    }
    std::reverse(ops.begin(), ops.end());

    size_t k = 0;
    while (k < ops.size()) {
        if (ops[k].c == '=') { ++k; continue; }
        if (ops[k].c == 'X') {
            edits.push_back({ops[k].rpos, std::string(1, ops[k].rb), std::string(1, ops[k].hb)});
            ++k;
        } else if (ops[k].c == 'I') {
            int32_t ins_rpos = ops[k].rpos;
            std::string ins_seq;
            while (k < ops.size() && ops[k].c == 'I') { ins_seq.push_back(ops[k].hb); ++k; }
            if (ins_rpos > 0) {
                if (!edits.empty() && edits.back().pos0 + static_cast<int32_t>(edits.back().ref.size()) == ins_rpos) {
                    edits.back().alt += ins_seq;
                    normalize_edit(edits.back(), full_ref);
                } else {
                    char anchor = full_ref[ins_rpos - 1];
                    RawEdit ev{ins_rpos - 1, std::string(1, anchor), std::string(1, anchor) + ins_seq};
                    normalize_edit(ev, full_ref);
                    edits.push_back(std::move(ev));
                }
            }
        } else if (ops[k].c == 'D') {
            int32_t del_start = ops[k].rpos;
            std::string del_seq;
            while (k < ops.size() && ops[k].c == 'D') { del_seq.push_back(ops[k].rb); ++k; }
            if (del_start > 0) {
                if (!edits.empty() && edits.back().pos0 + static_cast<int32_t>(edits.back().ref.size()) == del_start) {
                    edits.back().ref += del_seq;
                    normalize_edit(edits.back(), full_ref);
                } else {
                    char anchor = full_ref[del_start - 1];
                    RawEdit ev{del_start - 1, std::string(1, anchor) + del_seq, std::string(1, anchor)};
                    normalize_edit(ev, full_ref);
                    edits.push_back(std::move(ev));
                }
            }
        }
    }

    if (edits.size() > 1) {
        std::sort(edits.begin(), edits.end());
        std::vector<RawEdit> merged;
        merged.reserve(edits.size());
        for (auto& ev : edits) {
            if (!merged.empty()) {
                auto& prev = merged.back();
                int32_t prev_end = prev.pos0 + static_cast<int32_t>(prev.ref.size());
                int32_t ev_end = ev.pos0 + static_cast<int32_t>(ev.ref.size());
                if (ev.pos0 < prev_end) {
                    int32_t new_end = std::max(prev_end, ev_end);
                    if (ev.pos0 == prev.pos0 && ev.ref.size() == 1 && prev.ref.size() == 1) {
                        prev.alt = ev.alt;
                    } else if (ev.pos0 >= prev.pos0) {
                        int32_t overlap = prev_end - ev.pos0;
                        if (overlap <= static_cast<int32_t>(ev.ref.size()) &&
                            overlap <= static_cast<int32_t>(prev.alt.size())) {
                            if (new_end > prev_end) prev.ref += full_ref.substr(prev_end, new_end - prev_end);
                            std::string ev_ref_ov = ev.ref.substr(0, overlap);
                            if (prev.alt.size() >= static_cast<size_t>(overlap) &&
                                prev.alt.compare(prev.alt.size() - overlap, overlap, ev_ref_ov) == 0) {
                                prev.alt.erase(prev.alt.size() - overlap);
                                prev.alt += ev.alt;
                                if (new_end > ev_end) prev.alt += full_ref.substr(ev_end, new_end - ev_end);
                            } else {
                                merged.push_back(std::move(ev));
                                continue;
                            }
                            normalize_edit(prev, full_ref);
                        } else {
                            merged.push_back(std::move(ev));
                        }
                    }
                    continue;
                }
            }
            merged.push_back(std::move(ev));
        }
        edits.swap(merged);
    }
    return edits;
}

inline std::string apply_edits_slice(
    const std::string& full_ref, int32_t c_start, int32_t c_end,
    const std::vector<RawEdit>& edits
) {
    std::string out;
    int32_t cur = c_start;
    for (const auto& e : edits) {
        if (e.pos0 < cur) continue;
        if (e.pos0 > cur) out.append(full_ref, cur, e.pos0 - cur);
        out.append(e.alt);
        cur = e.pos0 + static_cast<int32_t>(e.ref.size());
    }
    if (cur < c_end) out.append(full_ref, cur, c_end - cur);
    return out;
}

} // namespace helix
