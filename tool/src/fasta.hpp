#pragma once
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>

namespace helix {

struct RepeatInfo {
    uint8_t period = 1;   // 1..6 (1 = homopolymer)
    uint8_t units = 1;    // number of repeat units
    uint16_t run_len = 1; // total repeat length in bp
    int32_t start = 0;    // 0-based start of repeat tract
    int32_t end = 0;      // 0-based exclusive end of repeat tract
};

struct Reference {
    std::string name;
    std::string seq; // Uppercase A/C/G/T/N

    bool load_contig(const std::string& fasta_path, const std::string& target = "chr20") {
        FILE* fp = std::fopen(fasta_path.c_str(), "rb");
        if (!fp) return false;
        std::fseek(fp, 0, SEEK_END);
        long fsize = std::ftell(fp);
        std::fseek(fp, 0, SEEK_SET);
        if (fsize <= 0) {
            std::fclose(fp);
            return false;
        }
        std::vector<char> raw(static_cast<size_t>(fsize));
        size_t got = std::fread(raw.data(), 1, raw.size(), fp);
        std::fclose(fp);
        raw.resize(got);

        seq.clear();
        seq.reserve(got);
        bool in_target = false;
        size_t i = 0;
        while (i < raw.size()) {
            if (raw[i] == '>') {
                if (in_target) break;
                size_t j = i + 1;
                while (j < raw.size() && raw[j] != '\n' && raw[j] != '\r') ++j;
                size_t sp = i + 1;
                while (sp < j && raw[sp] != ' ' && raw[sp] != '\t') ++sp;
                std::string cname(raw.data() + i + 1, sp - (i + 1));
                if (cname == target) {
                    in_target = true;
                    name = cname;
                }
                i = j;
                while (i < raw.size() && (raw[i] == '\n' || raw[i] == '\r')) ++i;
            } else {
                size_t j = i;
                while (j < raw.size() && raw[j] != '\n' && raw[j] != '\r') ++j;
                if (in_target) {
                    for (size_t k = i; k < j; ++k) {
                        char c = raw[k];
                        if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
                        if (c != 'A' && c != 'C' && c != 'G' && c != 'T') c = 'N';
                        seq.push_back(c);
                    }
                }
                i = j;
                while (i < raw.size() && (raw[i] == '\n' || raw[i] == '\r')) ++i;
            }
        }
        return !seq.empty();
    }

    // Fast homopolymer/STR characterization around position p (0-based)
    static RepeatInfo analyze_repeat(const char* s, int32_t len, int32_t p) {
        RepeatInfo best;
        if (p < 0 || p >= len) return best;
        best.start = p;
        best.end = p + 1;

        // Check periods 1..12 starting around [p-period .. p+2]
        for (int period = 1; period <= 12; ++period) {
            int32_t lo = std::max(0, p - period);
            int32_t hi = std::min(len - period, p + 2);
            for (int32_t st = lo; st <= hi; ++st) {
                if (s[st] == 'N') continue;
                // Expand right
                int32_t r = st + period;
                while (r < len && s[r] == s[st + ((r - st) % period)]) ++r;
                // Expand left
                int32_t l = st;
                while (l > 0 && s[l - 1] == s[st + ((l - 1 - st) % period + period) % period]) --l;
                int32_t rlen = r - l;
                int32_t units = rlen / period;
                if (units >= 2 && l <= p + 1 && r >= p) {
                    bool better = false;
                    if (period == 1 && units >= 3 && rlen > best.run_len) better = true;
                    else if (period >= 2 && units >= 2 && rlen >= 6 && rlen > best.run_len) better = true;
                    if (better) {
                        best.period = static_cast<uint8_t>(period);
                        best.units = static_cast<uint8_t>(std::min(255, units));
                        best.run_len = static_cast<uint16_t>(std::min(65535, rlen));
                        best.start = l;
                        best.end = r;
                    }
                }
            }
        }
        return best;
    }

    RepeatInfo repeat_at(int32_t pos0) const {
        return analyze_repeat(seq.data(), static_cast<int32_t>(seq.size()), pos0);
    }

    // Compute local homopolymer length at pos0 (period=1 only)
    int homopolymer_len(int32_t pos0) const {
        int32_t n = static_cast<int32_t>(seq.size());
        if (pos0 < 0 || pos0 >= n) return 1;
        char b = seq[pos0];
        int32_t l = pos0, r = pos0 + 1;
        while (l > 0 && seq[l - 1] == b) --l;
        while (r < n && seq[r] == b) ++r;
        return r - l;
    }
};

} // namespace helix
