#include "types.hpp"
#include "fasta.hpp"
#include "bam.hpp"
#include "pairhmm.hpp"
#include "assembler.hpp"
#include "phaser.hpp"
#include "caller_short.hpp"
#include "caller_long.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <thread>
#include <atomic>
#include <algorithm>
#include <chrono>

using namespace helix;

static void write_vcf(
    const std::string& out_path,
    const Reference& ref,
    const std::string& sample_name,
    const std::vector<VcfRecord>& records
) {
    FILE* fp = std::fopen(out_path.c_str(), "wb");
    if (!fp) {
        std::fprintf(stderr, "[HelixCall] ERROR: cannot open output VCF %s\n", out_path.c_str());
        std::exit(1);
    }
    static char io_buf[1 << 18];
    std::setvbuf(fp, io_buf, _IOFBF, sizeof(io_buf));

    std::fprintf(fp, "##fileformat=VCFv4.2\n");
    std::fprintf(fp, "##source=HelixCall-0.1.0\n");
    std::fprintf(fp, "##contig=<ID=chr20,length=%zu>\n", ref.seq.size());
    std::fprintf(fp, "##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
    std::fprintf(fp, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    std::fprintf(fp, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n");
    std::fprintf(fp, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth\">\n");
    std::fprintf(fp, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for ref and alt alleles\">\n");
    std::fprintf(fp, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n", sample_name.c_str());

    auto valid_alt = [](const std::string& a) -> bool {
        if (a.empty()) return false;
        if (a == "*") return true;
        for (char c : a) {
            if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != 'N' &&
                c != 'a' && c != 'c' && c != 'g' && c != 't' && c != 'n') return false;
        }
        return true;
    };

    for (const auto& r : records) {
        if (r.pos < 1 || r.pos > static_cast<int32_t>(ref.seq.size())) continue;
        if (r.ref.empty() || r.alts.empty()) continue;
        size_t pos0 = static_cast<size_t>(r.pos - 1);
        if (pos0 + r.ref.size() > ref.seq.size()) continue;
        if (ref.seq.compare(pos0, r.ref.size(), r.ref) != 0) continue;
        bool alts_ok = true;
        for (const auto& a : r.alts) {
            if (!valid_alt(a) || a == r.ref) { alts_ok = false; break; }
        }
        if (!alts_ok) continue;
        int max_al = static_cast<int>(r.alts.size());
        if (r.gt1 < 0 || r.gt1 > max_al || r.gt2 < 0 || r.gt2 > max_al) continue;
        if (r.gt1 == 0 && r.gt2 == 0) continue;

        std::fprintf(fp, "chr20\t%d\t.\t%s\t", r.pos, r.ref.c_str());
        for (size_t i = 0; i < r.alts.size(); ++i) {
            if (i > 0) std::fputc(',', fp);
            std::fputs(r.alts[i].c_str(), fp);
        }
        std::fprintf(fp, "\t%.1f\t%s\t.\tGT:GQ:DP:AD\t%d%c%d:%d:%d:",
                     r.qual, r.filter.c_str(),
                     r.gt1, r.phased ? '|' : '/', r.gt2,
                     r.gq, r.dp);
        for (size_t i = 0; i < r.ad.size(); ++i) {
            if (i > 0) std::fputc(',', fp);
            std::fprintf(fp, "%d", r.ad[i]);
        }
        std::fputc('\n', fp);
    }

    std::fclose(fp);
}

int main(int argc, char** argv) {
    if (argc < 5) {
        std::fprintf(stderr, "Usage: %s <reads.bam> <ref.fa> <out.vcf> <threads>\n", argv[0]);
        return 1;
    }

    auto t0 = std::chrono::steady_clock::now();
    std::string bam_path = argv[1];
    std::string ref_path = argv[2];
    std::string out_path = argv[3];
    int n_threads = std::max(1, std::atoi(argv[4]));

    Reference ref;
    if (!ref.load_contig(ref_path, "chr20")) {
        std::fprintf(stderr, "[HelixCall] ERROR: failed to load chr20 from %s\n", ref_path.c_str());
        return 1;
    }

    BamFile bam;
    if (!bam.open(bam_path, "chr20")) {
        std::fprintf(stderr, "[HelixCall] ERROR: failed to open BAM %s\n", bam_path.c_str());
        return 1;
    }

    std::fprintf(stderr, "[HelixCall] Platform=%s Sample=%s chr20_len=%zu BAI=%s threads=%d\n",
                 platform_name(bam.platform), bam.sample_name.c_str(),
                 ref.seq.size(), bam.bai.loaded ? "yes" : "no", n_threads);

    // For PacBio HiFi and ONT long reads, run fast global read-backed haplotagging first
    ReadHaplotags haplotags;
    if (bam.platform == Platform::PACBIO || bam.platform == Platform::ONT) {
        auto tp0 = std::chrono::steady_clock::now();
        haplotags = phase_long_reads(bam, ref, n_threads);
        auto tp1 = std::chrono::steady_clock::now();
        double ps = std::chrono::duration<double>(tp1 - tp0).count();
        std::fprintf(stderr, "[HelixCall] Phased %zu reads across %zu het SNPs in %.2fs\n",
                     haplotags.n_phased_reads, haplotags.n_het_snps, ps);
    }

    const int32_t chr_len = static_cast<int32_t>(ref.seq.size());
    const int32_t chunk_sz = (bam.platform == Platform::ILLUMINA) ? 250000 : 500000;
    const int n_chunks = (chr_len + chunk_sz - 1) / chunk_sz;

    std::vector<std::vector<VcfRecord>> chunk_results(static_cast<size_t>(n_chunks));
    std::atomic<int> next_chunk{0};

    auto worker = [&]() {
        while (true) {
            int ci = next_chunk.fetch_add(1);
            if (ci >= n_chunks) break;
            int32_t c_beg = ci * chunk_sz;
            int32_t c_end = std::min(chr_len, c_beg + chunk_sz);
            if (bam.platform == Platform::ILLUMINA) {
                call_short_chunk(bam, ref, c_beg, c_end, chunk_results[static_cast<size_t>(ci)]);
            } else {
                call_long_chunk(bam, ref, haplotags, c_beg, c_end, chunk_results[static_cast<size_t>(ci)]);
            }
        }
    };

    int nt = std::max(1, std::min(n_threads, n_chunks));
    std::vector<std::thread> threads;
    for (int t = 0; t < nt; ++t) threads.emplace_back(worker);
    for (auto& th : threads) th.join();

    // Merge, sort, and deduplicate records across chunks
    std::vector<VcfRecord> all_records;
    size_t total_est = 0;
    for (const auto& cr : chunk_results) total_est += cr.size();
    all_records.reserve(total_est);
    for (auto& cr : chunk_results) {
        for (auto& rec : cr) all_records.push_back(std::move(rec));
        cr.clear();
    }

    std::sort(all_records.begin(), all_records.end(), [](const VcfRecord& a, const VcfRecord& b) {
        if (a.pos != b.pos) return a.pos < b.pos;
        if (a.qual != b.qual) return a.qual > b.qual;
        if (a.ref != b.ref) return a.ref < b.ref;
        return a.alts < b.alts;
    });

    // Deduplicate identical positions (keep highest-QUAL call if adjacent windows overlapped)
    std::vector<VcfRecord> final_records;
    final_records.reserve(all_records.size());
    for (auto& r : all_records) {
        if (!final_records.empty() && final_records.back().pos == r.pos) {
            // Same position: skip duplicate
            continue;
        }
        final_records.push_back(std::move(r));
    }

    write_vcf(out_path, ref, bam.sample_name, final_records);

    auto t1 = std::chrono::steady_clock::now();
    double wall = std::chrono::duration<double>(t1 - t0).count();
    std::fprintf(stderr, "[HelixCall] Emitted %zu variants in %.2fs\n", final_records.size(), wall);
    return 0;
}
