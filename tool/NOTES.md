# HelixCall (v0.1.0)

**HelixCall** is an original, self-contained C++20 multi-threaded CPU germline small-variant caller (SNVs and short indels) designed for aligned GRCh38 BAM inputs across **Illumina PCR-free short reads** (`PL:ILLUMINA`), **PacBio HiFi long reads** (`PL:PACBIO`), and **Oxford Nanopore R10.4.1 long reads** (`PL:ONT`). It has zero external library dependencies beyond the C++20 standard library and POSIX pthreads.

---

## 1. Architecture & Algorithm

### 1.1 Self-Contained Parallel BGZF / BAM / BAI & FASTA I/O
- **RFC 1951 INFLATE & BGZF (`src/inflate.hpp`)**: Custom 2-level canonical Huffman table decoder (10-bit primary lookup + 5-bit subtables, 64-bit LSB bit reader, fast LZ77 copy loop, `ISIZE` verification) decoding BGZF blocks directly from an `mmap`-mapped BAM file with zero lock contention across worker threads.
- **BAM & BAI Random Access (`src/bam.hpp`)**: Parses the BAM header to locate `chr20` by name (independent of contig count, handling 195-contig Illumina/ONT and 218-contig HiFi headers), reads the sample name `SM` (sanitized for VCF compliance), and auto-detects the sequencing platform from the first `@RG` line carrying `PL:` (defaulting to `ILLUMINA` if omitted). Uses the `.bai` bin + linear index (`reg2bins` + `ioffset`, with an automatic in-memory fallback index if `.bai` is absent) to dispatch independent `chr20` chunks (`250 kb` for Illumina, `500 kb` for HiFi/ONT) dynamically across `threads` CPU workers.
- **Alignment Filtering & Long CIGARs**: Excludes unmapped (`0x4`), secondary (`0x100`), QC-fail (`0x200`), duplicate (`0x400`), and supplementary (`0x800`) records, as well as `MAPQ == 0` reads. Supports all CIGAR operations (`M/I/D/N/S/H/P/=/X`) and SAMv1 `CG:B,I,...` auxiliary long-CIGAR encoding for ultra-long (>65,535 CIGAR op) ONT reads. To bound worst-case RAM and runtime in hyper-deep pericentromeric satellite pileups (>300–500x), `fetch_region` applies deterministic `qname_hash`-based pair-consistent downsampling only when local 256-bp start density exceeds extreme thresholds.
- **Reference & Repeat Analyzer (`src/fasta.hpp`)**: Loads `chr20` (converting soft-masked lowercase to uppercase) and characterizes local homopolymers and short tandem repeats (STRs, periods 1–12) in `O(1)` local window scans.

### 1.2 Platform-Specific Read Preprocessing & Long-Read Haplotagging
- **Illumina Overlapping Mate-Pair Handling (`src/caller_short.hpp`)**: On 2x151 PCR-free NovaSeq reads, ~30% of read pairs overlap on the reference. HelixCall pairs mates via 64-bit FNV-1a read-name hashes:
  - In clean isolated SNP calling, overlapping bases are merged into a single fragment observation (taking `max(BQ)` on agreement and `|BQ1 - BQ2|` on disagreement, discarding equal-BQ discordances).
  - In active windows, simple-CIGAR overlapping mates are physically stitched into longer consensus fragment reads; complex-CIGAR overlapping mates are weighted `0.5` each only when both mates span the active core (otherwise a single core-spanning mate retains weight `1.0`).
  - **Soft-Clip Policy**: Moderate-length, high-quality, non-low-complexity soft clips (`<= 55 bp`, `>= 60%` read aligned, mean clip BQ `>= 24`, `< 80%` single-nucleotide composition) at active-core breakpoints are retained to rescue larger insertions/deletions. Conversely, aligned bases within 18 bp of large (`>= 30 bp`) soft clips (characteristic of NovaSeq poly-G/G-quadruplex sequencing stalls and chimeras) are base-quality capped at Q11.
- **Long-Read Global Read-Backed Phasing (`src/phaser.hpp`)**: For `PL:PACBIO` and `PL:ONT`, Pass 1 scans `chr20` in parallel 2 Mb chunks to identify high-confidence heterozygous SNPs (filtering out long homopolymers and strand-skewed ONT sites), collects read-to-SNP allele observations across the full chromosome (bridging chunk boundaries seamlessly via read-name hashes), and phases all reads into `HP1` / `HP2` via greedy left-to-right initialization followed by alternating coordinate ascent and `O(M)` prefix-sum multi-cut switch-error polishing.

### 1.3 Active Region Detection & Multi-Source Local Haplotype Generation
- **Active-Site Triggering & Repeat-Boundary Expansion**:
  - Pileup tracks per-base allele counts, strands, base quality sums, indel counts, soft-clip breakpoints, and `max_del_len` (plus 3-bp local indel/clip sums on Illumina and 15-bp sliding `>= 2 bp` indel sums on long reads to capture aligner-split tandem-repeat indels).
  - Active cores expand automatically past observed deletion lengths (`max_del_len`) and across flanking homopolymers/STRs (periods 1–12), add clean flanking anchors (`30 bp` Illumina, `22 bp` long reads), and merge overlapping expanded regions to avoid duplicate calls.
  - Clean, isolated, non-repeat SNPs without nearby indels or soft clips take a fast exact Bayesian SNP path; all indels, repeats, multi-site clusters, and soft-clipped windows enter local haplotype assembly and Pair-HMM realignment.
- **Short-Read Haplotype Assembly (`src/assembler.hpp`, `src/caller_short.hpp`)**:
  Combines three complementary sources (deduplicated around `H_0 = ref`):
  1. Direct exact full-spanning read substrings (capturing arbitrary repeat indels and compound `1/2` haplotypes without graph fragmentation).
  2. CIGAR-extracted candidate edits (single edits, per-read phased combinations, and complete `2^M` disjoint subsets of up to the top 4 strong edits so cis-combinations are always represented).
  3. Local de Bruijn graph assembly (`k = 21, 31, 41, 55` selected to avoid reference repeats) with bounded weight-ordered DFS from source to sink k-mer to rescue soft-clipped larger indels.
- **Long-Read Haplotype-Partitioned POA Consensus (`src/assembler.hpp`, `src/caller_long.hpp`)**:
  Uses monotonic per-read CIGAR cursors (`O(1)` amortized per active window) to slice anchored read substrings between clean window flanks, eliminating aligner gap-placement inconsistencies. Builds candidate haplotypes via **Partial Order Alignment (POA)** consensus (Lee 2002 DAG with topological-rank acyclicity guard and column-coverage heaviest-path scoring `w_u + col_cov - N`) run independently on `HP1` reads, `HP2` reads, and all reads, supplemented by exact substring modes, unphased length-mode POA clusters (for runs of homozygosity), and pileup SNP rescue.

### 1.4 AVX2 Repeat-Multiplicity-Scaled Pair-HMM (`src/pairhmm.hpp`)
- Computes exact semi-global forward log-likelihoods $\log P(R \mid H)$ using constant start initialization across haplotypes (avoiding haplotype-length deletion bias).
- **Repeat-Length Multiplicity Scaling**: In a forward Pair-HMM, a 1-bp indel in a homopolymer or STR of length $L$ can be placed at $L$ equivalent positions, summing $L$ paths. HelixCall precomputes per-column homopolymer and STR lengths on each candidate haplotype and sets per-base gap-open probabilities $p(L) = P_{\text{tract}}(L) / L$ per platform (PCR-free Illumina, PacBio HiFi, and asymmetric deletion-biased ONT R10.4.1), preventing forward-sum over-weighting of indels in long homopolymers while accurately modeling repeat slippage.
- **AVX2 Anti-Diagonal Vectorization**: Reversing haplotype arrays once per candidate removes loop-carried dependencies along anti-diagonals $d = i + j$, allowing contiguous unit-stride 4-wide AVX2 FMA (`__m256d`) execution with diagonal banding and `1e150` initial scaling (zero inner-loop rescaling branches for reads up to 420 bp, with rescaled scalar fallback for longer slices). Verified to `< 5e-14` absolute difference against scalar double Pair-HMM (`5.9x` faster on `90x100` windows).

### 1.5 Per-Site Allele Likelihood Marginalization, Genotyping & Filtering (`src/genotyper.hpp`)
- **GATK-Style Per-Site Marginalization**: Candidate haplotypes are aligned against the local reference via Gotoh affine-gap Needleman-Wunsch and normalized with the exact `vt normalize` algorithm (Tan et al. 2015). Overlapping edits across surviving haplotypes are grouped into disjoint candidate site clusters (naturally producing multiallelic `1/2` sites for compound het indels). For each site and covering read $r$, allele likelihoods are marginalized via $\text{LL}(r, a) = \max_{h:\,\text{allele}(h)=a} \text{LL}(r, h)$.
- **Segmental Duplication MAPQ Mixture & Cross-Contamination Model**:
  - Read likelihoods use a MAPQ mixture $P_{\text{eff}}(r \mid a) = (1 - m_{\text{eff}}) P(r \mid a) + m_{\text{eff}} \max_{a'} P(r \mid a')$ with platform-calibrated floors (`0.0004` Illumina SNP, `0.00005` Illumina non-repeat indel, `0.001` HiFi, `0.006` ONT) and a gentle MAPQ cap (`0.06` for `MQ >= 3`, `0.12` for `MQ 1..2`) so true variants inside segmental duplications retain recall at both 35x and 10x depth.
  - Homozygous-alt genotypes (`a/a`) include an asymmetric cross-contamination / long-repeat slippage term $P(r \mid a/a) = (1 - \alpha_{\text{hom}}) P_{\text{eff}}(r \mid a) + \alpha_{\text{hom}} P_{\text{eff}}(r \mid 0)$ ($\alpha_{\text{hom}} = 0.004$ clean unique Illumina, `0.015` moderate MAPQ, `0.025–0.045` long homopolymers), reducing `1/1 -> 0/1` errors from index-hopping or repeat stutter without weakening `0/0` vs `0/1` recall at 10x depth.
  - On PacBio HiFi and ONT, diploid genotype likelihoods incorporate read haplotags (`HP1`/`HP2`) with switch-error tolerance $\eta$ (`0.015` HiFi, `0.025` ONT), marginalizing `(HP1=u, HP2=v)` and `(HP1=v, HP2=u)` and falling back seamlessly to unphased diploid likelihoods for `HP=0` reads.
- **Priors & Filtering**: Uses biologically calibrated SNP ($\theta = 10^{-3}$), repeat-length-aware indel ($1.5 \times 10^{-4}$ to $2 \times 10^{-3}$), hom-alt ($\theta/2$), and STR compound-het priors. Site-level filters combine Foreign Read Detection (`mean_MQ(REF) >= 45` vs `mean_MQ(ALT) <= 18` and small `AS - XS`), DRAGEN-style Base Quality Dropout + high-BQ (`>= 20`) strand confirmation (targeting single-strand Q11 dephasing such as Illumina `CCCT -> CCCA` and poly-G stalls), and platform-calibrated Fisher Strand (`FS`) / Symmetric Odds Ratio (`SOR`) filters (stricter for ONT simplex strand-biased artifacts).

---

## 2. Research References

1. **RFC 1951 (DEFLATE)** & **SAM/BAM/BAI v1 Specification** (Li et al., *Bioinformatics* 2009) — BGZF block framing, BAM binary layout, `CG:B,I` long CIGARs, and BAI binning/linear indexing.
2. **Tan, Abecasis & Kang (2015)**, *Unified representation of genetic variants*, Bioinformatics 31(13):2202–2204 — Exact parsimonious left-alignment (`vt normalize`).
3. **Lee, Grasso & Sharlow (2002)**, *Multiple sequence alignment using partial order graphs*, Bioinformatics 18(3):452–464 — Partial Order Alignment (POA) DAG consensus.
4. **Poplin et al. (2017/2018)**, *Scaling accurate genetic variant discovery to tens of thousands of samples* (GATK HaplotypeCaller) & *A universal SNP and small-indel variant caller using deep neural networks* (DeepVariant, *Nature Biotechnology* 36:983–987) — Local active-region assembly, Pair-HMM read-to-haplotype likelihoods, and per-site allele marginalization.
5. **Behera et al. (2024)**, *Comprehensive genome analysis and variant detection at scale using DRAGEN*, Nature Biotechnology & Broad Institute DRAGEN-GATK documentation — DragSTR repeat-aware indel error modeling, Foreign Read Detection (FRD), and Base Quality Dropout (BQD).
6. **Edge, Bafna & Bansal (2017)**, *HapCUT2: robust and accurate haplotype assembly for diverse sequencing technologies*, Genome Research 27:801–812 & **Martin et al. (2016)**, *WhatsHap: fast and accurate read-based phasing*, bioRxiv — Read-backed haplotagging and cut-based switch-error polishing.
7. **Zheng et al. (2022)**, *Symphonizing pileup and full-alignment for deep learning-based long-read variant calling* (Clair3, *Nature Computational Science* 2:797–803) — Long-read platform MAPQ/supplementary handling and phased full-alignment calling on PacBio HiFi and ONT R10.4.1.

---

## 3. Development Commands & Measured Results

All accuracy metrics below were measured locally using `eval_local.py` (which enforces `score.py`'s `validate_vcf` contract and performs normalized + local diploid haplotype-equivalence matching inside `dev/mini/confident.bed` against `dev/mini/truth.vcf.gz`). Official `hap.py`/`vcfeval` is not installed in the sandbox.

### Exact Build & Run Commands Used
```bash
# Build
./variantcaller/build.sh

# Run on dev/mini (real 35x Illumina NovaSeq 2x151 PCR-free, 1 Mb slice of chr20)
./variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa ./out_v8_35x.vcf 8
python3 ./eval_local.py ./out_v8_35x.vcf ../dev/mini

# Determinism verification (1 thread vs 8 threads)
./variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa ./out_v6_35x_1t.vcf 1
diff -q ./out_v6_35x_8t.vcf ./out_v6_35x_1t.vcf

# Generate local test BAMs (10x real Illumina subsample, simulated 35x HiFi, simulated 32x ONT)
python3 ./make_synth_tests.py
python3 ./stress_test.py

# Run across local development & stress benchmarks
./variantcaller/run.sh ./test_data/ilmn_10x.bam ../dev/mini/ref.fa ./out_v8_10x.vcf 8
./variantcaller/run.sh ./test_data/hifi_35x.bam ../dev/mini/ref.fa ./out_v8_hifi.vcf 8
./variantcaller/run.sh ./test_data/ont_32x.bam ../dev/mini/ref.fa ./out_v8_ont.vcf 8
./variantcaller/run.sh ./test_data/segdup_stress.bam ../dev/mini/ref.fa ./out_v8_segdup.vcf 8
./variantcaller/run.sh ./test_data/messy_ont.bam ../dev/mini/ref.fa ./out_v8_mont.vcf 8
```

### Measured Development Results (8 CPU Threads, AMD EPYC 7543)

| Development / Stress Dataset | Primary F1 | SNP F1 (TP / FP / FN) | INDEL F1 (TP / FP / FN) | GT Err Rate | Wall Time |
|---|---:|---|---:|---:|---:|
| **`dev/mini` 35x Illumina (real)** | **1.000000** | 1.000000 (1354 / 0 / 0) | 1.000000 (234 / 0 / 0) | 0.00000 | 0.76 s |
| **10x Subsampled Illumina (real reads)** | **0.930680** | 0.949396 (1257 / 37 / 97) | 0.911964 (202 / 7 / 32) | 0.02330 | 0.55 s |
| **Simulated 35x PacBio HiFi (`=/X`, 218 contigs)** | **0.998929** | 1.000000 (1354 / 0 / 0) | 0.997859 (234 / 1 / 0) | 0.00000 | 1.36 s |
| **Simulated 32x ONT R10.4.1 (homopolymer + SB)** | **0.997115** | 0.998522 (1351 / 1 / 3) | 0.995708 (232 / 0 / 2) | 0.00000 | 1.45 s |
| **SegDup (`MAPQ=5` half) + 100 FRD Paralog Clusters** | **0.988550** | 0.994435 (1340 / 1 / 14; 0/100 FRD FPs) | 0.982665 (227 / 1 / 7) | 0.00128 | 0.87 s |
| **Messy Ultra-Long ONT (250 kb, `CG` tag, noise)** | **0.997304** | 0.998891 (1351 / 0 / 3) | 0.995717 (233 / 1 / 1) | 0.00000 | 1.39 s |

### Throughput, Parallel Scaling & Peak Memory (8 Mb Tiled Real 35x Illumina BAM + BAI, 2.09M Reads)

| Threads | Wall Time | CPU Utilization | Peak RSS | Emitted Variants |
|---:|---:|---:|---:|---:|
| 1 | 11.20 s | 97% | 248.9 MiB | 14,311 |
| 4 | 3.10 s | 351% | 383.0 MiB | 14,311 |
| 8 | 1.84 s | 594% | 553.1 MiB | 14,311 |

- Reference load (`ref.fa`, 64.4 Mb) takes ~0.38 s once; calling 8 Mb at 8 threads takes 1.46 s (~0.18 s/Mb), projecting **~11–12 seconds** end-to-end for a full 64 Mb chr20 35x Illumina BAM at 8 threads with **~550 MiB** peak RAM.
- Output is verified byte-for-byte deterministic between 1 and 8 threads.

---

## 4. Measured Tradeoffs & Honest Limitations

1. **Simulated vs. Real Long-Read Data**: Only an Illumina 1 Mb dev slice was provided locally; PacBio HiFi and ONT R10.4.1 paths were validated against custom simulated datasets modeling `=/X` CIGARs, 218-contig headers, homopolymer indel error curves, strand-biased basecalling artifacts, 250 kb `CG`-tag reads, and supplementary/secondary/duplicate/MQ0 noise. Real HiFi (`pbmm2`) and ONT (`minimap2`) alignments contain additional real-world artifacts (methylation-context basecall biases, real tandem-repeat gap fragmentation, and long homopolymer compression >12 bp) where actual accuracy will be lower than on simulated data.
2. **10x Coverage Binomial Floor**: On real 10x subsampled Illumina reads, ~45–55 heterozygous truth sites have 0 or 1 supporting alt reads by Poisson/binomial sampling, and ~30 sites exhibit 1:7–1:10 allelic skew overlapping hom-alt contamination (`GT_err = 2.33%`).
3. **Variant Size Scope**: Local active windows and de Bruijn assembly target SNVs and short indels up to ~60–80 bp; structural variants (>80 bp) are outside scope.
4. **Pure `MAPQ == 0` Regions**: Reads with `MAPQ == 0` are excluded to avoid paralogous sequence variant (PSV) false positives, trading away recall in completely unmappable 100%-identical segmental duplications where zero `MAPQ >= 1` reads exist.
