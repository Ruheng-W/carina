# CARINA — Zero-Tuning Haplotype-Resolved De Novo Genome Assembler

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/carina/blob/main/paper/CARINA.pdf)


https://github.com/user-attachments/assets/8e872319-a225-4d9e-a840-8d3d904ec90f

**CARINA** (**C**overage-**A**daptive **R**egime-**I**nvariant **N**on-parametric **A**ssembler) is a single-command, zero-tuning-knob C++20/OpenMP haplotype-resolved *de novo* genome assembler that runs identically on PacBio HiFi, Oxford Nanopore (ONT), Illumina paired-end short reads, and unlabeled multi-technology mixtures without technology flags (`--pacbio-hifi`, `--nano-hq`), genome-size arguments, or manual ploidy switches.

## Quick Start

```bash
pip install carina-asm
```

Pre-compiled native wheels (`manylinux_2_28` x86_64 and `macos-15` arm64/x86_64) bundle the compiled `carina_core` C++20/OpenMP binary so `pip install carina-asm` works out of the box without a C++ compiler at runtime; source installs (`sdist`) compile `carina_core` automatically during build or on first invocation (`g++` or `clang++` with `-std=c++20` and `zlib`).

```bash
# Single long-read file (HiFi, ONT, or unlabeled hybrid mixture — zero technology flags)
carina assemble --reads reads.fastq.gz --out assembly.fasta --gfa assembly.gfa --threads 16

# Paired-end Illumina short reads
carina assemble -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz --out assembly.fasta --threads 16

# 0/1/2-parent trio or duo phased diploid assembly (FASTQ, FASTA, or native uBAM/BAM)
carina assemble --reads proband.ubam --maternal mother.fq.gz --paternal father.fq.gz \
    --out assembly.fasta --out-hap1 hap1_pat.fasta --out-hap2 hap2_mat.fasta --threads 16
```

```python
import carina

res = carina.assemble("reads.fastq.gz", "assembly.fasta", out_gfa="assembly.gfa", threads=16)
print(res.n_contigs, res.n50, res.n_circular, res.regimes_detected)
```

## Architecture & Mathematical Core

CARINA replaces platform-specific front-ends with one self-calibrating pipeline:

1. **Unsupervised Read-Regime Discovery (`em_regime.hpp`):** Fits an isotropic Gaussian Mixture Model over $(\log L, \bar{Q})$ selected by plain BIC ($M \in [1, 4]$) to partition unlabeled read mixtures by length and quality without platform tags.
2. **Unified Short-Read Multi-$k$ Graph Engine (`carina_short_multik.hpp`):** When all input reads are short (`L <= 600 bp`), runs a scale-invariant Poisson-tail null test ($c_{\text{null}} = 2$ for $\lambda_{\text{null}} < 0.05$, else $\lceil \lambda_{\text{null}} + 6\sqrt{\lambda_{\text{null}}} + 2 \rceil$), fixes the global $k$-mer floor at $c \ge 2$ (using the unbounded occurrence-weighted median depth strictly for multi-$k$ ladder sizing), performs per-read local relative-coverage error correction, and escalates odd $k$ through de Bruijn graph simplification (local bubble/cross-link rules and graph-scale tip clipping), single-pass paired-end local gap closure, and insert-span-certified unphasable bubble compaction. Across a 50-cell 2D sweep (`100×–20,000×` $\times$ `0.1%–2.0%` error), the genome is recovered completely in every cell (1 exact contig in 49/50 cells on internal probes; at `3,000×–10,000×` with `1%–2%` errors, 2–6 short residual error contigs can accompany the main circle), and unequal-depth mixtures (`2:1` to `667:1`) recover all components without dropping lower-depth replicons.
3. **Pileup-Calibrated Read Error Correction & Scale-Free Outlier QC (`carina_ec_poa.hpp`):** Performs 2-round RLE-indexed windowed POA read error correction using exact 2-component Beta-Binomial EM per regime, pileup-mixed $(\varepsilon, \phi)$ error parameters with strand-concordance G-testing (active on diploid HiFi yeast) and flanking-indel masking (curbing false indel polymorphisms in ONT pileups), and scale-free neighbor-degree outlier exclusion on the final round (excluding isolated reads in $\ge 8\times$ datasets and low-degree corrupted reads whose overlap degree falls below $25\%$ of their own neighbors' median degree in $\ge 12\times$ neighborhoods, preserving low-coverage $3\times\text{--}6\times$ genomes, thin $4\times$ replicons beside deep chromosomes, and tetraploid haplotypes).
4. **Bethe-Hessian Spectral Ploidy, Unspanned-Overhang MDL & Phased String Graph (`bethe_potts_phase.hpp`, `carina_phased_graph.hpp`):** Detects both two-sided chimeras and one-sided unspanned messy overhangs via minimum description length, infers local ploidy $K_{\text{loc}} \in [1, 6]$ from negative eigenvalues of the Bethe-Hessian $H_{\text{Bethe}}(\beta_c)$, runs damped Potts belief propagation, builds a Myers-reduced bidirected string graph where bubble-chain unzipping emits a second haplotype chain when heterozygous bubble arms span $\ge 2\%$ of the chain (preventing full-chromosome duplication on `R2_ecoli_ont_r10`), and polishes with 2-pass windowed POA + Bayesian homopolymer calibration. Optional CUDA-accelerated batched Bethe-Hessian eigensolver lives in `carina.gpu_bethe`.
5. **Zero-Tuning Trio Phasing, Experimental Duo Phasing & Native Long-Read uBAM (`trio_hapmer.hpp`, `common.hpp`):** When both parental read sets (`--maternal` and `--paternal`; HiFi, ONT, or Illumina short reads with occurrence-weighted 31-mer median $\ge 12$, i.e. $\sim 6\times$/hap) are supplied alongside a long-read proband, CARINA builds a canonical $k=31$ parent-unique hap-mer index, runs 3 damped Jacobi message-passing rounds over Bethe-Potts same-haplotype overlaps (`phase_prob >= 0.75`, damping `0.65`) so single-SNP reads ($3.89$ nats) inherit agreeing neighbor phase, cuts strictly symmetric opposing overlaps ($|\text{LLR}| \ge 4.6$ on both reads), locks $K_{2,2}$ junctions (Step 6E, $|\Delta\text{LLR}| \ge 2.0$), homozygous bridges (Step 6F, $|\Delta\text{LLR}| \ge 2.0$), and bubble-chain arms (Step 6.5, $|\Delta\text{LLR}| \ge 4.6$), and optionally partitions contigs into `--out-hap1` (paternal/H1) and `--out-hap2` (maternal/H2) FASTAs (emitting collapsed unpaired contigs symmetrically to both). Single-parent duo mode (`--maternal` or `--paternal` alone; experimental) uses Mendelian exclusion across shared overlaps ($\ge 15$ non-supplied-parent 31-mers vs $0$ inside a shared overlap) before the same 3-round propagation. Native BGZF-compressed long-read BAM/uBAM inputs are ingested via `zlib` without `samtools`. With no parents supplied, single-sample output is bit-exact identical to v0.3.0.

## Benchmark Results

Sections 1–4 were generated by frozen single-sample binary `29056d9aecb3b722` (verified bit-exact identical to v0.4.0 binary `865731030ef51db7` with `0` byte diffs when no parental reads are supplied), and Section 5 was generated by v0.4.0 binary `865731030ef51db7` (both, compiled with `-O3 -std=c++20 -fopenmp -march=native -Wall -Wextra -Werror`, 0 warnings) with identical CLI flags and zero dataset-specific switches. Synthetic stress tests ran at **16 threads**; real public and blind holdout genomes ran at **32 threads** across every tool (`hifiasm v0.25.0-r726`, `Flye v2.9.7-b1802`, `SPAdes v4.3.0`, `MEGAHIT v1.2.9`), measuring exact child peak resident set size via `benchmarks/measure_wait4.c`. Full provenance JSONs live in `benchmarks/`.

### 1. Unified Adversarial Stress Suite (14 Synthetic Benchmarks, 16 Threads)

![CARINA Unified Adversarial Stress Suite](figures/fig1_unified_adversarial.png)

| Benchmark | Regime & Challenge | Time (s) | Contigs | GF | NGA50 (bp) | Dup | Misasm | QV | Switch Err | Circular |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `T1_hifi` | Haploid circular + 8 kb/4 kb repeats (HiFi) | 9.7 | 2 | 1.000 | 426,000 | 1.00 | **0** | 60.0 | 0.0000 | 2/2 |
| `T1_ont` | Haploid circular + repeats (4% ONT) | 19.6 | 2 | 1.000 | 426,000 | 1.00 | **0** | 56.6 | 0.0000 | 2/2 |
| `T1_illumina` | Haploid circular + repeats (150 bp PE) | 2.6 | 9 | 0.971 | 70,226 | 1.00 | **0** | 60.0 | 0.0000 | 0/2 |
| `T2_lowcov_ont_dip` | Low-cov diploid (8×/hap, 4.5% ONT) | 4.1 | 2 | 0.979 | 244,437 | 1.00 | **0** | 31.6 | 0.0015 | — |
| `T3_highhet_short_dip` | High-het 3% diploid (150 bp PE) | 1.9 | 15 | 0.999 | 51,738 | 1.00 | **0** | 60.0 | 0.0001 | — |
| `T4_tetraploid_hifi` | Tetraploid `ABCD`/`AAAB`/`AABB` (HiFi) | 14.6 | 6 | 0.691 | 95,224 | 1.24 | **0** | 48.4 | 0.0017 | — |
| `T4_tetraploid_ont` | Tetraploid `ABCD`/`AAAB`/`AABB` (ONT) | 29.7 | 5 | 0.730 | 97,768 | 1.00 | **0** | 37.1 | 0.0003 | — |
| `T5_unlabeled_3way` | Unlabeled Illumina + HiFi + ONT mix | 18.2 | 4 | 0.990 | 246,584 | 1.00 | **0** | 45.6 | 0.0020 | — |
| `T6_uneven_plasmid` | Uneven 20×/300×/500× chr + plasmid + org | 12.4 | 3 | 1.000 | 350,000 | 1.00 | **0** | 60.0 | 0.0000 | 3/3 |
| `T7_segdup_trisomy` | 20 kb 99.6% segdup + trisomy (HiFi) | 10.9 | 3 | 0.992 | 288,434 | 1.00 | **0** | 48.9 | 0.0000 | — |
| `T8_chimera_unlinked` | 1% chimeras + 30 kb unlinked repeat (HiFi) | 6.5 | 5 | 0.978 | 100,799 | 1.06 | **0** | 49.0 | 0.0000 | — |
| `T9_strand_sv` | 14% 1-strand motif + 20 kb inv + 10 kb ins | 9.1 | 6 | 0.991 | 133,104 | 1.07 | **0** | 45.0 | 0.0000 | — |

- **`T10_null_noise` (pure random noise):** **`0` bytes** (`0` contigs) in `0.34 s`.
- **`T10_order_invariance` (shuffled read order + random RC + 4 vs 16 threads):** **bit-exact identical** (`SHA-256 = 91fd0c3552899457...`).
- **Tetraploid haplotype completeness (`T4_tetraploid_hifi` / `T4_tetraploid_ont`):** mean hapmer completeness `98.4%` (min `96.0%`) on HiFi and `98.2%` (min `96.7%`, dup `1.00`) on ONT.

### 2. Real Public Genomes (6 Public Datasets, 32 Threads)

![CARINA Real & Blind Genomes](figures/fig2_real_and_blind.png)

| Dataset | Assembler | Time (s) | RAM (GiB) | Contigs | Total (Mb) | N50 | GF | NGA50 | Misasm | Ref QV | yak QV |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| E. coli HiFi (`ERR10905741`) | **CARINA v0.3.0** | 148.9 | 10.1 | 7 | 5.00 | 4.70 Mb | — | — | — | — | 57.4 |
|  | hifiasm | 63.9 | 16.7 | 3 | 4.95 | 4.70 Mb | — | — | — | — | $\infty$ |
|  | Flye | 174.3 | 1.7 | 3 | 4.92 | 4.70 Mb | — | — | — | — | 55.1 |
| E. coli ONT R10.4 (`ERR8958471`) | **CARINA v0.3.0** | 159.1 | 7.5 | 49 | 5.98 | 5.24 Mb | 0.999 | 1.11 Mb | 16 | 31.2 | — |
|  | Flye | 131.5 | 5.8 | 2 | 5.24 | 5.24 Mb | 1.000 | 2.73 Mb | 1 | 39.3 | — |
|  | hifiasm (`--ont`) | 61.9 | 16.7 | 4 | 5.39 | 5.29 Mb | 1.000 | 2.79 Mb | 2 | 38.5 | — |
| S. cerevisiae dip HiFi (`SRR13577847`) | **CARINA v0.3.0** | 245.5 | 10.3 | 191 | 27.56 | 433.2 kb | — | — | — | — | 49.0 |
|  | hifiasm (dip) | 73.7 | 16.8 | 116 | 27.75 | 468.9 kb | — | — | — | — | 57.4 |
|  | Flye | 260.5 | 4.9 | 452 | 20.72 | 76.1 kb | — | — | — | — | 39.8 |
| S. cerevisiae PE (`SRR4074258`) | **CARINA v0.3.0** | 68.4 | 9.1 | 841 | 11.60 | 46.8 kb | 0.918 | 43.0 kb | 7 | 27.3 | 38.2 |
|  | SPAdes | 217.4 | 20.9 | 1,906 | 11.67 | 72.4 kb | 0.931 | 65.6 kb | 9 | 27.3 | 38.0 |
|  | MEGAHIT | 37.7 | 0.5 | 949 | 11.60 | 35.7 kb | 0.928 | 32.5 kb | 32 | 27.4 | 38.0 |
| B. subtilis ONT (`SRR23725186`) | **CARINA v0.3.0** | 147.9 | 6.0 | 11 | 4.24 | 3.24 Mb | 0.968 | 3.21 Mb | 1 | 26.4 | — |
|  | Flye | 113.5 | 1.8 | 2 | 4.14 | 4.14 Mb | 0.968 | 2.16 Mb | 1 | 29.1 | — |
|  | hifiasm (`--ont`) | 30.4 | 16.7 | 56 | 2.27 | 46.1 kb | 0.499 | 0.5 kb | 0 | 23.7 | — |
| B. subtilis PE (`SRR27176209`) | **CARINA v0.3.0** | 34.9 | 5.6 | 97 | 4.06 | 122.2 kb | 0.894 | 45.0 kb | 30 | 19.3 | 35.6 |
|  | MEGAHIT | 28.8 | 0.3 | 258 | 4.13 | 146.7 kb | 0.875 | 45.9 kb | 32 | 19.1 | 44.3 |

### 3. Strictly Sealed Blind Holdouts (3 Never-Touched Public Isolates, 32 Threads)

Downloaded from ENA **after** binary `29056d9aecb3b722` was frozen and evaluated once with zero code changes afterward:

| Blind Holdout | Assembler | Time (s) | RAM (GiB) | Contigs | Total (Mb) | N50 | GF | NGA50 | Misasm | Ref QV | yak QV |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| S. aureus Illumina PE (`DRR250750`) | **CARINA v0.3.0** | 29.3 | 6.5 | 90 | 2.85 | 209.7 kb | 0.801 | 8.5 kb | 46 | 17.2 | 61.2 |
|  | SPAdes | 180.0 | 21.1 | 61 | 2.84 | 225.6 kb | 0.800 | 8.5 kb | 43 | 17.2 | 66.5 |
|  | MEGAHIT | 36.5 | 0.3 | 2,453 | 3.59 | 62.0 kb | 0.802 | 8.4 kb | 36 | 15.7 | 35.8 |
| S. aureus ONT (`DRR546397`) | **CARINA v0.3.0** | 116.9 | 5.6 | 7 | 2.96 | 2.90 Mb | 0.766 | 19.8 kb | 38 | 19.6 | — |
|  | Flye | 233.2 | 1.8 | 2 | 2.97 | 2.90 Mb | 0.766 | 20.3 kb | 37 | 19.4 | — |
|  | hifiasm (`--ont`) | 32.2 | 16.6 | 2 | 2.96 | 2.90 Mb | 0.758 | 19.2 kb | 38 | 19.4 | — |
| E. coli HiFi (`ERR13744133`) | **CARINA v0.3.0** | 114.3 | 8.5 | 7 | 5.37 | 2.86 Mb | — | — | — | — | 62.8 |
|  | hifiasm | 38.8 | 16.7 | 3 | 5.32 | 5.04 Mb | — | — | — | — | $\infty$ |
|  | Flye | 124.6 | 1.0 | 3 | 5.30 | 5.04 Mb | — | — | — | — | $\infty$ |

### 4. Scaling, Memory & Optional GPU Bethe-Hessian Parity

![CARINA Runtime, Memory & GPU Parity](figures/fig3_systems_and_gpu.png)

| Batched Bethe-Hessian Problem | CPU (`numpy`) | H100 CUDA (`torch`) | Speedup | Max $|\Delta\lambda|$ | $K_{\text{loc}}$ Parity |
|---|---:|---:|---:|---:|---:|
| `128 × (48×48)` | 99.1 ms | 133.2 ms | **0.74×** | `1.42e-14` | 100.0% |
| `512 × (64×64)` | 600.0 ms | 36.8 ms | **16.31×** | `1.95e-14` | 100.0% |
| `1,024 × (96×96)` | 2645.0 ms | 145.8 ms | **18.14×** | `2.75e-14` | 100.0% |

### 5. Trio/Duo Phasing & Native uBAM Verification (GIAB Ashkenazim Trio, 32 Threads)

Evaluated on two real human GIAB Ashkenazim Trio regions (`HG002` proband, `HG003` paternal, `HG004` maternal) using `yak trioeval` against identical `HG003`/`HG004` `k=31` yak databases:

#### GIAB Ashkenazim `chr20:10–15 Mb` (~2,000 parental markers/haplotype)

| Assembler / Mode | Cross-Hap Cuts | Hap1 Contigs (Mb) | Hap1 Switch | Hap1 Hamming | Hap2 Contigs (Mb) | Hap2 Switch | Hap2 Hamming |
|---|---:|---|---:|---:|---|---:|---:|
| **CARINA v0.4.0 (`proband_only`)** | 0 | 1 (5.06 Mb) | 1.64% | 26.10% | 1 (5.05 Mb) | 2.24% | 28.77% |
| **CARINA v0.4.0 (`duo_maternal`, experimental)** | 84,698 | 2 (6.02 Mb) | 5.32% | 29.79% | 3 (0.42 Mb) | 10.53% | 7.50% |
| **CARINA v0.4.0 (`duo_paternal`, experimental)** | 101,928 | 4 (5.33 Mb) | 1.84% | 27.72% | 7 (6.31 Mb) | 1.14% | 23.72% |
| **CARINA v0.4.0 (`full_trio`)** | 69,676 | 1 (5.05 Mb) | 1.48% | 1.26% | 1 (5.06 Mb) | 1.19% | 1.62% |
| `hifiasm` trio (`-1`/`-2`) | — | 2 (5.08 Mb) | 0.38% | 1.20% | 1 (5.06 Mb) | 0.47% | 0.90% |


#### GIAB Ashkenazim `chr20` CMRG (~1,000 parental markers/haplotype)

| Assembler / Mode | Cross-Hap Cuts | Hap1 Contigs (Mb) | Hap1 Switch | Hap1 Hamming | Hap2 Contigs (Mb) | Hap2 Switch | Hap2 Hamming |
|---|---:|---|---:|---:|---|---:|---:|
| **CARINA v0.4.0 (`proband_only`)** | 0 | 4 (2.10 Mb) | 1.88% | 19.73% | 2 (1.27 Mb) | 1.27% | 20.17% |
| **CARINA v0.4.0 (`duo_maternal`, experimental)** | 6,432 | 6 (3.10 Mb) | 0.58% | 17.16% | 4 (0.94 Mb) | 2.50% | 30.75% |
| **CARINA v0.4.0 (`duo_paternal`, experimental)** | 5,780 | 2 (0.92 Mb) | 0.38% | 19.67% | 5 (3.21 Mb) | 1.36% | 19.21% |
| **CARINA v0.4.0 (`full_trio`)** | 5,399 | 7 (1.69 Mb) | 0.63% | 7.53% | 5 (1.65 Mb) | 1.64% | 1.22% |
| `hifiasm` trio (`-1`/`-2`) | — | 2 (1.11 Mb) | 0.34% | 17.20% | 2 (1.06 Mb) | 1.11% | 2.40% |


- **Native uBAM parity:** Running `CARINA v0.4.0` on `HG002_cmrg_chr20.hifi.ubam` produces bit-exact identical combined, `hap1`, and `hap2` FASTAs compared to `HG002_cmrg_chr20.hifi.fastq.gz`.
- **Single-sample zero-regression proof:** With no parental reads supplied, `CARINA v0.4.0` matches frozen `v0.3.0` byte-for-byte (`0` byte diffs) across single-sample synthetic, real dev, and sealed blind holdout benchmarks.
- **Synthetic family phasing (`15×/hap` HiFi proband):** At `>= 0.10%` heterozygosity, full trio with either HiFi (`>= 6×/hap`) or Illumina `2×150` (`20×/hap`) parents achieves `<= 1.5%` wrong-parent mixing (`>= 98%` haplotype purity) across uniform, uneven-density, and half-identical ROH families; at `0.05%` heterozygosity, separation is seed-dependent depending on homozygous gap spacing. Single-parent duo mode is **experimental** (clean on 3 of 6 tested uniform `0.10%` families, while other runs emit `81%–97%` or up to `1.5×` sequence and can lose or duplicate sequence on real human regions as shown above).

## Key Internal Constants

CARINA exposes **zero user tuning knobs** on its CLI or Python API; the following fixed dimensionless internal constants are audited openly in `src/carina/`:

| Constant / Formula | Location | Value | Role |
|---|---|---|---|
| EM regime cap | `em_regime.hpp` | $M \in [1, 4]$ | Plain-BIC Gaussian mixture upper bound on $(\log L, \bar{Q})$ |
| Short-read null threshold | `carina_short_multik.hpp` | $c_{\text{null}} = 2$ ($\lambda_{\text{null}} < 0.05$) else $\lceil \lambda_{\text{null}} + 6\sqrt{\lambda_{\text{null}}} + 2 \rceil$, $N_{\ge c} < 100$ or mass $< 5\%$ | Poisson-tail random-noise abstention |
| Short-read local EC ratios | `carina_short_multik.hpp` | `loc_weak = max(2, r_med/15)`, `loc_confirm = max(3, r_med/4)` | Per-read local relative-coverage error correction |
| Short-read tip / bubble / cross-link | `carina_short_multik.hpp` | Tip $\le 2.5k$ (`max(200, 2.5k)` final); bubble $\le 20\%$ depth or span $> \mu + 2.5\sigma$; cross-link $8\times$ local ratio | De Bruijn graph simplification |
| Neighbor-degree outlier ratio | `carina_ec_poa.hpp` | `raw_med_occ >= 8 && nbs < 2`, or `nb_med_deg >= 12 && nbs < 0.25 * nb_med_deg` | Scale-free corrupted-read exclusion on final EC round |
| Strand-concordance G-test | `carina_ec_poa.hpp`, `bethe_potts_phase.hpp` | $G > 10.83$ with $\min(r_+, r_-) < 0.06$ or $\max > 5.0\min + 0.05$ | Filters strand-asymmetric variant calls (active on diploid HiFi yeast) |
| Post-EC minimum read length | `main.cpp` | `seq.size() >= 400` | Drops EC-cleared empty/stub reads before graph build |
| One-sided overhang MDL | `bethe_potts_phase.hpp` | `fl_one >= 4 && cl >= 4 && sp == 0` | Catches unspanned messy/adapter ONT overhangs |
| Second-haplotype span gate | `carina_phased_graph.hpp` | `dip_arm_bp * 50 >= hap1_len` ($\ge 2\%$ chain span) | Prevents single-bubble chromosome duplication (`R2`); omits $< 2\%$-span second chains |
| Bethe-Hessian bulk margin | `bethe_potts_phase.hpp` | $\lambda < -0.05$ (`-0.25` default in `gpu_bethe.py`) | Negative-eigenvalue local ploidy count $K_{\text{loc}} \in [1, 6]$ |
| Myers transitive fuzz | `carina_phased_graph.hpp` | `clamp(max(150, max_ext/10), 150, 1200)` RLE bp | Bidirected string-graph transitive reduction |
| Homopolymer width | `common.hpp`, `carina_ec_poa.hpp` | `uint16_t` (exact up to 65,000 bp) | Exact run-length preservation for long homopolymers |
| Trio/duo hap-mer $k$ & repeat ceiling | `trio_hapmer.hpp` | $k = 31$, $c_{\max} = \text{clamp}(3 \cdot \text{mode}, 12, 65000)$ | Canonical parent-unique marker extraction |
| Parental depth & identity checks | `trio_hapmer.hpp` | Occurrence-weighted median ($c \ge 2$) $\ge 12$ ($\sim 6\times$/hap); $\ge 0.5\%$ proband reads with $\ge 15$ hits when $\ge 1{,}000$ hap-mers | Exits code 2 on shallow ($\le 5\times$/hap) or grossly unrelated/wrong-locus parents |
| Hap-mer LLR & propagation | `trio_hapmer.hpp`, `carina_phased_graph.hpp` | $\varepsilon_h = 0.02$ ($3.89$ nats/SNP), 3 Jacobi rounds ($0.65$ damping, `phase_prob >= 0.75`), strict cut $|\text{LLR}| \ge 4.6$ on both reads, $K_{2,2}$/bridge $|\Delta\text{LLR}| \ge 2.0$, bubble/partition $|\text{LLR}| \ge 4.6$ | Neighbor-consistent parental phasing and junction/bridge/bubble locking |
| Duo Mendelian exclusion (experimental) | `trio_hapmer.hpp` | $\ge 15$ non-supplied-parent 31-mers vs $0$ inside shared overlap ($\pm 45$ bp margin), $\ge 2$ opposing votes; duo partition density $\ge 0.5\times$ sister | Active cross-parental cutting and supplied-parent assignment from 1 parent |
| Diploid contig partitioning | `trio_hapmer.hpp` | FracMinHash $1/64$ ($k=31$), sister containment $\ge 0.15$ | Own-marker-first separation and symmetric `_hom` emission for unpaired contigs |

## Honest Limitations

1. **Real single-tech ONT contiguity and base QV vs specialists:** On `R2_ecoli_ont_r10`, `CARINA v0.3.0` recovers the full `5.24 Mb` chromosome (`5.98 Mb`, `49` contigs, `16` misassemblies, QV `31.2`, down from `145` contigs / `10.79 Mb` / `51` misassemblies in v0.2.0), still behind `Flye` (`2` contigs, QV `39.3`) and `hifiasm --ont` (`4` contigs, QV `38.5`). On `R6_bsubtilis_ont`, `CARINA` reaches `11` contigs / `4.24 Mb` (`1.02×`) and `3.21 Mb` NGA50 (exceeding `Flye`'s `2.16 Mb`) with `1` misassembly, though `Flye` reaches higher N50 (`4.14` vs `3.24 Mb`) and QV (`29.1` vs `26.4`). On blind `B2_saureus_ont` (`DRR546397`), `CARINA` reaches `7` contigs, `2.96 Mb`, `2.90 Mb` N50, and QV `19.6` (matching `Flye` `2.90 Mb` / QV `19.4` in half the runtime). High-error older ONT chemistry or severely chimeric libraries can still exhibit residual `1.3×–3.4×` duplication on uncollapsed repeat bubbles (e.g., earlier `SRR37684257` emitted `10.0 Mb` for a `2.9 Mb` genome).
2. **Real diploid HiFi (`R4`) and bacterial HiFi (`R1`, `B3`) vs `hifiasm`:** On `R4_yeast_dip_hifi`, `CARINA` reaches `433.2 kb` N50 / `yak QV 49.0` in `191` contigs (compared to `446.9 kb` / `168` contigs in v0.2.0, while reference NGA50 rises `291 -> 292 kb`) vs `hifiasm (dip)` `468.9 kb` / `57.4` in `116` contigs (while staying `4.3×` more contiguous than `Flye` `76.1 kb`). On `R1_ecoli_hifi`, `CARINA` matches `hifiasm`/`Flye` on `4.70 Mb` N50 with `7` contigs (`yak QV 57.4` vs `$\infty$`); on blind `B3_ecoli_hifi` (`ERR13744133`), `CARINA` emits `7` contigs (`N50 2.86 Mb`, `yak QV 62.8`) vs `hifiasm`/`Flye` (`3` contigs, `5.04 Mb` N50, `$\infty$`).
3. **Real short-read contiguity, intermediate-het diploids, minor strains & circular overlap:** On `R5_yeast_illumina`, `CARINA` (`N50 46.8 kb`, `7` misassemblies) beats `MEGAHIT` (`35.7 kb`, `32` misassemblies) and uses `3.2×` less time than `SPAdes` (`72.4 kb` N50). On `R7_bsubtilis_ill`, `CARINA` matches `MEGAHIT` on NGA50 (`45.0 kb` vs `45.9 kb`) with `2.7×` fewer contigs while trailing `MEGAHIT` on raw N50 (`122.2` vs `146.7 kb`). On blind `B1_saureus_ill` (`DRR250750`), `CARINA` reaches `209.7 kb` N50 (`3.4×` `MEGAHIT`, within `7%` of `SPAdes` `225.6 kb` in `6.1×` less time and `3.3×` less RAM). Intermediate-heterozygosity short-read diploids (`~0.5%–1.5%`, or `2%` at `15×/hap` / short `250 bp` inserts / single-end) sit in the physical insert-span phasing transition (`N50 ~0.6–14 kb`), minor strains below `20%` relative abundance within `12%` divergence are merged by the `20%` bubble rule, short-read circular replicons retain their $(k-1)$ terminal wrap overlap in FASTA and report `n_circular: 0` in stats JSON, and deep noisy short-read regimes (`3,000×–10,000×` at `1%–2%` errors) can retain 2–6 short residual error contigs alongside the full genome.
4. **Genome scale & memory ceiling:** The largest genome benchmarked with `CARINA v0.3.0` is `12 Mb` (`S. cerevisiae`); `5 Mb` bacterial HiFi requires `~10 GiB` RAM. Full `3.1 Gb` diploid human whole-genome assembly is not supported by the current in-memory v0.3.0 engine and requires dedicated external-memory sharded indexing.
5. **Pre-freeze development blind check (`blind_v08`) & edge trade-offs:** An earlier three-isolate download (`blind_v08`: `DRR250738`, `DRR546376`, `ERR13744128`) was fetched prior to the final v0.3.0 source freeze and superseded by the strictly post-freeze `blind_v09` isolates above (the frozen v0.3.0 binary gives `9` contigs / `2.94 Mb` on `DRR546376` ONT and `6` contigs / `4.77 Mb` N50 on `ERR13744128` HiFi). Additional measured edge trade-offs: a diploid chain whose heterozygous bubbles span `< 2%` of total chain length is emitted as one copy (Step 6.5 gate, observed active on `R2` alone among tested genomes); a very thin replicon below `~3×` beside a `60×` replicon loses coverage (`2×` beside `60×`: `87% -> 67%`, while `>= 3×` stays within 2 points); and an `8×` minor strain beside a `60×` strain at `1%` divergence drops `68% -> 52%`.
6. **Tetraploid contiguity & CLI/I/O notes:** On `T4_tetraploid_hifi`, `CARINA` recovers `98.4%` mean (`96.0%` min) hapmer completeness with `0` misassemblies (`NGA50 95.2 kb`) vs `hifiasm` (`238 kb`). Unwritable `--gfa` or `--stats` paths warn without failing assembly, plain uncompressed FASTQ files truncated mid-record are parsed up to the last complete record (truncated `.gz` fails loudly with exit code `2`), and single-read inputs emit an empty FASTA with exit code `0`.

7. **Trio phasing, experimental duo phasing, BAM inputs & haplotype partitioning:** Trio/duo hap-mer phasing requires a **long-read** proband (short-read-only child with parents exits with code `2`) and parental k-mer depth of at least `~6×/hap` (`>= 12×` diploid occurrence-weighted 31-mer median; `<= 5×/hap`, grossly unrelated/wrong-locus, empty, missing, or corrupt parental files exit with code `2`; an unrelated parent from the same species sharing chance variants can still pass above `0.5%` and yield an unbalanced or empty haplotype file, and single-parent duo mode does not check parental identity). Native BAM/uBAM ingestion supports long reads only (short-read BAM exits with code `2`). On `chr20:10–15 Mb`, `CARINA` full trio matches `hifiasm` trio closely on Hamming error (`1.26% / 1.62%` vs `1.20% / 0.90%`) in `1 + 1` contigs (`5.05 / 5.06 Mb`) while trailing on switch rate (`1.48% / 1.19%` vs `0.38% / 0.47%`) and runtime; on `CMRG`, `CARINA` reaches `7.53% / 1.22%` Hamming (`1.69 / 1.65 Mb`). Below `0.10%` heterozygosity (`0.05%`), full-trio separation is seed-dependent depending on homozygous gap lengths, and noisy `~5%`-error ONT-like long-read children can emit `23%–101%` extra sequence with partial mixing (full trio is recommended for HiFi-accuracy long-read children, not high-error ONT children). **Single-parent duo mode (`--maternal` or `--paternal` alone) is experimental:** it can either lose sequence (e.g., mother-only on `chr20:10–15 Mb` emits `6.44 Mb` of `10.1 Mb`) or emit excess sequence (`> 1.0×` to `1.5×`) with higher Hamming/switch error on real human regions, long identical stretches, and noisy reads (see tables above). Calling `--out-hap1`/`--out-hap2` without parents on short reads 2-colors contigs by homology without long-range linkage.

## Citation & License

MIT License — `Copyright (c) 2026 Alexander Tarashansky, OpenEvidence`. See [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff).
