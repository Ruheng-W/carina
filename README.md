# CARINA


https://github.com/user-attachments/assets/8e872319-a225-4d9e-a840-8d3d904ec90f

**Zero-tuning, haplotype-resolved *de novo* genome assembly unifying short reads, PacBio HiFi, Oxford Nanopore (ONT), and unlabeled hybrid mixtures under one C++20/OpenMP core.**

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/carina/blob/main/paper/CARINA.pdf)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

CARINA eliminates user-facing platform flags (`--hifi`, `--ont`, `--illumina`), manual k-mer schedules, and manual ploidy/coverage CLI arguments. Given raw FASTQ/FASTA input (plain or `.gz`, single-end or paired-end), it infers read length/error regimes, physical-strand overdispersion, local allelic multiplicity ($K_{\text{loc}} \in \{1,\dots,6\}$), and coverage scale directly from the data.

> **Wording note:** CARINA exposes **zero user-facing algorithmic tuning knobs** (only `--threads` for CPU parallelism), while retaining fixed internal statistical thresholds, syncmer/randstrobe geometry, and memory/runtime scaling caps. The primary internal constants across active modules are summarized in [Key Internal Constants](#key-internal-constants) below.

---

## Architecture Overview

1. **Lossless Dual-Channel Run-Length Encoding & Canonical Ordering:** Reads are loaded with strict `zlib` streaming (returning exit code `2` on missing, mismatched, truncated `.gz`, or unwritable output FASTA paths), canonicalized lexicographically with exact physical sequencing strand tracking (`flipped_canon`), and verified **bit-exact across read order, reverse-complement orientation, and thread count** (`tests/test_carina.py`).
2. **Data-Driven Short-Read Engine (`carina_short_multik.hpp`):** For short-read-only streams below the 605 bp geometric randstrobe span, CARINA keeps the global k-mer cut-off at the noise floor (`min_solid_k0 = 2`, preserving lower-depth replicons alongside high-copy plasmids), applies Poisson-tail random-DNA null testing, and combines per-read median-relative solid-$k$-mer error correction (`loc_weak = max(2, r_med / 15)`, `loc_confirm = max(3, r_med / 4)`) with local sibling-relative bubble/cross-link pruning and graph-scale tip clipping (verified across 49/50 cells of a 100×–20,000× × 0.1%–2.0% error grid plus 2:1–667:1 unequal-depth mixtures). An occurrence-weighted median sizes the odd multi-$k$ escalation ladder ($k_0 \dots k_{\max} \le 251$), followed by empirical insert-size linkage-based unphasable bubble compaction, `exSPAnder`-style multi-hop paired-end threading, and single-pass local overlap gap closure.
3. **Unified Long & Unlabeled Hybrid Engine (`carina_ec_poa.hpp` + `carina_phased_graph.hpp`):**
   - **Stage A (EM + BIC Mixture):** Plain standard BIC partitions read length/quality distributions into up to 4 latent regimes without platform flags.
   - **Stage B (2-Round Haplotype-Aware Windowed POA Read Error Correction):** Depth-invariant canonical closed-syncmer (`k=15, s=5`) chaining, physical-strand-stratified untrimmed Beta-Binomial EM (`phi_bb`) SNP screening with $\pm 2$ RLE indel masking and 5-bp MNP collapse, coalescent-sibling multi-site LLR phasing, and banded affine-gap DAG Partial-Order Alignment (POA) consensus over homopolymer-safe windows.
   - **Stage C (Containment-First High-Depth Phased String Graph):** Linear-time canonical 21-mer closed-syncmer windowed saturation filtering (scaling cleanly from 10× to 6,000×+ depth), bidirected Myers-style transitive reduction with adaptive overlap fuzz, linear-time Onodera superbubble decomposition (up to 64 unitigs), homology-certified diploid/polyploid chain unzipping, unambiguous spanning-read repeat unrolling, and Booth canonical circular closure.
   - **Stage D (Haplotype-Partitioned Windowed DAG POA Contig Polishing):** Strict MAP competitive raw-read mapping onto assembled contigs and windowed DAG POA consensus polishing with uncapped homopolymer median decoding (verified exact through 120 bp runs).
4. **Standalone Batched CUDA Bethe-Hessian Module (`carina.gpu_bethe`):** Optional PyTorch CUDA batched eigensolver inspired by CARINA's weighted Bethe-Hessian spectral rank (testing NumPy CPU vs CUDA parity on batched $K \in \{1..4\}$ coupling matrices; standalone Python API, not invoked inside `carina_core`).

---

## Quick Start

```bash
pip install carina-asm
# Optional GPU support for standalone carina.gpu_bethe:
pip install "carina-asm[gpu]"
```

```bash
# Single-file input (PacBio HiFi, ONT, or unlabeled hybrid mix — zero technology flags)
carina assemble --reads reads.fastq.gz --out assembly.fa --gfa assembly.gfa --threads 16

# Paired-end short reads (Illumina)
carina assemble -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -o assembly.fa --gfa assembly.gfa -t 16
```

```python
from carina import assemble

result = assemble(reads="reads.fastq.gz", out_fasta="assembly.fa", out_gfa="assembly.gfa", threads=16)
print(result.n_contigs, result.total_bp, result.n50, result.n_circular)
```

---

## Benchmarks

Every CARINA v0.2.0 row below was produced from **one single SHA-256-verified binary** (`0dc0fd5e3d8e2031992fed363ce4fd32199daaa41742b22c2f92868030792bb1`, compiled with `-Wall -Wextra -Werror`, zero technology flags) and compared head-to-head against real installed `hifiasm` (v0.25.0), `Flye` (v2.9.6), `SPAdes` (v4.1.0), and `MEGAHIT` (v1.2.9). Every number in the tables and figures below is generated programmatically from [`benchmarks/`](benchmarks/).

### 1. Multi-Regime Adversarial Ground-Truth Suite (14 Development Stress Tests)

![Multi-regime adversarial ground-truth benchmarks](figures/fig1_unified_adversarial.png)

| Case | Regime / Architecture | Time (s) | Contigs | GF | NGA50 (bp) | Dup | Mis | QV | Switch Err | Circular |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `T1_hifi` | Haploid circular + 8 kb/4 kb repeats (HiFi) | 9.8 | 2 | 1.000 | 426,000 | 1.00 | **0** | 60.0 | 0.0000 | 2/2 |
| `T1_ont` | Haploid circular + repeats (4% ONT) | 19.3 | 2 | 1.000 | 426,000 | 1.00 | **0** | 56.6 | 0.0000 | 2/2 |
| `T1_illumina` | Haploid circular + repeats (150 bp PE) | 3.2 | 9 | 0.971 | 70,226 | 1.00 | **0** | 60.0 | 0.0000 | 0/2 |
| `T2_lowcov_ont_dip` | Low-cov diploid (8×/hap, 4.5% ONT) | 4.2 | 2 | 0.932 | 219,108 | 1.00 | **0** | 31.3 | 0.0160 | — |
| `T3_highhet_short_dip` | High-het 3% diploid (150 bp PE) | 2.2 | 15 | 0.999 | 51,738 | 1.00 | **0** | 60.0 | 0.0001 | — |
| `T4_tetraploid_hifi` | Tetraploid `ABCD`/`AAAB`/`AABB` (HiFi) | 14.4 | 6 | 0.691 | 95,224 | 1.24 | **0** | 48.4 | 0.0017 | — |
| `T4_tetraploid_ont` | Tetraploid `ABCD`/`AAAB`/`AABB` (ONT) | 27.7 | 5 | 0.730 | 97,770 | 1.00 | **0** | 37.0 | 0.0003 | — |
| `T5_unlabeled_3way` | Unlabeled Illumina + HiFi + ONT mix | 14.0 | 4 | 0.990 | 246,584 | 1.00 | **0** | 45.6 | 0.0020 | — |
| `T6_uneven_plasmid` | Uneven 20×/300×/500× chr + plasmid + org | 10.4 | 3 | 1.000 | 350,000 | 1.00 | **0** | 60.0 | 0.0000 | 3/3 |
| `T7_segdup_trisomy` | 20 kb 99.6% segdup + trisomy (HiFi) | 10.8 | 3 | 0.992 | 288,434 | 1.00 | **0** | 48.8 | 0.0000 | — |
| `T8_chimera_unlinked` | 1% chimeras + 30 kb unlinked repeat (HiFi) | 6.6 | 5 | 0.978 | 100,799 | 1.06 | **0** | 49.0 | 0.0000 | — |
| `T9_strand_sv` | 14% 1-strand motif + 20 kb inv + 10 kb ins | 9.2 | 6 | 0.991 | 133,104 | 1.07 | **0** | 45.0 | 0.0000 | — |
| `T10_null_noise` | Pure random noise reads | 0.4 | **0** | — | — | — | **0** | — | — | **0 bytes** |
| `T10_order_invariance` | Shuffled + RC reads (16t vs 4t) | 38.5 | 2 | — | — | — | **0** | — | — | **Bit-exact** |

*\*On `T4_tetraploid_*`, canonical unitigs emit shared blocks once with dosage tags (`c=2`/`c=3`), so primary-alignment GF reflects unique-block coverage while unique-hapmer completeness is **98.4% mean (96.0% min)** on `T4_tetraploid_hifi` and **98.2% mean (96.7% min)** on `T4_tetraploid_ont`.*

### 2. Real Public Genomes (Dev) & Brand-New Strictly Sealed Blind Holdouts

![Real public genomes and strictly sealed blind holdouts](figures/fig2_real_and_blind.png)

| Dataset | Split | Tool | Time (s) | Peak RSS (GiB) | Contigs | Total (Mb) | N50 | Ref GF | Ref NGA50 | Mis | Ref QV | yak QV |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| *E. coli* HiFi (`ERR10905741`) | Dev | **CARINA v0.2** | 162.5 | 10.1 | 7 | 5.00 | 4.70 Mb | — | — | — | — | 56.0 |
| *E. coli* HiFi (`ERR10905741`) | Dev | `hifiasm` | 91.6 | — | 3 | 4.95 | 4.70 Mb | — | — | — | — | $\infty$ |
| *E. coli* HiFi (`ERR10905741`) | Dev | `Flye` | 198.3 | — | 3 | 4.92 | 4.70 Mb | — | — | — | — | $\infty$ |
| *E. coli* ONT R10.4 (`ERR8958471`) | Dev | **CARINA v0.2** | 138.4 | 7.8 | 145 | 10.79 | 1.46 Mb | 0.998 | 568.3 kb | 51 | 30.0 | — |
| *E. coli* ONT R10.4 (`ERR8958471`) | Dev | `Flye` | 135.1 | — | 2 | 5.24 | 5.24 Mb | 1.000 | 2.76 Mb | 1 | 39.3 | — |
| *E. coli* ONT R10.4 (`ERR8958471`) | Dev | `hifiasm --ont` | 73.5 | — | 4 | 5.39 | 5.29 Mb | 1.000 | 2.79 Mb | 2 | 38.5 | — |
| *S. cerevisiae* dip HiFi (`SRR13577847`) | Dev | **CARINA v0.2** | 234.7 | 10.3 | 168 | 28.10 | 446.9 kb | — | — | — | — | 48.4 |
| *S. cerevisiae* dip HiFi (`SRR13577847`) | Dev | `hifiasm` (dip) | 121.5 | — | 116 | 27.75 | 468.9 kb | — | — | — | — | 57.4 |
| *S. cerevisiae* dip HiFi (`SRR13577847`) | Dev | `Flye` | 298.6 | — | 435 | 20.29 | 78.0 kb | — | — | — | — | 40.8 |
| *S. cerevisiae* Illumina (`SRR4074258`) | Dev | **CARINA v0.2** | 79.1 | 9.0 | 841 | 11.60 | 46.8 kb | 0.918 | 43.0 kb | 7 | 27.3 | 38.2 |
| *S. cerevisiae* Illumina (`SRR4074258`) | Dev | `SPAdes` | 250.2 | — | 1,906 | 11.67 | 72.4 kb | 0.931 | 65.6 kb | 9 | 27.3 | 38.0 |
| *S. cerevisiae* Illumina (`SRR4074258`) | Dev | `MEGAHIT` | 47.5 | — | 949 | 11.60 | 35.7 kb | 0.928 | 32.5 kb | 32 | 27.4 | 38.0 |
| *B. subtilis* ONT (`SRR23725186`) | Dev | **CARINA v0.2** | 176.7 | 6.0 | 70 | 5.43 | 1.55 Mb | 0.968 | 1.53 Mb | 2 | 25.5 | — |
| *B. subtilis* ONT (`SRR23725186`) | Dev | `Flye` | 132.8 | 3.1 | 2 | 4.14 | 4.14 Mb | 0.968 | 2.59 Mb | 1 | 29.1 | — |
| *B. subtilis* ONT (`SRR23725186`) | Dev | `hifiasm --ont` | 46.4 | 16.7 | 56 | 2.27 | 46.1 kb | 0.499 | 0.5 kb | 0 | 23.7 | — |
| *B. subtilis* Illumina (`SRR27176209`) | Dev | **CARINA v0.2** | 48.8 | 5.8 | 97 | 4.06 | 122.2 kb | 0.894 | 45.0 kb | 30 | 19.3 | 35.6 |
| *B. subtilis* Illumina (`SRR27176209`) | Dev | `MEGAHIT` | 29.6 | 0.5 | 258 | 4.13 | 146.7 kb | 0.875 | 45.9 kb | 32 | 19.1 | 44.3 |
| *S. aureus* Illumina (`DRR107218`) | **Blind** | **CARINA v0.2** | 32.1 | 4.9 | 73 | 2.78 | 214.1 kb | 0.868 | 29.1 kb | 35 | 21.3 | 59.8 |
| *S. aureus* Illumina (`DRR107218`) | **Blind** | `MEGAHIT` | 35.9 | 3.2 | 4,167 | 4.09 | 47.5 kb | 0.889 | 25.2 kb | 35 | 16.9 | 32.1 |
| *S. aureus* ONT (`SRR37684257`) | **Blind** | **CARINA v0.2** | 134.1 | 7.0 | 1,737 | 13.52 | 41.3 kb | 0.841 | 25.2 kb | 166 | 12.4 | — |
| *S. aureus* ONT (`SRR37684257`) | **Blind** | `Flye` | 95.0 | 3.2 | 93 | 4.80 | 127.4 kb | 0.815 | 14.2 kb | 35 | 14.1 | — |
| *S. aureus* ONT (`SRR37684257`) | **Blind** | `hifiasm --ont` | 39.8 | 16.7 | 4 | 2.91 | 2.85 Mb | 0.803 | 13.8 kb | 49 | 18.1 | — |
| *E. coli* HiFi (`ERR13744115`) | **Blind** | **CARINA v0.2** | 133.7 | 7.8 | 3 | 5.25 | 5.09 Mb | — | — | — | — | 58.7 |
| *E. coli* HiFi (`ERR13744115`) | **Blind** | `hifiasm` | 49.8 | 16.7 | 2 | 5.26 | 5.09 Mb | — | — | — | — | $\infty$ |
| *E. coli* HiFi (`ERR13744115`) | **Blind** | `Flye` | 131.7 | 3.2 | 2 | 5.22 | 5.07 Mb | — | — | — | — | $\infty$ |

*Notes:*
- *The three **Blind** rows (`DRR107218`, `SRR37684257`, `ERR13744115`) were strictly sealed and evaluated **once** on the frozen v0.2.0 binary (`0dc0fd5e3d8e2031`). On `B1_saureus_ill` (`DRR107218`), `CARINA` is compared against `MEGAHIT` (`SPAdes` was not run on `B1`).*
- *Bacterial RefSeq alignments (`R6`, `R7`, `B1`, `B2`) compare field isolates against a reference strain (`B. subtilis` 168 or `S. aureus` NCTC 8325), so isolate-vs-reference structural variants appear in `Mis` for all assemblers (`CARINA`, `MEGAHIT`, `Flye`, `hifiasm`). On `R1`, `R4`, and `B3`, no isolate reference genome exists, so base accuracy is measured via `yak qv` against the reads.*

### 3. Systems Scaling & H100 CUDA Bethe-Hessian Parity

![Systems performance and H100 CUDA Bethe-Hessian parity](figures/fig3_systems_and_gpu.png)

On `NVIDIA H100 80GB HBM3` (`benchmarks/gpu_bethe_parity.json`), `carina.gpu_bethe.bethe_hessian_spectral_rank_batch` matches its NumPy CPU reference on 100% of batched $K \in \{1,2,3,4\}$ coupling matrices (`max |Δλ| = 2.75e-14`) with up to **18.1× speedup** at $B=1024, N=96$ (while $B=128, N=48$ is faster on CPU due to kernel launch overhead).

---

## Honest Limitations (v0.2.0)

1. **Real ONT fragmentation, total-length bloat, and QV (`R2`, `R6`, `B2`):** Without post-hoc shard pruning or platform-trained polishing models, real ONT runs still emit uncollapsed residual shards alongside megabase contigs: `R2` emits 145 contigs / 10.79 Mb / N50 1.46 Mb / 51 misassemblies / QV 30.0 (vs `Flye` 2 contigs / 5.24 Mb / 5.24 Mb N50 / 1 misassembly / QV 39.3); `R6` emits 70 contigs / 5.43 Mb / N50 1.55 Mb / 2 misassemblies (vs `Flye` 2 contigs / 4.14 Mb); and on noisy blind `B2` (`SRR37684257`, where `Flye` also fragments to 93 contigs / 127.4 kb N50), `CARINA` emits **1,737 contigs / 13.52 Mb / N50 41.3 kb / 166 misassemblies / QV 12.4** vs `hifiasm --ont` (4 contigs / 2.91 Mb / 2.85 Mb / QV 18.1), though CARINA recovers higher GF (`0.841` vs `0.815`–`0.803`) and NGA50 (`25.2 kb` vs `14.2 kb`).
2. **Real short-read contiguity, intermediate-heterozygosity diploids, and minor-strain merging (`R5`, `R7`, `B1`):** With single-pass local gap closure, `CARINA` exceeds `MEGAHIT` on `R5` (46.8 kb vs 35.7 kb, 7 vs 32 misassemblies) and blind `B1` (214.1 kb / NGA50 29.1 kb / yak QV 59.8 vs `MEGAHIT` 47.5 kb / NGA50 25.2 kb / yak QV 32.1), while trailing `SPAdes` on `R5` (`72.4 kb` N50) and trailing `MEGAHIT` on `R7` N50 (122.2 kb vs `146.7 kb`, with matched NGA50 `45.0 kb` vs `45.9 kb` and fewer contigs `97` vs `258`). On diploid short reads at intermediate heterozygosity (`~0.5%–1.5%`), where SNP spacing approaches the paired-end insert span, contiguity drops (`~0.6–14 kb` N50 depending on insert size, depth, and paired vs single-end reads) between collapsed low-het (`<= 0.25%`) and phased high-het (`>= 2%`). In mixed-strain short-read samples, a minor strain at `< 20%` relative abundance within `< 12%` sequence divergence of a dominant strain is merged into the dominant strain by the Bayesian error-bubble rule (`f < 0.20`).
3. **Real HiFi contig count / `yak QV` (`R1`, `R4`, `B3`) and tetraploid HiFi (`T4`):** `CARINA` matches `hifiasm`/`Flye` on chromosome N50 for `R1` (`4.70 Mb`) and blind `B3` (`5.09 Mb` vs `Flye` `5.07 Mb` and `hifiasm` `5.09 Mb`, 3 contigs vs 2) and stays within 5% of `hifiasm` on diploid yeast `R4` (`446.9 kb` vs `468.9 kb`), while trailing on `yak QV` (`56.0` vs `$\infty$` on `R1`; `48.4` vs `57.4` on `R4`; `58.7` vs `$\infty$` on `B3`) and on synthetic `T4_tetraploid_hifi` NGA50 (`95.2 kb` vs `hifiasm` `237.7 kb`).
4. **Regime mixture granularity & long-range phasing:** Plain BIC on heterogeneous real single-technology length/Q distributions commonly partitions reads into the cap of 4 sub-regimes (handled uniformly by the long-read engine); unspanned homozygous stretches longer than read length are joined as canonical pseudo-haplotypes rather than phased via Hi-C or trio data.
5. **Memory & gigabase scaling:** Peak RAM across 3–12 Mb microbial/yeast genomes is **4.9–10.3 GiB** (lower than `hifiasm`'s `16.7 GiB` on bacterial HiFi/ONT, higher than `Flye`'s `3.2 GiB` and `MEGAHIT`'s `0.5–3.2 GiB`). Gigabase-scale mammalian assembly will require out-of-core indexing in future releases.
6. **GFA output scope:** `--gfa` exports valid GFA v1.0 contig segments (`S`) and circular self-links (`L`), not unresolved inter-contig unitig junctions; short-read stats JSON currently reports `n_circular: 0`.

---

## Key Internal Constants

The primary fixed internal constants across CARINA's active modules are summarized below (documenting the main algorithmic/statistical parameters rather than enumerating every loop bound or literal in source):

| Module | Parameter(s) | Value | Role |
|---|---|---|---|
| `main.cpp`, `em_regime.hpp` | `GEOM_SPAN_BP`, `max_M`, min component size | `605 bp`, `4`, `10` reads | Geometric randstrobe dispatch; plain-BIC EM regime cap |
| `carina_short_multik.hpp` | Global noise floor, Poisson null, local read EC | `min_solid_k0 = 2`, $c \ge 2$ ($\lambda_{\text{null}} < 0.05$) else $\lceil \lambda_{\text{null}} + 6\sqrt{\lambda_{\text{null}}} + 2 \rceil$, `loc_weak = max(2, r_med / 15)`, `loc_confirm = max(3, r_med / 4)` | Noise floor, scale-invariant null test, and per-read median-relative EC |
| `carina_short_multik.hpp` | Multi-$k$ bounds, graph cleaning, linkage collapse | $k \in [21, 251]$ (occurrence-median ladder), tip `<= 2*k+10`, error bubble `f < 0.20` & `LLR < -4.605`, cross-link `>= 8*cov_u`, flank $> \mu + 2.5\sigma$, `k_loc = 21` | Multi-$k$ ladder, graph cleaning, linkage bubble compaction, single-pass gap closure |
| `carina_ec_poa.hpp` | Closed syncmer `(k, s)`, posting cap, POA windows | `(15, 5)`, `K_POST = 96`, `512 bp` (`100 bp` ovl) | Depth-invariant sketching and windowed affine-gap DAG POA |
| `carina_ec_poa.hpp` | Indel mask, MNP collapse, HP Bayes range | `±2` RLE (`15%`), `<= 5` RLE, calibrated `L in [4..8]` (applied `<= 12`) | Haplotype-preserving SNP screen and homopolymer calibration |
| `carina_phased_graph.hpp` | Saturation syncmer `(K, S)`, `sat_cap`, superbubble cap | `(21, 7)`, `70`, `64` unitigs, `outer < 80` | High-depth containment-first graph & Onodera superbubble cleaning |
| `carina_phased_graph.hpp` | Dominated chord, repeat unroll, flank homology | `0.75/0.80`, `>= 2` spans & `>= 4×`, `15-mer sim >= 0.20` | Graph simplification and homologous bridge resolution |
| `bethe_potts_phase.hpp` | Bethe `K_loc` cap, strand G-test, reciprocal cut | `K <= 6`, `G > 10.83`, `min_mm >= 2, p < 0.45, sumJ < -3.0` | Physical-strand phasing primitives used by `carina_phased_graph.hpp` |
| `gpu_bethe.py` | `tanh` clip, bulk margin, cross-cut threshold | `0.96`, `-0.05`, `-0.25`, up to `8` modes | Standalone batched CPU/CUDA Bethe-Hessian spectral solver |

---

## Citation

If you use CARINA, please cite [`CITATION.cff`](CITATION.cff) (MIT License, Copyright (c) 2026 Alexander Tarashansky, OpenEvidence).
