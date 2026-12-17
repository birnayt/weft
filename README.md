# WEFT

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/weft/blob/main/paper/WEFT.pdf)
https://github.com/user-attachments/assets/fc64da76-7541-46c2-b06d-e159f8dc4e75

**Unified Zero-Tuning, Flagship-Scale De Novo and Reference-Guided Isoform Transcriptome Assembler**

WEFT (`weft-asm`) assembles full-length transcript isoforms across **short reads (Illumina paired-end/single-end)**, **long reads (PacBio Iso-Seq / ONT cDNA & direct RNA)**, **hybrid short+long datasets**, and **UMI-tagged single-cell RNA-seq** using **one unified streaming C++20/OpenMP inference engine**—operating seamlessly both **with a reference genome (streaming coordinate-ordered BGZF/BAM front-end with `.fai` on-demand FASTA indexing)** and **de novo (streaming multi-pass canonical Bloom + depth-invariant cardinality $k$)** with **zero tuning knobs** (no dataset-specific FPKM, TPM, coverage, or $k$-mer flags), optional **`-G` reference annotation guidance**, native C++ **joint Poisson-Multinomial EM cross-cell phasing + Empirical-Bayes MAP-EM sparse cell-by-isoform matrix output (`--cell-matrix`)**, and direct integration with [**PARALLAX**](https://pypi.org/project/parallax-align/) (`pip install parallax-align`) for zero-reference protein annotation. *(Note: the linked PDF preprint `paper/WEFT.pdf` documents the v0.2.0 architecture; v0.5.0 builds on v0.4.0's streaming reference/de novo engines with the exact partition-of-unity geometric fragment-length kernel, multi-channel hybrid separation, consistent Gamma-Poisson NB-MM-EM with active Fisher-Laplace NML, validated-bundle singleton canonical admission, strand-specific spliced-exon-excluded Q25 local background, Phred `MAPQ`/`NH` weighting, and joint Poisson-Multinomial EM cross-cell phasing summarized below.)*

---

## Core Architecture (v0.5.0)

1. **Flagship-Scale Streaming Reference Engine:**
   - **Pass 1 (`O(1)`-RAM Library Calibration):** Streams the BAM once to measure library strandedness, global library-wide splice-motif spectrum, per-chromosome 1-kb unspliced coverage bins (plus strand-specific unspliced bins and a 1-bit spliced-exon mask powering ONE continuous strand-specific, spliced-exon-excluded $\pm 10$ kb flanking lower-quartile (`Q25`) background law for single-exon loci—recovering `1,000/1,000` single-exon genes on intron-poor genomes while keeping strictly `0` FPs on full-chrom, partial-45%-carpet, multi-chrom empty-scaffold, and GT-AG-gap nulls), and library read-length distribution. Unsorted (e.g. queryname-sorted) BAMs are detected automatically and coordinate-sorted cleanly via `pysam.sort`.
   - **Pass 2 (Streaming Coordinate Bundles + `.fai` On-Demand FASTA):** Streams coordinate-sorted single- or multi-BAM alignments in bounded `<= 262K`-read batches using exact BAM `pnext`/`mref` paired-end mate bounds, compact 64-bit `qname` hashes, interned cell IDs, 2-bit packed UMIs, `CG:B:I` long-CIGAR (`> 65,535` ops) decoding, Phred `MAPQ`/`NH` fractional mapping-probability weighting (`min(1/NH, 1 - 10^(-MAPQ/10))`), per-BAM 16-bin empirical fragment-length calibration ($F_m(f)$), and one-chromosome-at-a-time `.fai` FASTA fetching (with seamless gzipped `.fa.gz` support).
   - **Post-Validation Connected-Component Splitting:** Splits raw coordinate bundles into exact post-validation connected components with strictly unique sequential per-chromosome locus IDs, so a single chimeric/read-through alignment spanning an entire chromosome never fuses loci or hits iteration ceilings (`4,000/4,000` genes in `0.61s` with per-component `valid_introns` slicing).
2. **Error-Rate-Calibrated Splice Consolidation, Optional `-G` Guidance & Decay-Calibrated Kirchhoff Alt-TSS/TES:** Splice junctions consolidate via inverse-variance Bayes posteriors with continuous error-rate-calibrated canonical jitter merging (`local_channel_mdl_branch_test` at `meps`), geometric-mean error-rate anchor pinning (`geps < 0.015` keeps high-accuracy canonical sites unshifted in hybrid BAMs), `cnt >= 2` validation plus validated-bundle singleton canonical admission (`pd <= 1.0`, `>= 10` bp overhang inside a validated spliced locus; isolated 1-read loci remain strictly rejected) and rare-motif-locked `-G` guide introns, channel-separated long-read intronic-segment & sharp-peak/Kirchhoff alt-TSS/TES detection, and $<20$ bp intronic overhang stub filtering.
3. **Unified Full-Space MDL Core & Native C++20 Cross-Cell Phasing:** Delta-shifted partition-of-unity geometric compatibility kernel $g_\gamma(s; f)$ integrated over empirical per-channel fragment-length distributions $F_m(f)$ (exact partition of unity for single-end/long reads and unmerged paired-end reads via insert-size interval intersection; merged node-sharing pairs are scored via the single-path branch and column-normalized to $\le 1.0$), consistent Gamma-Poisson Negative-Binomial MM-EM matched with exact positive NB reduced-cost pricing weights $w_i^{\text{NB}}$, active Fisher-Laplace NML complexity (`0.5 * logdet(diag(theta) * FIM * diag(theta) + I)`, removing the overriding BIC floor while keeping the `O(P*M)` diagonal guard above 64 isoforms), exact Shannon branching-edge structural MDL, and **native C++20 joint Poisson-Multinomial EM + depth-stratified exchangeable permutation bridge phasing + strictly nested conditional multinomial BIC gate** (including `U = 1` cells and `mate_path`s, eliminating ratio-$R^2$ attenuation) with **Empirical-Bayes per-cell MAP-EM** for `--cell-matrix`.
4. **Streaming Flagship De Novo Engine:** Streams FASTQ/FASTA/gzipped files in 64K-read chunks (zero full-read RAM holding; maps `'U'/'u' -> 'T'` for direct-RNA FASTQs), uses a 14-bit HyperLogLog + 1/64-subsampled solid 21-mer sketch for **depth-invariant cardinality-derived $k$** and a **data-sized canonical 2-bit counting Bloom filter** (`<= 4 GB` = 16B counters, saturating `uint32_t` counts), aggregates MEUs on the fly into surviving-locus FWER tests, Poisson truncated-mean (`E[C|C>=2]`) singleton-corrected depth-invariant error-rate estimation, and a single monotone depth-gated noisy (`>5%` error) long-read de novo guard recommending `--bam` (when `sub_solid_distinct < 10` or `mean_solid_obs < 2.0`, error rate is unidentifiable from low coverage and the library is accepted).

---

## Installation

Requires Python $\ge 3.10$, a C++20 compiler, and `zlib` headers (for building from source).

```bash
pip install weft-asm

# Optional zero-reference protein/ortholog annotation via PARALLAX:
pip install "weft-asm[annotate]"
```

From source:

```bash
git clone https://github.com/openevidence/weft.git
cd weft
pip install .
```

---

## Quick Start

### Command-Line Interface

```bash
# Reference-guided assembly (short, long, or hybrid BAM/SAM/CRAM — passed together!)
weft assemble --bam sample.bam --ref genome.fa -o isoforms.gtf --out-fasta isoforms.fa
weft assemble --bam short_pe.bam long_ont.bam --ref genome.fa -o hybrid.gtf

# Optional reference annotation guidance (-G known.gtf)
weft assemble --bam sample.bam --ref genome.fa -G annotation.gtf -o isoforms.gtf

# Single-cell 10x UMI-aware reference assembly with native C++ cross-cell phasing & cell matrix
weft assemble --bam scrna.bam --ref genome.fa --umi --cell-matrix cell_isoforms.tsv -o scrna_isoforms.gtf

# De novo assembly straight from raw FASTQ/FASTQ.gz (short reads or HiFi; handles U bases)
weft assemble -1 R1.fq.gz -2 R2.fq.gz --stranded reverse -t 16 -o denovo_transcripts.fa

# Zero-reference de novo assembly + automatic PARALLAX protein/ortholog annotation
weft assemble -1 R1.fq.gz -2 R2.fq.gz -o denovo.fa --annotate-db uniprot.fa --annotate-out annotations.tsv
```

### Python API

```python
import weft

# Reference-guided (short, long, hybrid, -G annotation guide, or 10x UMI + cell matrix)
txs = weft.assemble_reference(
    ["short.bam", "ont.bam"], "hybrid.gtf", ref_fasta="genome.fa",
    guide_gtf="annotation.gtf", out_cell_matrix="cell_isoforms.tsv",
)

# Pure de novo (streaming C++20/OpenMP backend)
res = weft.assemble_denovo("R1.fq.gz", "denovo.fa", r2_paths="R2.fq.gz", threads=16)

# Optional zero-reference protein annotation via PARALLAX
hits = weft.annotate_with_parallax("denovo.fa", "proteome.fa", out_tsv="annotations.tsv")
```

---

## Benchmarks & Production-Scale Verification (v0.5.0)

All accuracy benchmarks were executed head-to-head against real installed incumbents (**StringTie 3.0.3**, **IsoQuant 4.2.0**, **RNA-Bloom 2.0.1**, **Trinity 2.16.5**, and **PARALLAX 0.2.0**) with zero dataset-specific tuning, stored verbatim in [`benchmarks/all_benchmarks.json`](benchmarks/all_benchmarks.json) and reproducible via [`benchmarks/run_benchmarks.py`](benchmarks/run_benchmarks.py).

### 1. Real-World Scale & All-Settings Stress Proofs

| Stress Test | WEFT v0.4.0 | **WEFT v0.5.0** |
|---|---|---|
| **Synthetic 50M-alignment streaming layout** (10 chroms, 25,000 genes) | `196.7 MB` Peak RSS, `29.7s` | **`156.0 MB` Peak RSS**, `62.4s`, `25,000/25,000` tx |
| **Intron-poor genome** (1,000 single-exon genes, 600k reads) | `1,000 / 1,000` in `0.62s` | **`1,000 / 1,000`** in `0.85s` (`100.7 MB` RSS; uniform/carpet/GT-AG nulls stay `0` FPs) |
| **4,000-gene BAM + 1 chromosome-spanning chimeric read** | `4,000 / 4,000` in `7.08s` | **`4,000 / 4,000`** unique tx in **`0.61s`** (`118.5 MB` RSS; **11.6× faster**) |
| **Sparse 10x 2×2 unspanned bridge** (200 cells, `Uniform`) | `0%` pass (`R² >= 0.80` attenuation) | **`100%` exact at `U = 2–5`** (`10%` at `U = 1`; `80%` bimodal `U = 1`; **`7/1,200 = 0.58%`** FP across 6 depth-heterogeneous nulls at nominal $\alpha = 1\%$) |
| **Real paired-end *D. melanogaster* scaling** (`2.1M -> 8.6M` alignments, v0.4.0 baseline) | `247.9 MB -> 464.5 MB` (`1.6 GB` at 34.3M) | Same bounded `O(1)` streaming architecture (`259.2 MB` at 1M pairs) |
| **Direct-RNA FASTQ (`U` bases)** / **Noisy 10% ONT de novo** | Assembles cleanly / `ValueError` | **Assembles cleanly (`U->T`)** / **Depth-gated `ValueError`** (sparse HiFi accepted) |

### 2. Paradigm Evaluation, Null Calibration & Single-Cell Invariants

![Paradigm comparison, null calibration, and UMI/bridge invariants](figures/fig1_paradigm_comparison_and_invariants.png)

*(Note: the 5-paradigm comparison panel P1–P5 shows the archived v0.2.0 architecture shootout; all WEFT accuracy panels in Figures 2–3 are regenerated directly from v0.5.0 `benchmarks/all_benchmarks.json`.)*

- **Null calibration & 3'-bias control:** `0` false transcripts across full-chromosome uniform unspliced genomic background at 0.2x–5x depth, partial `45%`-chromosome carpet nulls at 1x–5x, multi-chromosome empty-scaffold 5x nulls, `2%` motif-random splice-gap nulls, AND `0.2%–2%` **GT-AG-targeted** one-off splice-gap nulls at 1x–5x depth (both with and without `--ref`), `0` within-locus false internal starts under steep 3' coverage bias (half-life down to 346 bp across 1.5-kb internal exons on both 8-exon and 3-exon layouts), plus pure random DNA FASTQs, shuffled splice junctions, and permuted cell barcodes (`pytest tests/` — **44/44 passing**).
- **Core numerical parity & single unified front-end:** C++20 and pure-Python core solvers produce identical isoform sets across `600/600` multi-seed random DAGs and single-exon background tests; all BAM, SAM, CRAM, hybrid, `-G`, and `--umi` reference-guided runs execute the exact same streaming C++20 front-end (drifted Python front-end mirror retired).

### 3. Accuracy Across Reference-Guided, Long-Read, Hybrid, De Novo & Real Public Datasets

![Head-to-head isoform accuracy benchmarks](figures/fig2_real_and_reference_benchmarks.png)

#### Reference-Guided & Hybrid Assembly (Official `gffcompare` Intron-Chain F1 / Base Prec / Time / Peak RAM)

| Benchmark Dataset | WEFT v0.4.0 (IC F1) | **WEFT v0.5.0** (IC F1 / Base Prec / Time / RAM) | StringTie 3.0.3 (IC F1 / Base Prec / Time) | IsoQuant 4.2.0 (IC F1 / Base Prec / Time) |
|---|---:|---|---|---|
| **Human GRCh38 chr22 ONT** (158 isoforms, simulated) | 84.55 | **85.80** / **100.0%** / 0.65s / 122 MB | 75.01 / 99.5% / 0.12s | 76.92 / 99.5% / 5.31s |
| **Human GRCh38 chr22 Hybrid** (Short+ONT, simulated) | 75.98 | **84.81** / 99.1% / 0.99s / 169 MB | 63.89 / 98.9% / 0.24s | — |
| **Human GRCh38 chr22 Short PE** (158 isoforms, simulated) | 49.64 | 50.50 / 99.0% / 0.83s / 166 MB | **51.51** / 98.9% / 0.17s | — |
| **Lexogen SIRV 69-Isoform ONT** | 56.37 | **61.24** / **100.0%** / 0.30s / 71 MB | 47.62 / 100.0% / 0.04s | 49.38 / 100.0% / 4.78s |
| **Lexogen SIRV 69-Isoform Hybrid** | 58.33 | **59.98** / **100.0%** / 0.78s / 88 MB | 42.09 / 100.0% / 0.09s | — |
| **Lexogen SIRV Short PE** (69 isoforms) | 32.70 | **32.70** / **100.0%** / 0.45s / 84 MB | 29.71 / 99.8% / 0.05s | — |
| **Real MinION Direct RNA (`SRR12961088`, 838K reads)** | 33.13 | **33.77** / 76.3% / 28.40s / 394 MB | 24.40 / 97.0% / 11.6s | 25.56 / 98.3% / 292.4s |
| **Real *S. pombe* NovaSeq PE (`SRR24726866`, 1M pairs)** | 67.57 | **68.03** / **89.2%** / 7.70s / 222 MB | 65.20 / 79.8% / 2.74s | — |
| **Real *D. melanogaster* HiSeq PE (`DRR051048`, 1M pairs)** | 16.81 | 17.97 / 94.9% / 13.59s / 259 MB | **22.24** / 97.3% / 3.63s | — |
| **Real *A. thaliana* HiSeq PE (`DRR016125`, 500K pairs)** | 5.67 | 7.21 / 97.8% / 7.68s / 169 MB | **9.48** / 98.5% / 1.81s | — |
| **Mouse chr9 4Mb Ultra-Sparse ONT** (IsoQuant test set) | 3.01 | 9.25 / 91.0% / 0.79s / 74.5 MB | 8.35 / 86.0% / 0.28s | **15.11** / 91.8% / 3.03s |

*(All table rows above are strictly unguided `de novo`-reference runs without `-G`; optional `-G known.gtf` annotation guidance is available on both CLI and Python API to supply known splice-junction priors on sparse libraries.)*

#### Pure De Novo Paired-End Assembly (F1 / Precision / Chimera % / Wall-Clock / Peak RAM)

| Benchmark Dataset | WEFT v0.4.0 (F1) | **WEFT v0.5.0** (Streaming C++20/OpenMP) | RNA-Bloom 2.0.1 | Trinity 2.16.5 |
|---|---:|---|---|---|
| **Human GRCh38 chr22** (158 isoforms, simulated) | 57.23 | 53.91 F1 / **80.6%** prec / **4.85%** chim / **3.13s** / **334 MB** | 57.35 F1 / 75.6% prec / 7.6% chim / 8.29s / 4578 MB | **60.49** F1 / 78.1% prec / 6.2% chim / 22.47s / 813 MB |
| **Lexogen SIRV 69-Isoform** | 49.86 | 49.50 F1 / 55.1% prec / **22.45%** chim / **1.29s** / **126 MB** | **51.73** F1 / 58.5% prec / 24.5% chim / 5.69s / 2124 MB | 46.86 F1 / 43.5% prec / 35.5% chim / 12.58s / 1083 MB |
| **Real *S. pombe* NovaSeq (`SRR24726866`, 500K pairs)** | 32.61 | 32.60 F1 / **89.7%** prec / **4.50%** chim / 159.0s / **2024 MB** | **34.75** F1 / 85.4% prec / 6.3% chim / 47.1s / 9423 MB | Timed out at >900s (26% complete) |

### 4. Systems Performance & Zero-Reference PARALLAX Annotation

![Systems scaling and zero-reference PARALLAX annotation](figures/fig3_systems_scaling_and_parallax_bridge.png)

- **Speed & Memory vs Incumbents (v0.5.0):**
  - On **Human chr22 ONT**, WEFT v0.5.0 runs **`8.1×` faster with `12.3×` less RAM** (`122 MB` vs `1,497 MB`) than IsoQuant 4.2.0 (`85.80` vs `76.92` IC F1). On **Lexogen SIRV ONT**, WEFT runs **`15.9×` faster with `21.2×` less RAM** (`71 MB` vs `1,497 MB`) than IsoQuant (`61.24` vs `49.38` IC F1). On **Real 838K MinION Direct RNA (`SRR12961088`)**, WEFT runs **`10.3×` faster** than IsoQuant (`28.40s`, `394 MB` vs `292.4s`) while leading StringTie `-L` and IsoQuant (`33.77` vs `24.40` / `25.56` IC F1; `85` vs `95` emitted mRNAs in v0.4.0).
  - On **Real *S. pombe* PE (`SRR24726866`)**, WEFT v0.5.0 raises locus sensitivity from `27.6%` to **`36.7%`** (`+9.1 pp`, matching StringTie's `37.7%`) while increasing base precision to **`89.2%`** (vs StringTie `79.8%`) and IC F1 to **`68.03`** (vs `65.20`). On **Real *S. pombe* 500K-pair de novo**, streaming WEFT v0.5.0 uses **`4.7×` less RAM** (`2,024 MB` vs `9,423 MB`) with higher precision (`89.7%` vs `85.4%`) and `29%` lower chimerism (`4.50%` vs `6.30%`), while Trinity timed out after 15 minutes.
- **Zero-Reference PARALLAX 0.2.0 Annotation:** Searching the **300 longest** real *S. pombe* de novo WEFT transcripts (from v0.2.0 de novo output) against 500 *S. pombe* proteins on an NVIDIA H100 completed in **99.4s** (`11.8s` index + `87.7s` search), annotating **154** transcripts across **96** unique proteins (`68.6%` mean identity, **`81` transcripts at 100.0% amino-acid identity**, all $\le 350$ aa due to the benchmark search-length cap, `85.1%` phasing-certified, top `E = 5.4e-244`, bitscore `838.1`).

---

## Audited Fixed Constants & Honest Limitations

### Complete Fixed Constants Audit (Zero Dataset-Specific Tuning)
WEFT exposes **zero tuning knobs** (no dataset-specific coverage, FPKM/TPM, or $k$-mer flags); every benchmark ran with the exact same compiled binary and the following audited fixed defaults (we avoid claiming strictly "parameter-free" because these fixed dimensionless defaults remain):
- **Core solver (`weft_core.cpp`, `core.py`):** FWER $\alpha = 0.01$; bridge-swap threshold $\chi^2_{1,0.99} = 6.635$; default bulk NB dispersion $\phi = 0.05$ (`0.0` Poisson for UMI-collapsed molecules; single-exon background floor $\phi_{\text{bg}} \ge 0.10$); 3'-decay cap $\gamma_{3'} \le 0.005\,\text{bp}^{-1}$; branching-fork structural weight $0.5 \ln L$ (linear constitutive edges carry 0 branching bits); background jump cap `4` (`eps` floor `1e-3`); dust path floor `< 2.0` molecules; residual-flow proposal edge floor `0.5` / observed weight `0.15` / step offset `-0.5`; runtime iteration/scaling guards (self-stopping CG bounded at `max(256, 4 * n_nodes)` ref / `256` de novo, `120` EM steps, `6` Dinkelbach sweeps, suffix depth `12`, diagonal NML guard above `64` isoforms, 2-opt skipped above `32` paths, bottom-16 backward pruning above `24` paths).
- **Streaming reference-guided front-end (`weft_bam_ref.hpp`):** Streaming batch flush `262,144` reads / `128` closed bundles using exact BAM `pnext`/`mref` paired-end bounds (`<= 25,000` bp + `1,000` bp read-length margin); single continuous strand-specific, spliced-exon-excluded local flanking background law (`max(Q25(left 10 kb unmasked bins), Q25(right 10 kb unmasked bins), 0) / 1000 + 1e-9`); Phred mapping-probability weighting `min(1/NH, 1 - 10^(-MAPQ/10))` (`MAPQ >= 40` or `255` -> `1.0`); 16-bin empirical per-channel fragment-length quantiles (`tlen <= 2000`, `>= 10` pairs fallback `max(r+20, 2r)`, minimum bin `max(15, .)` bp, overlap threshold $\delta = \min(5, \max(1, \lfloor L/2 \rfloor))$ bp or `0.5` step when `k_overlap > 0`; fallback fragment inference when `ch_models` absent uses 10-bp rounding compressed to $\le 16$ bins, `1.5 * med_read_len_bp` floor for merged de novo PE, default `150` bp); `-G` guide snapping bonus `ln(max(tot_m, 20) + 128)`; `Q25` (`0.25`) is a hand-picked lower quartile; minimum splice intron `20` bp; minimum intronic segment length `20` bp (excludes $<20$ bp alignment overhang stubs); intron support floor `cnt >= 1.99` (or `cnt >= 0.90` for annotated `-G` guide introns; plus validated-bundle singleton canonical admission for `0.90 <= cnt < 1.99`, `pd <= 1.001`, `>= 10` bp overhang inside a validated spliced locus) validated via `local_channel_mdl_branch_test` with `eps_j = max(1e-3, meps^2)` (`5×` for non-canonical motifs, `n_branches = 16` vs `3`, parent floor `0.25 × max_iv_cnt`); mixture-mean locus `dag.eps_hat = max(1e-3, mean_e^2)`; library-wide empirical canonical motif set (`>= 1%` global frequency, Jeffreys `+0.5` prior, `+20/+2` fallback when `< 20` total library junctions); junction snapping radii (`0` if `err < 0.015` and canonical, else `1–8` bp; micro-snap window `±4` bp when `err >= 0.02`; canonical neighbor merge gated by `local_channel_mdl_branch_test` at `meps`); retained-intron error rate `0.05` (`>= 2` full-span reads); non-intronic island dip / locus bundle gap `50` bp (paired-end mate dip bridge `<= 350` bp, mate cluster span `<= 25,000` bp, memoized unique-bridge `<= 4` hops); outer non-spliced segment floor `1%` of locus peak junction; internal alt-TSS/TES detection via single-molecule long-read sharp peaks (`unpaired`, `aln_bp >= 250`, `span >= 300`, `>= 3` nodes, `>= 5` hits, `>= 40` bp exon, `>= 45%` within `±15` bp, `eps = 0.05/0.03`) OR a single leave-one-out decay-calibrated Kirchhoff flow-excess test (`p0(u) = min(0.95, 1 - 0.65 * exp(-gamma_loo * L_u))`, `gamma_loo` clamped to `[0, 0.005]`, abstaining when no calibrating exon exists); BAM header safety caps (`512 MB` text, `64 MB` record, `2M` refs, `4096` bp name).
- **Streaming de novo front-end (`weft_core.cpp`):** Streaming chunk size `65,536` reads; 14-bit HyperLogLog (`16 KB`) + 1/64-subsampled 21-mer solid-cardinality sketch (`8 MB`) for depth-invariant birthday-bound $k \in [19, 31]$ (`(2 * G_solid)^2 / 0.001`, $\le \text{med\_len}/3$); data-sized canonical 2-bit counting Bloom filter (`32 * D_raw`, `8 MB` to `4 GB`) above `5M` bases; monotone depth-gated noisy long-read de novo guard (`med_len >= 500 && sub_solid_distinct >= 10 && mean_solid_obs >= 2.0 && sub_obs_total >= 500 && eps > 0.05 -> ValueError`); Poisson `E[C|C>=2]` `eps_spec` correction gates (`n_solid_dist >= 100`, `r_mean >= 3.0`, `10` fixed-point iterations); dead-end tip length `<= 2k + 4`; read-anchored gap bridge (`>= 2` independent bridging reads, window `k + 45` bp) and paired-end overlap `>= 13` bp (`>= 2` pairs); unstranded reverse-complement dedup `>= 75%` of `32` sampled interior k-mers; minimum emitted contig length `max(100, 2k)` bp.
- **Duplicate shrinkage, UMI & native C++ cross-cell (`umi.py`, `cross_cell.py`, `weft_core.cpp`):** Monotone concave duplicate shrinkage threshold $\tau = \max(5 m_{\text{med}}, 10)$; UMI space cap $4^{\min(L, 12)}$; native C++ joint Poisson-Multinomial EM cross-cell phasing (`>= 5` valid cells with `>= 1.0` UMI per side including `mate_path`s, adaptive permutations `min(50000, max(400, ceil(10 / alpha_bonf)))`, Bonferroni `p <= 0.01/n_bridges`, depth-stratified permutation strata size `min(16, max(4, n_v/8))` (merged if tail `< 4`), nested conditional multinomial EM (`25` iters, Jeffreys `+0.5` prefix smoothing, `1e-4` pseudo-count), BIC LLR gate `0.5 * (D_p - 1) * (D_s - 1) * ln(tot_q)`, joint Poisson-Multinomial EM (`30` iters, `<= 5` starts, `0.01`/`1e-4` pseudo-counts), transition weight `>= 0.10`, Empirical-Bayes `--cell-matrix` Gamma concentration `kappa = 2.0`, `15` MAP-EM iterations; because the Gamma prior is strictly positive, every expressed cell gets a tiny nonzero weight on every locus isoform rather than exact zeros).

### Honest Limitations
1. **Sparse whole-genome short-read eukaryotes, ultra-sparse ONT & hybrid/de novo tradeoffs (unguided):** WEFT v0.5.0 improves or ties v0.4.0 in intron-chain F1 across all 11 reference-guided benchmarks (including `+8.83` IC F1 on Human chr22 Hybrid `75.98 -> 84.81`, `+6.24` / `3.07×` on `mouse chr9` ONT `3.01 -> 9.25` surpassing StringTie `8.35`, `+4.87` on SIRV ONT `56.37 -> 61.24`, `+1.54` on *Arabidopsis* `5.67 -> 7.21`, `+1.16` on *Drosophila* `16.81 -> 17.97`, and `+9.1 pp` locus sensitivity on *S. pombe* `27.6% -> 36.7%`). On unguided sparse metazoan/plant short-read runs (*Drosophila* `17.97` vs StringTie `22.24`, *Arabidopsis* `7.21` vs `9.48`) and `mouse chr9` ONT (`9.25` vs IsoQuant `15.11`), WEFT maintains higher intron-chain precision (`62.2%` on *Drosophila*, `36.3%` on *Arabidopsis*, `99.4%` intron precision) and `0` uniform/partial-carpet/GT-AG-gap null FPs at lower sensitivity. Human chr22 Hybrid (`84.81`, `86.7%` IC sens) sits `0.99` IC F1 behind chr22 ONT (`85.80`, `86.1%` IC sens), driven primarily by `MAPQ=1` paralogous short-read alignments outside the 35-gene reference panel and a 4-bp noisy ONT jitter offset; similarly, SIRV Hybrid (`59.98`) sits `1.26` behind SIRV ONT (`61.24`). Replacing the heuristic kernel with the exact geometric partition-of-unity kernel and consistent NB-MM-EM reduced simulated Human chr22 de novo F1 from `57.23` to `53.91` (`80.6%` prec, `4.85%` chim) while keeping SIRV (`49.50` vs `49.86`, chimerism `20.0% -> 22.45%`) and real *S. pombe* (`32.60` vs `32.61`, `89.7%` prec) nearly flat. Other metric tradeoffs vs v0.4.0: real MinION `SRR12961088` locus sensitivity moved `77.8% -> 66.7%` and base precision `78.1% -> 76.3%` (while IC F1 rose `33.13 -> 33.77` and emitted mRNAs dropped `95 -> 85`), and wall-clock time is `1.3–2.7×` slower on several runs (e.g. *S. pombe* `3.77s -> 7.70s`, *D. melanogaster* `6.61s -> 13.59s`, *A. thaliana* `2.97s -> 7.68s`, synthetic 50M `29.7s -> 62.4s`, chr22 de novo `1.64s -> 3.13s`, *S. pombe* de novo `102.7s -> 159.0s`), though note the v0.5.0 runs also measured on a different host instance and peak RAM on 50M dropped `196.7 MB -> 156.0 MB`. Note that the cross-cell phasing null rate is calibrated to nominal $\alpha = 1\%$ (`7/1,200 = 0.58%` across 6 depth-heterogeneous modes, including `0/200` on Pareto-depth independent cell-specific `p, q`), not literally `0%`.
2. **Noisy long-read de novo assembly:** High-error (`>5%`) raw ONT/PacBio de novo assembly without a reference genome requires overlap-consensus graphs rather than exact $k$-mers; WEFT v0.5.0 explicitly detects and rejects noisy long-read de novo inputs with an error directing users to `--bam` reference-guided mode (short reads and HiFi/CCS long reads assemble cleanly de novo).
3. **Large single-end shared-repeat gene families in de novo mode:** Very large gene families sharing an identical internal repeat without paired-end mates still collapse into a single high-degree de Bruijn component (paired-end reads mitigate this via mate threading).
4. **Cross-cell phasing identifiability & clumpy background nulls:** Cross-cell Poisson-Multinomial EM phasing assumes molecule-level isoform proportions covary across cells; independently co-regulated exons without physical linkage can still covary. Null calibration (`0` FPs at 0.2x–5x across full-chromosome, partial-45%-carpet, empty-scaffold, and GT-AG-targeted splice-gap nulls) applies to locally uniform background; strongly clumped isolated 1-kb intronic piles that stand out sharply from their $\pm 10$ kb flanks look structurally identical to single-exon genes (~68 single-exon calls per Mb on a clumpy 0.5x null).

---

## License & Citation

Released under the **MIT License** (`Copyright (c) 2026 Alexander Tarashansky, OpenEvidence`). See [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff).
