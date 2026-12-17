# WEFT

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/weft/blob/main/paper/WEFT.pdf)
https://github.com/user-attachments/assets/fc64da76-7541-46c2-b06d-e159f8dc4e75

**Unified Zero-Tuning, Flagship-Scale De Novo and Reference-Guided Isoform Transcriptome Assembler**

WEFT (`weft-asm`) assembles full-length transcript isoforms across **short reads (Illumina paired-end/single-end)**, **long reads (PacBio Iso-Seq / ONT cDNA & direct RNA)**, **hybrid short+long datasets**, and **UMI-tagged single-cell RNA-seq** using **one unified streaming C++20/OpenMP inference engine**—operating seamlessly both **with a reference genome (streaming coordinate-ordered BGZF/BAM front-end with `.fai` on-demand FASTA indexing)** and **de novo (streaming multi-pass canonical Bloom + depth-invariant cardinality $k$)** with **zero tuning knobs** (no dataset-specific FPKM, TPM, coverage, or $k$-mer flags), optional **`-G` reference annotation guidance**, native C++ **cross-cell NNLS phasing + sparse cell-by-isoform matrix output (`--cell-matrix`)**, and direct integration with [**PARALLAX**](https://pypi.org/project/parallax-align/) (`pip install parallax-align`) for zero-reference protein annotation. *(Note: the linked PDF preprint `paper/WEFT.pdf` documents the v0.2.0 architecture; v0.4.0 adds the streaming reference/de novo engines, local flanking background law, post-validation locus re-partitioning, native C++ cross-cell phasing, `NH` multi-mapper weighting, and `-G` annotation guidance summarized below.)*

---

## Core Architecture (v0.4.0)

1. **Flagship-Scale Streaming Reference Engine:**
   - **Pass 1 (`O(1)`-RAM Library Calibration):** Streams the BAM once to measure library strandedness, global library-wide splice-motif spectrum, per-chromosome 1-kb unspliced coverage bins (powering ONE continuous local $\pm 10$ kb flanking median background law for single-exon loci—recovering `1,000/1,000` single-exon genes on intron-poor genomes while keeping strictly `0` FPs on full-chrom, partial-45%-carpet, multi-chrom empty-scaffold, and GT-AG-gap nulls), and library read-length distribution. Unsorted (e.g. queryname-sorted) BAMs are detected automatically and coordinate-sorted cleanly via `pysam.sort`.
   - **Pass 2 (Streaming Coordinate Bundles + `.fai` On-Demand FASTA):** Streams coordinate-sorted single- or multi-BAM alignments in bounded `<= 262K`-read batches using exact BAM `pnext`/`mref` paired-end mate bounds, compact 64-bit `qname` hashes, interned cell IDs, 2-bit packed UMIs, `CG:B:I` long-CIGAR (`> 65,535` ops) decoding, `NH` multi-mapper fractional weighting (`1/NH`), and one-chromosome-at-a-time `.fai` FASTA fetching (with seamless gzipped `.fa.gz` support).
   - **Post-Validation Connected-Component Splitting:** Splits raw coordinate bundles into exact post-validation connected components with strictly unique sequential per-chromosome locus IDs, so a single chimeric/read-through alignment spanning an entire chromosome never fuses loci or hits iteration ceilings (`4,000/4,000` genes in `7.1s`).
2. **Error-Rate-Calibrated Splice Consolidation, Optional `-G` Guidance & Decay-Calibrated Kirchhoff Alt-TSS/TES:** Splice junctions consolidate via inverse-variance Bayes posteriors with continuous error-rate-calibrated canonical jitter merging (`local_channel_mdl_branch_test` at `meps`), uniform `cnt >= 2` validation (or `cnt >= 1` for annotated `-G` guide introns), $<20$ bp intronic overhang stub filtering, and leave-one-out decay-calibrated Kirchhoff flow-excess alt-TSS/TES detection.
3. **Unified Full-Space MDL Core & Native C++20 Cross-Cell Phasing:** Exact fractional Dinkelbach pricing over an Aho-Corasick subpath automaton with self-estimated exponential 3'-decay $\hat{\gamma}_{3'}$, exact Shannon branching-edge structural MDL (linear constitutive edges carry 0 branching bits), `O(P*M)` diagonal NML guard above 64 isoforms, and **native C++20 cross-cell NNLS + uncapped Bonferroni permutation bridge lifting** directly inside the default BAM front-end with optional sparse cell-by-isoform TSV output (`--cell-matrix`).
4. **Streaming Flagship De Novo Engine:** Streams FASTQ/FASTA/gzipped files in 64K-read chunks (zero full-read RAM holding; maps `'U'/'u' -> 'T'` for direct-RNA FASTQs), uses a 14-bit HyperLogLog + 1/64-subsampled solid 21-mer sketch for **depth-invariant cardinality-derived $k$** and a **data-sized canonical 2-bit counting Bloom filter** (`<= 4 GB` = 16B counters, saturating `uint32_t` counts), aggregates MEUs on the fly into surviving-locus FWER tests, and cleanly refuses noisy (`>5%` error) long-read de novo inputs with an actionable error recommending `--bam`.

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

## Benchmarks & Production-Scale Verification (v0.4.0)

All accuracy benchmarks were executed head-to-head against real installed incumbents (**StringTie 3.0.3**, **IsoQuant 4.2.0**, **RNA-Bloom 2.0.1**, **Trinity 2.16.5**, and **PARALLAX 0.2.0**) with zero dataset-specific tuning, stored verbatim in [`benchmarks/all_benchmarks.json`](benchmarks/all_benchmarks.json) and reproducible via [`benchmarks/run_benchmarks.py`](benchmarks/run_benchmarks.py).

### 1. Real-World Scale & All-Settings Stress Proofs

| Stress Test | WEFT v0.3.0 | **WEFT v0.4.0** |
|---|---|---|
| **Real paired-end *D. melanogaster* scaling** (`2.1M -> 8.6M` alignments) | `1,017 MB -> ~3,850 MB` | **`247.9 MB -> 464.5 MB`** (`6.6s -> 21.9s` at 16 threads; `1.6 GB` at 34.3M alignments; `4.1×–8.3×` less RAM!) |
| **Synthetic 50M-alignment streaming layout** (10 chroms, 25,000 genes) | ~22.4 GB extrapolated (OOM >65M pairs) | **`196.7 MB` Peak RSS**, **`29.7s`**, `25,000/25,000` tx |
| **Synthetic 1M -> 3M -> 9M streaming scaling** | `481 MB -> 1,377 MB -> ~4,032 MB` | **`93.1 MB -> 126.1 MB -> 162.3 MB`** (`0.61s -> 1.66s -> 5.18s`) |
| **Intron-poor genome** (1,000 single-exon genes, 600k reads) | `37 / 1,000` emitted (96.3% FN) | **`1,000 / 1,000`** emitted in `0.62s` (while uniform/partial-carpet nulls stay `0` FPs) |
| **4,000-gene BAM + 1 chromosome-spanning chimeric read** | Collapsed to `256` tx in `210s` | **`4,000 / 4,000`** unique tx in `7.08s` (**30× faster, zero truncation**) |
| **10x single-cell unspanned 2×2 bridge (20 cells, native BAM)** | Python fallback only (`cross_cell_phased=False`) | **Native C++20 `cross_cell_phased=True`, `2/2` exact isoforms + sparse cell matrix** |
| **Direct-RNA FASTQ (`U` bases)** / **Noisy 10% ONT de novo** | `0` tx / silent collapse | **Assembles cleanly (`U->T`)** / **Clean actionable `ValueError`** |

### 2. Paradigm Evaluation, Null Calibration & Single-Cell Invariants

![Paradigm comparison, null calibration, and UMI/bridge invariants](figures/fig1_paradigm_comparison_and_invariants.png)

- **Null calibration & 3'-bias control:** `0` false transcripts across full-chromosome uniform unspliced genomic background at 0.2x–5x depth, partial `45%`-chromosome carpet nulls at 1x–5x, multi-chromosome empty-scaffold 5x nulls, `2%` motif-random splice-gap nulls, AND `0.2%–2%` **GT-AG-targeted** one-off splice-gap nulls at 1x–5x depth (both with and without `--ref`), `0` within-locus false internal starts under steep 3' coverage bias (half-life down to 346 bp across 1.5-kb internal exons on both 8-exon and 3-exon layouts), plus pure random DNA FASTQs, shuffled splice junctions, and permuted cell barcodes (`pytest tests/` — **37/37 passing**).
- **Core numerical parity & single unified front-end:** C++20 and pure-Python core solvers produce identical isoform sets across `600/600` multi-seed random DAGs and single-exon background tests; all BAM, SAM, CRAM, hybrid, `-G`, and `--umi` reference-guided runs execute the exact same streaming C++20 front-end (drifted Python front-end mirror retired).

### 3. Accuracy Across Reference-Guided, Long-Read, Hybrid, De Novo & Real Public Datasets

![Head-to-head isoform accuracy benchmarks](figures/fig2_real_and_reference_benchmarks.png)

#### Reference-Guided & Hybrid Assembly (Official `gffcompare` Intron-Chain F1 / Base Prec / Time / Peak RAM)

| Benchmark Dataset | WEFT v0.4.0 (IC F1 / Base Prec / Time / RAM) | StringTie 3.0.3 (IC F1 / Base Prec / Time) | IsoQuant 4.2.0 (IC F1 / Base Prec / Time) |
|---|---|---|---|
| **Human GRCh38 chr22 ONT** (158 isoforms, simulated) | **84.55** / 99.5% / 0.47s / 108 MB | 75.01 / 99.5% / 0.12s | 76.92 / 99.5% / 5.31s |
| **Human GRCh38 chr22 Hybrid** (Short+ONT, simulated) | **75.98** / 99.0% / 0.71s / 156 MB | 63.89 / 98.9% / 0.24s | — |
| **Human GRCh38 chr22 Short PE** (158 isoforms, simulated) | 49.64 / 99.0% / 0.72s / 152 MB | **51.51** / 98.9% / 0.17s | — |
| **Lexogen SIRV 69-Isoform ONT** | **56.37** / **100.0%** / 0.22s / 59 MB | 47.62 / 100.0% / 0.04s | 49.38 / 100.0% / 4.78s |
| **Lexogen SIRV 69-Isoform Hybrid** | **58.33** / **100.0%** / 0.50s / 75 MB | 42.09 / 100.0% / 0.09s | — |
| **Lexogen SIRV Short PE** (69 isoforms) | **32.70** / **100.0%** / 0.51s / 71 MB | 29.71 / 99.8% / 0.05s | — |
| **Real MinION Direct RNA (`SRR12961088`, 838K reads)** | **33.13** / 78.1% / 20.0s / 469 MB | 24.40 / 97.0% / 11.6s | 25.56 / 98.3% / 292.4s |
| **Real *S. pombe* NovaSeq PE (`SRR24726866`, 1M pairs)** | **67.57** / **88.8%** / 3.77s / 244 MB | 65.20 / 79.8% / 2.74s | — |
| **Real *D. melanogaster* HiSeq PE (`DRR051048`, 1M pairs)** | 16.81 / 95.0% / 6.61s / 300 MB | **22.24** / 97.3% / 3.63s | — |
| **Real *A. thaliana* HiSeq PE (`DRR016125`, 500K pairs)** | 5.67 / 96.5% / 2.97s / 170 MB | **9.48** / 98.5% / 1.81s | — |
| **Mouse chr9 4Mb Ultra-Sparse ONT** (IsoQuant test set) | 3.01 / **90.2%** / 0.35s / 62 MB | 8.35 / 86.0% / 0.28s | **15.11** / 91.8% / 3.03s |

*(All table rows above are strictly unguided `de novo`-reference runs without `-G`; optional `-G known.gtf` annotation guidance is available on both CLI and Python API to supply known splice-junction priors on sparse libraries.)*

#### Pure De Novo Paired-End Assembly (F1 / Precision / Chimera % / Wall-Clock / Peak RAM)

| Benchmark Dataset | WEFT v0.4.0 (Streaming C++20/OpenMP) | RNA-Bloom 2.0.1 | Trinity 2.16.5 |
|---|---|---|---|
| **Human GRCh38 chr22** (158 isoforms, simulated) | 57.23 F1 / **83.0%** prec / **3.8%** chim / **1.64s** / **319 MB** | 57.35 F1 / 75.6% prec / 7.6% chim / 8.29s / 4578 MB | **60.49** F1 / 78.1% prec / 6.2% chim / 22.47s / 813 MB |
| **Lexogen SIRV 69-Isoform** | 49.86 F1 / 56.0% prec / **20.0%** chim / **0.48s** / **112 MB** | **51.73** F1 / 58.5% prec / 24.5% chim / 5.69s / 2124 MB | 46.86 F1 / 43.5% prec / 35.5% chim / 12.58s / 1083 MB |
| **Real *S. pombe* NovaSeq (`SRR24726866`, 500K pairs)** | 32.61 F1 / **88.2%** prec / **4.30%** chim / 102.7s / **1998 MB** | **34.75** F1 / 85.4% prec / 6.3% chim / 47.1s / 9423 MB | Timed out at >900s (26% complete) |

### 4. Systems Performance & Zero-Reference PARALLAX Annotation

![Systems scaling and zero-reference PARALLAX annotation](figures/fig3_systems_scaling_and_parallax_bridge.png)

- **Speed & Memory vs Incumbents:**
  - On **Human chr22 ONT**, WEFT v0.4.0 runs **`11.3×` faster with `13.9×` less RAM** (`108 MB` vs `1,497 MB`) than IsoQuant 4.2.0 (`84.55` vs `76.92` F1). On **Lexogen SIRV ONT**, WEFT runs **`21.7×` faster with `25.4×` less RAM** (`59 MB` vs `1,497 MB`) than IsoQuant (`56.37` vs `49.38` F1). On **Real 838K MinION Direct RNA (`SRR12961088`)**, WEFT runs **`14.6×` faster** than IsoQuant (`20.0s`, `469 MB` vs `292.4s`) while leading both IsoQuant and StringTie `-L` by `+7.6` to `+8.7` IC F1 (`+9.4` to `+10.4` Tx F1).
  - On **Real *S. pombe* 500K-pair de novo**, streaming WEFT v0.4.0 uses **`4.7×` less RAM** (`1,998 MB` vs `9,423 MB`) with higher precision (`88.2%` vs `85.4%`) and `32%` lower chimerism (`4.30%` vs `6.30%`), while Trinity timed out after 15 minutes.
- **Zero-Reference PARALLAX 0.2.0 Annotation:** Searching the **300 longest** real *S. pombe* de novo WEFT transcripts (from v0.2.0 de novo output) against 500 *S. pombe* proteins on an NVIDIA H100 completed in **99.4s** (`11.8s` index + `87.7s` search), annotating **154** transcripts across **96** unique proteins (`68.6%` mean identity, **`81` transcripts at 100.0% amino-acid identity**, all $\le 350$ aa due to the benchmark search-length cap, `85.1%` phasing-certified, top `E = 5.4e-244`, bitscore `838.1`).

---

## Audited Fixed Constants & Honest Limitations

### Complete Fixed Constants Audit (Zero Dataset-Specific Tuning)
WEFT exposes zero coverage, FPKM/TPM, or $k$-mer tuning knobs; every benchmark ran with the exact same compiled binary and the following audited fixed defaults:
- **Core solver (`weft_core.cpp`, `core.py`):** FWER $\alpha = 0.01$; bridge-swap threshold $\chi^2_{1,0.99} = 6.635$; default bulk NB dispersion $\phi = 0.05$ (`0.0` Poisson for UMI-collapsed molecules; single-exon background floor $\phi_{\text{bg}} \ge 0.10$); 3'-decay cap $\gamma_{3'} \le 0.005\,\text{bp}^{-1}$; reference span floor `50` bp / ceiling `max(500, med_read_len_bp)`; branching-fork structural weight $0.5 \ln L$ (linear constitutive edges carry 0 branching bits); background jump cap `4` (`eps` floor `1e-3`); dust path floor `< 2.0` molecules; residual-flow proposal edge floor `0.5` / observed weight `0.15` / step offset `-0.5`; runtime iteration/scaling guards (self-stopping CG bounded at `max(256, 4 * n_nodes)` ref / `256` de novo, `120` EM steps, `6` Dinkelbach sweeps, suffix depth `12`, diagonal NML guard above `64` isoforms, 2-opt skipped above `32` paths, bottom-16 backward pruning above `24` paths).
- **Streaming reference-guided front-end (`weft_bam_ref.hpp`):** Streaming batch flush `262,144` reads / `128` closed bundles using exact BAM `pnext`/`mref` paired-end bounds (`<= 25,000` bp + `1,000` bp read-length margin); single continuous local flanking background law (`max(median(left 10 kb 1-kb bins), median(right 10 kb 1-kb bins), 0) / 1000 + 1e-9`); minimum splice intron `20` bp; minimum intronic segment length `20` bp (excludes $<20$ bp alignment overhang stubs); uniform intron support floor `cnt >= 2` (or `cnt >= 1` for annotated `-G` guide introns) validated via `local_channel_mdl_branch_test` with `eps_j = max(1e-3, meps^2)` (`5×` for non-canonical motifs, `n_branches = 16` vs `3`, parent floor `0.25 × max_iv_cnt`); mixture-mean locus `dag.eps_hat = max(1e-3, mean_e^2)`; library-wide empirical canonical motif set (`>= 1%` global frequency, Jeffreys `+0.5` prior, `+20/+2` fallback when `< 20` total library junctions); junction snapping radii (`0` if `err < 0.015` and canonical, else `1–8` bp; micro-snap window `±4` bp when `err >= 0.02`; canonical neighbor merge gated by `local_channel_mdl_branch_test` at `meps`); retained-intron error rate `0.05` (`>= 2` full-span reads); non-intronic island dip / locus bundle gap `50` bp (paired-end mate dip bridge `<= 350` bp, mate cluster span `<= 25,000` bp, memoized unique-bridge `<= 4` hops); outer non-spliced segment floor `1%` of locus peak junction; internal alt-TSS/TES detection via single-molecule long-read sharp peaks (`unpaired`, `aln_bp >= 250`, `span >= 300`, `>= 3` nodes, `>= 5` hits, `>= 40` bp exon, `>= 45%` within `±15` bp, `eps = 0.05/0.03`) OR a single leave-one-out decay-calibrated Kirchhoff flow-excess test (`p0(u) = min(0.95, 1 - 0.65 * exp(-gamma_loo * L_u))`, `gamma_loo` clamped to `[0, 0.005]`, abstaining when no calibrating exon exists); BAM header safety caps (`512 MB` text, `64 MB` record, `2M` refs, `4096` bp name).
- **Streaming de novo front-end (`weft_core.cpp`):** Streaming chunk size `65,536` reads; 14-bit HyperLogLog (`16 KB`) + 1/64-subsampled 21-mer solid-cardinality sketch (`8 MB`) for depth-invariant birthday-bound $k \in [19, 31]$ (`(2 * G_solid)^2 / 0.001`, $\le \text{med\_len}/3$); data-sized canonical 2-bit counting Bloom filter (`32 * D_raw`, `8 MB` to `4 GB`) above `5M` bases; noisy long-read de novo guard (`med_len >= 500 && eps > 0.05 -> ValueError`); dead-end tip length `<= 2k + 4`; read-anchored gap bridge (`>= 2` independent bridging reads, window `k + 45` bp) and paired-end overlap `>= 13` bp (`>= 2` pairs); unstranded reverse-complement dedup `>= 75%` of `32` sampled interior k-mers; minimum emitted contig length `max(100, 2k)` bp.
- **Duplicate shrinkage, UMI & native C++ cross-cell (`umi.py`, `cross_cell.py`, `weft_core.cpp`):** Monotone concave duplicate shrinkage threshold $\tau = \max(5 m_{\text{med}}, 10)$; UMI space cap $4^{\min(L, 12)}$; native C++ cross-cell NNLS phasing minimums (`>= 5` valid cells with `>= 2.0` reads, `std >= 0.05`, adaptive permutations `min(50000, max(400, ceil(10 / alpha_bonf)))`, Bonferroni `p <= 0.01/n_bridges`, `R² >= 0.80`, transition weight `>= 0.10`).

### Honest Limitations
1. **Sparse whole-genome short-read eukaryotes & ultra-sparse ONT (unguided):** While WEFT v0.4.0 leads StringTie 3.0.3 on Lexogen SIRV PE (`32.70` vs `29.71`) and *S. pombe* PE (`67.57` vs `65.20`) and closes to `49.64` vs `51.51` on Human chr22 PE, on sparse whole-genome metazoan/plant short-read runs without `-G` (*Drosophila* `DRR051048` `16.81` vs `22.24`, *Arabidopsis* `DRR016125` `5.67` vs `9.48`) and ultra-sparse ONT (`mouse chr9` `3.01` vs StringTie `-L` `8.35` / IsoQuant `15.11`), WEFT maintains higher intron-chain precision (`59.0%` vs `45.7%` on *Drosophila*, `33.5%` vs `25.9%` on *Arabidopsis*) and strictly zero uniform/partial-carpet/GT-AG-gap background false positives at lower overall sensitivity.
2. **Noisy long-read de novo assembly:** High-error (`>5%`) raw ONT/PacBio de novo assembly without a reference genome requires overlap-consensus graphs rather than exact $k$-mers; WEFT v0.4.0 explicitly detects and rejects noisy long-read de novo inputs with an error directing users to `--bam` reference-guided mode (short reads and HiFi/CCS long reads assemble cleanly de novo).
3. **Large single-end shared-repeat gene families in de novo mode:** Very large gene families sharing an identical internal repeat without paired-end mates still collapse into a single high-degree de Bruijn component (paired-end reads mitigate this via mate threading).
4. **Cross-cell phasing identifiability & clumpy background nulls:** Cross-cell NNLS phasing assumes molecule-level isoform proportions covary across cells; independently co-regulated exons without physical linkage can still covary. Null calibration (`0` FPs at 0.2x–5x across full-chromosome, partial-45%-carpet, empty-scaffold, and GT-AG-targeted splice-gap nulls) applies to locally uniform background; strongly clumped isolated 1-kb intronic piles that stand out sharply from their $\pm 10$ kb flanks look structurally identical to single-exon genes (~68 single-exon calls per Mb on a clumpy 0.5x null).

---

## License & Citation

Released under the **MIT License** (`Copyright (c) 2026 Alexander Tarashansky, OpenEvidence`). See [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff).
