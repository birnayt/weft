# WEFT

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/weft/blob/main/paper/WEFT.pdf)

**Unified Zero-Tuning De Novo and Reference-Guided Isoform Transcriptome Assembler**

WEFT (`weft-asm`) assembles full-length transcript isoforms across **short reads (Illumina paired-end/single-end)**, **long reads (PacBio Iso-Seq / ONT cDNA & direct RNA)**, **hybrid short+long datasets**, and **UMI-tagged single-cell RNA-seq** using **one unified C++20/OpenMP inference core**—operating seamlessly both **with a reference genome (native C++20/OpenMP direct BGZF/BAM front-end, with SAM/CRAM routed through the exact same binary front-end)** and **de novo (raw FASTQ/FASTA)** with **zero tuning knobs** (no dataset-specific FPKM, TPM, coverage, or $k$-mer flags), and connecting directly to [**PARALLAX**](https://pypi.org/project/parallax-align/) (`pip install parallax-align`) for zero-reference protein and ortholog annotation.

---

## Core Architecture

1. **Unified Molecule Evidence Substrate:** Both reference-guided splice graphs (parsed directly from `.bam` files in native C++20/OpenMP via `zlib` with strict BGZF EOF and header bounds validation; `.sam`/`.cram` inputs convert transparently into the exact same C++20 front-end) and compacted de Bruijn graphs (from raw FASTQs, with birthday-bound $k$-mer sizing, 2-bit packed OpenMP C++20 indexing, and read-anchored gap bridge contraction (`>= 2` reads)) compile to the exact same oriented segment DAG $G=(V,E)$ and phased Molecule Evidence Units (MEUs).
2. **Scale-Invariant Local Error-Channel Pruning:** Sequencing errors and chimeric branches are tested locally against dominant sibling flux (`top + minor`) and self-estimated error rates via Negative-Binomial Minimum Description Length (MDL), preserving low-abundance isoforms ($5\times$) alongside ultra-deep housekeeping genes ($10^5\times$) and 80-way equal-abundance repeat families without global coverage cutoffs.
3. **Unified Full-Space MDL Column Generation (Single Null):** Isoform support and abundances are inferred globally via exact fractional Dinkelbach pricing over an Aho-Corasick subpath automaton with self-estimated exponential 3'-decay $\hat{\gamma}_{3'}$, combined with full-length MEU and residual-flow conservation proposals evaluated strictly against **one single full-space null model** (`null_mdl`) and one unified Branch-Aware Unique-Edge Two-Part Rissanen MDL objective across both reference-guided and de novo graphs.
4. **Honest Bridge-Swap Phasing Certification & Cross-Cell Lifting:** Internal shared exons whose flanking alternative exons lack discriminating spanning reads ($Z_{\text{phase}}^2 < \chi^2_{1,0.99}$) are explicitly flagged as unphased rather than silently emitting chimeras. When multi-cell/multi-sample strata exist, nonnegative least-squares (NNLS) regression calibrated against a Bonferroni-corrected cell-permutation null resolves multi-isoform bridges.
5. **Smooth Monotone Duplicate Shrinkage, UMI Consensus-Union & Zero-Reference PARALLAX Bridge:** Bulk duplicate spikes are attenuated by one strictly monotone concave map $w_{\text{eff}}(c) = c$ for $c \le \tau$ and $\tau + \ln(1 + c - \tau)$ for $c > \tau$; compatible Hamming-1 UMI satellites merge via local MDL with exact birthday-collision multiplicity correction; and assembled transcripts feed straight into `weft annotate` (`parallax-align`) with per-transcript phasing certification preserved.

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

# Single-cell UMI-aware reference-guided assembly (uses CB/UB tags)
weft assemble --bam scrna.bam --ref genome.fa --umi -o scrna_isoforms.gtf

# De novo assembly straight from raw FASTQ/FASTQ.gz (paired-end or single-end/long reads)
weft assemble -1 R1.fq.gz -2 R2.fq.gz --stranded reverse -t 16 -o denovo_transcripts.fa

# Zero-reference de novo assembly + automatic PARALLAX protein/ortholog annotation
weft assemble -1 R1.fq.gz -2 R2.fq.gz -o denovo.fa --annotate-db uniprot.fa --annotate-out annotations.tsv
```

### Python API

```python
import weft

# Reference-guided (short, long, or hybrid BAM/SAM/CRAM; unified C++20/OpenMP front-end)
txs = weft.assemble_reference(["short.bam", "ont.bam"], "hybrid.gtf", ref_fasta="genome.fa")

# Pure de novo (compiled C++20/OpenMP backend)
res = weft.assemble_denovo("R1.fq.gz", "denovo.fa", r2_paths="R2.fq.gz", threads=16)

# Optional zero-reference protein annotation via PARALLAX
hits = weft.annotate_with_parallax("denovo.fa", "proteome.fa", out_tsv="annotations.tsv")
```

---

## Benchmarks (v0.2.0)

All benchmarks below were executed head-to-head against real installed incumbents (**StringTie 3.0.3**, **IsoQuant 4.2.0**, **RNA-Bloom 2.0.1**, **Trinity 2.16.5**, and **PARALLAX 0.2.0**) on a 32-vCPU x86\_64 machine (+ NVIDIA H100 80GB for PARALLAX) with zero dataset-specific tuning, every number stored verbatim in [`benchmarks/all_benchmarks.json`](benchmarks/all_benchmarks.json) and reproducible via [`benchmarks/run_benchmarks.py`](benchmarks/run_benchmarks.py).

### 1. Paradigm Evaluation, Null Calibration & Single-Cell Invariants

![Paradigm comparison, null calibration, and UMI/bridge invariants](figures/fig1_paradigm_comparison_and_invariants.png)

- **Null calibration:** `0` false transcripts across uniform unspliced genomic background at 1x, 2x, and 5x depth (1 Mb genome), pure random DNA FASTQs, shuffled splice junctions, and permuted cell barcodes.
- **Core numerical parity & front-end unity:** C++20 and pure-Python solvers produce identical isoform sets across `600/600` multi-seed random DAGs (abundances within floating-point tolerance), `80`-isoform equal-abundance star graphs, and `140`-node loci; BAM and SAM inputs route through the exact same C++20 front-end with identical output (`pytest tests/` — 24/24 passing).
- **UMI PCR distortion (3x-200x):** Recovers `140/140` true molecules with Pearson $r = 1.000$ and prevents chimeric merging of incompatible Hamming-1 satellites.

### 2. Accuracy Across Reference-Guided, Long-Read, Hybrid, De Novo & Real Public Datasets

![Head-to-head isoform accuracy benchmarks](figures/fig2_real_and_reference_benchmarks.png)

#### Reference-Guided & Hybrid Assembly (Official `gffcompare` Intron-Chain F1 / Base Prec / Wall-Clock)

Every row reports the exact same three metrics (**Intron-Chain F1 / Base Precision % / Wall-Clock Seconds**):

| Benchmark Dataset | WEFT v0.2.0 (IC F1 / Base Prec / Time) | StringTie 3.0.3 (IC F1 / Base Prec / Time) | IsoQuant 4.2.0 (IC F1 / Base Prec / Time) |
|---|---|---|---|
| **Human GRCh38 chr22 ONT** (158 isoforms) | **83.48** / 99.5% / 0.32s | 75.01 / 99.5% / 0.12s | 76.92 / 99.5% / 5.31s |
| **Human GRCh38 chr22 Hybrid** (Short+ONT) | **69.34** / 99.0% / 0.54s | 63.89 / 98.9% / 0.24s | — |
| **Lexogen SIRV 69-Isoform ONT** | **50.85** / 99.9% / 0.21s | 47.62 / 100.0% / 0.04s | 49.38 / 100.0% / 4.78s |
| **Lexogen SIRV 69-Isoform Hybrid** | **49.26** / 99.9% / 0.70s | 42.09 / 100.0% / 0.09s | — |
| **Real MinION Direct RNA (`SRR12961088`, 838K reads)** | 22.21 / 83.6% / 12.0s | 24.40 / 97.0% / 11.6s | **25.56** / 98.3% / 292.4s |
| **Real *S. pombe* NovaSeq PE (`SRR24726866`, 1M pairs)** | 64.15 / **88.1%** / 4.40s | **65.20** / 79.8% / 2.74s | — |
| **Human GRCh38 chr22 Short PE** (158 isoforms) | 36.47 / 98.9% / 0.51s | **51.51** / 98.9% / 0.17s | — |
| **Lexogen SIRV Short PE** (69 isoforms) | 24.58 / **100.0%** / 0.42s | **29.71** / 99.8% / 0.05s | — |
| **Real *D. melanogaster* HiSeq PE (`DRR051048`, 1M pairs)** | 15.48 / 94.7% / 4.72s | **22.24** / 97.3% / 3.63s | — |
| **Real *A. thaliana* HiSeq PE (`DRR016125`, 500K pairs)** | 5.21 / 95.5% / 1.95s | **9.48** / 98.5% / 1.81s | — |
| **Mouse chr9 4Mb Ultra-Sparse ONT** (IsoQuant test set) | 0.00 / 87.0% / 0.21s | 8.35 / 86.0% / 0.28s | **15.11** / 91.8% / 3.03s |

#### Pure De Novo Paired-End Assembly (F1 / Precision / Chimera % / Wall-Clock / Peak RAM)

| Benchmark Dataset | WEFT v0.2.0 (C++20/OpenMP) | RNA-Bloom 2.0.1 | Trinity 2.16.5 |
|---|---|---|---|
| **Human GRCh38 chr22** (158 isoforms) | 58.58 F1 / **82.0%** prec / **3.6%** chim / **0.84s** / **275 MB** | 57.35 F1 / 75.6% prec / 7.6% chim / 8.29s / 4578 MB | **60.49** F1 / 78.1% prec / 6.2% chim / 22.47s / 813 MB |
| **Lexogen SIRV 69-Isoform** | 49.50 F1 / 55.1% prec / **20.4%** chim / **0.41s** / **180 MB** | **51.73** F1 / 58.5% prec / 24.5% chim / 5.69s / 2124 MB | 46.86 F1 / 43.5% prec / 35.5% chim / 12.58s / 1083 MB |
| **Real *S. pombe* NovaSeq (`SRR24726866`, 500K pairs)** | 33.84 F1 / **88.6%** prec / **4.77%** chim / 111.7s / **2868 MB** | **34.75** F1 / 85.4% prec / 6.30% chim / 47.1s / 9423 MB | Timed out at >900s (26% complete) |

### 3. Systems Performance & Zero-Reference PARALLAX Annotation

![Systems scaling and zero-reference PARALLAX annotation](figures/fig3_systems_scaling_and_parallax_bridge.png)

- **Native C++20/OpenMP Direct BAM Speedup:** Reference-guided BAM ingestion runs **`12×–30×` faster** than v0.1.0 (`1.95s` on *Arabidopsis*, `4.40s` on *S. pombe*, `4.72s` on *Drosophila*, and `12.0s` on 838K MinION direct RNA — **`24.4×` faster than IsoQuant 4.2.0 (`292.4s`)**).
- **Memory & Speed vs Incumbents:** On Human chr22, WEFT runs **`16.4×` faster with `7.6×` less RAM** (`197 MB` vs `1,497 MB`) than IsoQuant 4.2.0 on ONT, and **`9.9×` faster with `16.6×` less RAM** (`276 MB` vs `4,578 MB`) than RNA-Bloom 2.0.1 and **`26.8×` faster** than Trinity 2.16.5 in de novo mode. On real *S. pombe* 500K pairs, WEFT achieves `33.84` vs RNA-Bloom `34.75` F1 with higher precision (`88.6%` vs `85.4%`), `24%` lower chimerism (`4.77%` vs `6.30%`), and **`3.3×` less RAM** (`2.87 GB` vs `9.42 GB`), whereas Trinity timed out after 15 minutes.
- **Zero-Reference PARALLAX 0.2.0 Annotation (Live on WEFT v0.2.0 Contigs):** Searching the 300 longest real *S. pombe* de novo WEFT v0.2.0 transcripts against 500 *S. pombe* proteins on an NVIDIA H100 completed in **99.4s** (`11.8s` index + `87.7s` search), annotating **154** transcripts across **96** unique proteins (`68.6%` mean identity, **`81` transcripts at 100.0% amino-acid identity**, `85.1%` phasing-certified, top `E = 5.4e-244`, bitscore `838.1`).

---

## Audited Fixed Constants & Honest Limitations

### Complete Fixed Constants Audit (Zero Dataset-Specific Tuning)
WEFT exposes zero coverage, FPKM/TPM, or $k$-mer tuning knobs; every benchmark ran with the exact same compiled binary and the following audited fixed defaults:
- **Core solver (`weft_core.cpp`, `core.py`):** FWER $\alpha = 0.01$; bridge-swap threshold $\chi^2_{1,0.99} = 6.635$; default NB dispersion $\phi = 0.05$ (empirical branch-free clamp $[0.02, 0.15]$, single-exon background floor $\phi_{\text{bg}} \ge 0.25$); 3'-decay cap $\gamma_{3'} \le 0.005\,\text{bp}^{-1}$; reference span clamp $[50, 500]$ bp; branching-fork structural weight $0.5 \ln L$; background jump cap `4`; dust path floor `< 2.0` molecules; residual-flow proposal edge floor `0.5` / observed weight `0.15` / step offset `-0.5`; runtime iteration/scaling guards (`256` CG steps, `120` EM steps, `6` Dinkelbach sweeps, suffix depth `12`, 2-opt skipped above `32` paths, bottom-16 backward pruning above `24` paths).
- **Reference-guided front-end (`weft_bam_ref.hpp`, `ref_graph.py`):** Minimum splice intron `20` bp; minimum junction count `2`; canonical motif pseudo-counts (`+50` GT-AG, `+5` GC-AG/AT-AC, Jeffreys `+0.5`); empirical canonical frequency `>= 1%`; non-canonical error multiplier `5×` (`n_branches = 16` vs `3`, parent floor `0.25 × max_iv_cnt`); junction snapping radii (`0` if `err < 0.015` and canonical, else `1–8` bp; micro-snap window `±4` bp when `err >= 0.02`); retained-intron error rate `0.05` (`>= 2` full-span reads); non-intronic island dip / locus bundle gap `50` bp (paired-end mate bridge `<= 350` bp, mate cluster span `<= 25,000` bp, unique-bridge `<= 4` hops); outer non-spliced segment floor `1%` of locus peak junction; internal alt-TSS/TES long-read criteria (`>= 3` nodes, `>= 450` bp span, `>= 400` exonic bp, `>= 5` hits, `>= 40` bp exon, `>= 45%` within `±15` bp, `eps = 0.05/0.03`); BAM header safety caps (`64 MB` text/record, `2M` refs, `4096` bp name).
- **De novo front-end (`weft_core.cpp`):** Birthday-paradox collision bound `0.02` with $k \in [19, 31]$ (and $\le \text{med\_len}/3$); 2-bit counting Bloom filter above `5M` input bases (with k-mer spectrum error estimator $1 - p_{\text{solid}}^{1/k}$ when active, error rate clamp $[0.002, 0.10]$); dead-end tip length `<= 2k + 4`; read-anchored gap bridge (`>= 2` independent bridging reads, window `k + 45` bp) and paired-end overlap `>= 13` bp (`>= 2` pairs); unstranded reverse-complement dedup `>= 75%` of `32` sampled interior k-mers; minimum emitted contig length `max(100, 2k)` bp.
- **Duplicate shrinkage, UMI & cross-cell (`umi.py`, `cross_cell.py`):** Monotone concave duplicate shrinkage threshold $\tau = \max(5 m_{\text{med}}, 10)$; UMI space cap $4^{\min(L, 12)}$ and consensus error exponent cap `3`; cross-cell NNLS phasing minimums (`>= 5` valid cells with `>= 2.0` reads, `std >= 0.05`, `400–2,000` adaptive permutations, Bonferroni `p < 0.01/n_bridges`, `R² >= 0.80`, transition weight `>= 0.10`).

### Honest Limitations
1. **Short-read-only multi-isoform recall & ultra-sparse ONT:** On short-read-only multi-exon eukaryotic datasets (`Human chr22 PE` `36.5` vs StringTie `51.5`, *Drosophila* `15.5` vs `22.2`, *Arabidopsis* `5.2` vs `9.5`, `SIRV PE` `24.6` vs `29.7`, *S. pombe* ref `64.2` vs `65.2`) and ultra-sparse ONT (`mouse chr9` test set `0.0` vs `8.35`/`15.11`), WEFT trades low-depth short-read sensitivity for strict single-null precision and zero uniform-background false positives.
2. **Large single-end shared-repeat gene families in de novo mode:** In pure single-end de novo mode, very large gene families sharing an identical internal repeat (e.g., 100 transcripts sharing one 300-bp repeat without paired-end mates) collapse into a single high-degree de Bruijn component where unspanned repeat resolution fails (paired-end reads mitigate this via mate threading).
3. **Cross-cell phasing identifiability & clumpy background nulls:** Cross-cell NNLS phasing assumes molecule-level isoform proportions covary across cells; if upstream and downstream exons are independently co-regulated across cells without physical linkage, cell-level covariance can still certify a false linkage. Null calibration (`0` false transcripts at 1x-5x) applies to uniform unspliced genomic background; strongly clumped (gamma-rate) intronic piles can emit ~2 false single-exon calls per Mb.
4. **Noisy long-read de novo assembly:** High-error (>5%) raw ONT/PacBio de novo assembly without a reference genome requires overlap-consensus graphs rather than exact $k$-mers (use reference-guided mode for raw noisy long reads).

---

## License & Citation

Released under the **MIT License** (`Copyright (c) 2026 Alexander Tarashansky, OpenEvidence`). See [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff).
