# WEFT

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/weft/blob/main/paper/WEFT.pdf)


https://github.com/user-attachments/assets/fc64da76-7541-46c2-b06d-e159f8dc4e75

**Unified Zero-Tuning De Novo and Reference-Guided Isoform Transcriptome Assembler**

WEFT (`weft-asm`) assembles full-length transcript isoforms across **short reads (Illumina paired-end/single-end)**, **long reads (PacBio Iso-Seq / ONT cDNA & direct RNA)**, **hybrid short+long datasets**, and **UMI-tagged single-cell RNA-seq** using **one unified C++20/OpenMP inference core**—operating seamlessly both **with a reference genome (native C++20/OpenMP direct BGZF/BAM front-end, with SAM/CRAM and `--umi` routed through the exact same binary front-end)** and **de novo (raw FASTQ/FASTA)** with **zero tuning knobs** (no dataset-specific FPKM, TPM, coverage, or $k$-mer flags), and connecting directly to [**PARALLAX**](https://pypi.org/project/parallax-align/) (`pip install parallax-align`) for zero-reference protein and ortholog annotation. *(Note: the linked PDF preprint `paper/WEFT.pdf` documents the v0.2.0 architecture; v0.3.0 adds the error-rate-calibrated jitter consolidation, intronic overhang guard, decay-calibrated Kirchhoff flow-excess alt-TSS/TES detection, and Shannon branch-only structural MDL summarized below.)*

---

## Core Architecture

1. **Unified Molecule Evidence Substrate:** Both reference-guided splice graphs (parsed directly from `.bam` files in native C++20/OpenMP via `zlib` with strict BGZF EOF and header bounds validation; `.sam`/`.cram` and `--umi` inputs route through the exact same C++20 front-end) and compacted de Bruijn graphs (from raw FASTQs, with birthday-bound $k$-mer sizing, 2-bit packed OpenMP C++20 indexing, and read-anchored gap bridge contraction requiring $\ge 2$ independent reads) compile to the exact same oriented segment DAG $G=(V,E)$ and phased Molecule Evidence Units (MEUs).
2. **Error-Rate-Calibrated Splice Consolidation & Clean Overhang Filtering:** Splice junctions are consolidated via inverse-variance Bayes posteriors with continuous error-rate-calibrated canonical jitter merging (collapsing noisy alignment shifts that fail `local_channel_mdl_branch_test` at each read's own empirical error rate `meps` while preserving genuine alternative splice sites) and validated uniformly (`cnt >= 2` tested by `local_channel_mdl_branch_test` at `max(1e-3, meps^2)`), filtering $<20$ bp intronic overhang stubs while retaining full exons and intronic polyadenylation/alt-TSS extensions.
3. **Decay-Calibrated Kirchhoff Flow-Excess Alt-TSS/TES & Exact Shannon Branch-Only MDL:** Isoform support and abundances are inferred globally via exact fractional Dinkelbach pricing over an Aho-Corasick subpath automaton with self-estimated exponential 3'-decay $\hat{\gamma}_{3'}$, residual-flow candidate generation, and a single decay-calibrated Kirchhoff flow-excess test for internal alternative starts/terminations (leave-one-out empirical per-base coverage decay across each exon)—all evaluated strictly against **one single full-space null model** (`null_mdl`) and exact Shannon branching-edge structural MDL (linear constitutive edges carry 0 branching entropy) across both reference-guided and de novo graphs.
4. **Honest Bridge-Swap Phasing Certification & Cross-Cell Lifting:** Internal shared exons whose flanking alternative exons lack discriminating spanning reads ($Z_{\text{phase}}^2 < \chi^2_{1,0.99}$) are explicitly flagged as unphased rather than silently emitting chimeras. When multi-cell/multi-sample strata exist, nonnegative least-squares (NNLS) regression calibrated against a Bonferroni-corrected cell-permutation null resolves multi-isoform bridges.
5. **Smooth Monotone Duplicate Shrinkage, Native UMI Consensus-Union & Zero-Reference PARALLAX Bridge:** Bulk duplicate spikes are attenuated by one strictly monotone concave map $w_{\text{eff}}(c) = c$ for $c \le \tau$ and $\tau + \ln(1 + c - \tau)$ for $c > \tau$; compatible Hamming-1 UMI satellites merge via local MDL with exact birthday-collision multiplicity correction (dropping untagged reads inside UMI-tagged loci); and assembled transcripts feed straight into `weft annotate` (`parallax-align`) with per-transcript phasing certification preserved.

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

## Benchmarks (v0.3.0)

All benchmarks below were executed head-to-head against real installed incumbents (**StringTie 3.0.3**, **IsoQuant 4.2.0**, **RNA-Bloom 2.0.1**, **Trinity 2.16.5**, and **PARALLAX 0.2.0**) on a 32-vCPU x86\_64 machine (+ NVIDIA H100 80GB for PARALLAX) with zero dataset-specific tuning, every number stored verbatim in [`benchmarks/all_benchmarks.json`](benchmarks/all_benchmarks.json) and reproducible via [`benchmarks/run_benchmarks.py`](benchmarks/run_benchmarks.py).

### 1. Paradigm Evaluation, Null Calibration & Single-Cell Invariants

![Paradigm comparison, null calibration, and UMI/bridge invariants](figures/fig1_paradigm_comparison_and_invariants.png)

- **Null calibration & 3'-bias control:** `0` false transcripts across uniform unspliced genomic background at 0.2x–5x depth, `2%` motif-random splice-gap nulls, AND `0.2%–2%` **GT-AG-targeted** one-off splice-gap nulls at 1x–5x depth (both with and without `--ref`), `0` within-locus false internal starts under steep 3' coverage bias (half-life down to 346 bp across 1.5-kb internal exons), plus pure random DNA FASTQs, shuffled splice junctions, and permuted cell barcodes.
- **Core numerical parity & front-end unity:** C++20 and pure-Python solvers produce identical isoform sets across `600/600` multi-seed random DAGs (abundances within floating-point tolerance), `80`-isoform equal-abundance star graphs, and `140`-node loci; BAM, SAM, and `--umi` inputs route through the exact same C++20 front-end (`pytest tests/` — 29/29 passing).
- **UMI PCR distortion (3x-200x):** Recovers `140/140` true molecules with Pearson $r = 1.000$ and prevents chimeric merging of incompatible Hamming-1 satellites.

### 2. Accuracy Across Reference-Guided, Long-Read, Hybrid, De Novo & Real Public Datasets

![Head-to-head isoform accuracy benchmarks](figures/fig2_real_and_reference_benchmarks.png)

#### Reference-Guided & Hybrid Assembly (Official `gffcompare` Intron-Chain F1 / Base Prec / Wall-Clock)

Every row reports the exact same three metrics (**Intron-Chain F1 / Base Precision % / Wall-Clock Seconds**):

| Benchmark Dataset | WEFT v0.3.0 (IC F1 / Base Prec / Time) | StringTie 3.0.3 (IC F1 / Base Prec / Time) | IsoQuant 4.2.0 (IC F1 / Base Prec / Time) |
|---|---|---|---|
| **Human GRCh38 chr22 ONT** (158 isoforms) | **83.50** / 99.5% / 0.34s | 75.01 / 99.5% / 0.12s | 76.92 / 99.5% / 5.31s |
| **Human GRCh38 chr22 Hybrid** (Short+ONT) | **73.93** / 98.8% / 0.56s | 63.89 / 98.9% / 0.24s | — |
| **Human GRCh38 chr22 Short PE** (158 isoforms) | 48.43 / 98.8% / 0.54s | **51.51** / 98.9% / 0.17s | — |
| **Lexogen SIRV 69-Isoform ONT** | **55.06** / **100.0%** / 0.24s | 47.62 / 100.0% / 0.04s | 49.38 / 100.0% / 4.78s |
| **Lexogen SIRV 69-Isoform Hybrid** | **56.20** / **100.0%** / 0.42s | 42.09 / 100.0% / 0.09s | — |
| **Lexogen SIRV Short PE** (69 isoforms) | **30.93** / **100.0%** / 0.34s | 29.71 / 99.8% / 0.05s | — |
| **Real MinION Direct RNA (`SRR12961088`, 838K reads)** | **33.59** / 81.5% / **6.8s** | 24.40 / 97.0% / 11.6s | 25.56 / 98.3% / 292.4s |
| **Real *S. pombe* NovaSeq PE (`SRR24726866`, 1M pairs)** | **66.10** / **88.3%** / 4.47s | 65.20 / 79.8% / 2.74s | — |
| **Real *D. melanogaster* HiSeq PE (`DRR051048`, 1M pairs)** | 16.91 / 94.8% / 4.32s | **22.24** / 97.3% / 3.63s | — |
| **Real *A. thaliana* HiSeq PE (`DRR016125`, 500K pairs)** | 5.63 / 94.9% / **1.76s** | **9.48** / 98.5% / 1.81s | — |
| **Mouse chr9 4Mb Ultra-Sparse ONT** (IsoQuant test set) | 3.24 / **93.2%** / **0.23s** | 8.35 / 86.0% / 0.28s | **15.11** / 91.8% / 3.03s |

#### Pure De Novo Paired-End Assembly (F1 / Precision / Chimera % / Wall-Clock / Peak RAM)

| Benchmark Dataset | WEFT v0.3.0 (C++20/OpenMP) | RNA-Bloom 2.0.1 | Trinity 2.16.5 |
|---|---|---|---|
| **Human GRCh38 chr22** (158 isoforms) | 58.58 F1 / **82.0%** prec / **3.6%** chim / **0.90s** / **275 MB** | 57.35 F1 / 75.6% prec / 7.6% chim / 8.29s / 4578 MB | **60.49** F1 / 78.1% prec / 6.2% chim / 22.47s / 813 MB |
| **Lexogen SIRV 69-Isoform** | 49.50 F1 / 55.1% prec / **20.4%** chim / **0.41s** / **180 MB** | **51.73** F1 / 58.5% prec / 24.5% chim / 5.69s / 2124 MB | 46.86 F1 / 43.5% prec / 35.5% chim / 12.58s / 1083 MB |
| **Real *S. pombe* NovaSeq (`SRR24726866`, 500K pairs)** | 33.98 F1 / **88.6%** prec / **4.76%** chim / 119.1s / **2867 MB** | **34.75** F1 / 85.4% prec / 6.30% chim / 47.1s / 9423 MB | Timed out at >900s (26% complete) |

### 3. Systems Performance & Zero-Reference PARALLAX Annotation

![Systems scaling and zero-reference PARALLAX annotation](figures/fig3_systems_scaling_and_parallax_bridge.png)

- **Speed & Memory vs Incumbents:**
  - On **Real 838K MinION Direct RNA (`SRR12961088`)**, WEFT v0.3.0 finishes in **`6.81s`** (`696 MB`) — **`1.71×` faster than C++ StringTie 3.0.3 `-L` (`11.6s`)** and **`42.9×` faster than IsoQuant 4.2.0 (`292.4s`)** while beating both by `+8.0` to `+9.2` IC F1!
  - On **Human chr22 ONT**, WEFT runs **`15.4×` faster with `7.6×` less RAM** (`198 MB` vs `1,497 MB`) than IsoQuant 4.2.0 (`83.50` vs `76.92` F1). On **chr22 De Novo**, WEFT runs **`9.2×` faster with `16.6×` less RAM** (`275 MB` vs `4,578 MB`) than RNA-Bloom 2.0.1 (`58.58` vs `57.35` F1) and **`24.9×` faster** than Trinity 2.16.5 (`60.49` F1). On real *S. pombe* 500K pairs, WEFT uses **`3.3×` less RAM** (`2.87 GB` vs `9.42 GB`) with higher precision (`88.6%` vs `85.4%`) and `25%` lower chimerism (`4.74%` vs `6.30%`), while Trinity timed out after 15 minutes.
- **Zero-Reference PARALLAX 0.2.0 Annotation:** Searching the 300 longest real *S. pombe* de novo WEFT transcripts (from v0.2.0 de novo run; v0.3.0 de novo achieves slightly higher recall `1,528` vs `1,520`) against 500 *S. pombe* proteins on an NVIDIA H100 completed in **99.4s** (`11.8s` index + `87.7s` search), annotating **154** transcripts across **96** unique proteins (`68.6%` mean identity, **`81` transcripts at 100.0% amino-acid identity**, `85.1%` phasing-certified, top `E = 5.4e-244`, bitscore `838.1`).

---

## Audited Fixed Constants & Honest Limitations

### Complete Fixed Constants Audit (Zero Dataset-Specific Tuning)
WEFT exposes zero coverage, FPKM/TPM, or $k$-mer tuning knobs; every benchmark ran with the exact same compiled binary and the following audited fixed defaults:
- **Core solver (`weft_core.cpp`, `core.py`):** FWER $\alpha = 0.01$; bridge-swap threshold $\chi^2_{1,0.99} = 6.635$; default NB dispersion $\phi = 0.05$ (empirical branch-free clamp $[0.02, 0.15]$, single-exon background floor $\phi_{\text{bg}} \ge 0.25$); 3'-decay cap $\gamma_{3'} \le 0.005\,\text{bp}^{-1}$; reference span clamp $[50, 500]$ bp; branching-fork structural weight $0.5 \ln L$ (linear constitutive edges carry 0 branching bits); background jump cap `4` (`eps` floor `1e-3`); dust path floor `< 2.0` molecules; residual-flow proposal edge floor `0.5` / observed weight `0.15` / step offset `-0.5`; runtime iteration/scaling guards (`256` CG steps, `120` EM steps, `6` Dinkelbach sweeps, suffix depth `12`, 2-opt skipped above `32` paths, bottom-16 backward pruning above `24` paths).
- **Reference-guided front-end (`weft_bam_ref.hpp`, `ref_graph.py`):** Minimum splice intron `20` bp; minimum intronic segment length `20` bp (excludes $<20$ bp alignment overhang stubs); uniform intron support floor `cnt >= 2` validated via `local_channel_mdl_branch_test` with `eps_j = max(1e-3, meps^2)` (`5×` for non-canonical motifs, `n_branches = 16` vs `3`, parent floor `0.25 × max_iv_cnt`); mixture-mean locus `dag.eps_hat = max(1e-3, mean_e^2)`; canonical motif pseudo-counts (`+50` GT-AG, `+5` GC-AG/AT-AC, Jeffreys `+0.5`, empirical canonical frequency `>= 1%`); junction snapping radii (`0` if `err < 0.015` and canonical, else `1–8` bp; micro-snap window `±4` bp when `err >= 0.02`; canonical neighbor merge gated by `local_channel_mdl_branch_test` at `meps`); retained-intron error rate `0.05` (`>= 2` full-span reads); non-intronic island dip / locus bundle gap `50` bp (paired-end mate dip bridge `<= 350` bp, mate cluster span `<= 25,000` bp, unique-bridge `<= 4` hops); outer non-spliced segment floor `1%` of locus peak junction; internal alt-TSS/TES detection via single-molecule long-read sharp peaks (`unpaired`, `aln_bp >= 250`, `span >= 300`, `>= 3` nodes, `>= 5` hits, `>= 40` bp exon, `>= 45%` within `±15` bp, `eps = 0.05/0.03`) OR a single leave-one-out decay-calibrated Kirchhoff flow-excess test (`local_channel_mdl_branch_test(exc, f_tot, p0(u), ...)` with `p0(u) = min(0.95, 1 - 0.65 * exp(-gamma_loo * L_u))`, `gamma_loo` clamped to `[0, 0.005]`, abstaining when no other internal exon exists to calibrate decay; `0.65` baseline allowance in `p0`); BAM header safety caps (`64 MB` text/record, `2M` refs, `4096` bp name). *(Note: `backend="python"` is maintained as a numerical reference for the core MDL solver; BAM/SAM/CRAM and `--umi` production runs all execute the unified C++20 front-end.)*
- **De novo front-end (`weft_core.cpp`):** Birthday-paradox collision bound `0.02` with $k \in [19, 31]$ (and $\le \text{med\_len}/3$); 2-bit counting Bloom filter above `5M` input bases (with k-mer spectrum error estimator $1 - p_{\text{solid}}^{1/k}$ when active, error rate clamp $[0.002, 0.10]$); dead-end tip length `<= 2k + 4`; read-anchored gap bridge (`>= 2` independent bridging reads, window `k + 45` bp) and paired-end overlap `>= 13` bp (`>= 2` pairs); unstranded reverse-complement dedup `>= 75%` of `32` sampled interior k-mers; minimum emitted contig length `max(100, 2k)` bp.
- **Duplicate shrinkage, UMI & cross-cell (`umi.py`, `cross_cell.py`):** Monotone concave duplicate shrinkage threshold $\tau = \max(5 m_{\text{med}}, 10)$; UMI space cap $4^{\min(L, 12)}$ and consensus error exponent cap `3`; cross-cell NNLS phasing minimums (`>= 5` valid cells with `>= 2.0` reads, `std >= 0.05`, `400–2,000` adaptive permutations, Bonferroni `p < 0.01/n_bridges`, `R² >= 0.80`, transition weight `>= 0.10`).

### Honest Limitations
1. **Sparse whole-genome short-read eukaryotes & ultra-sparse ONT:** While WEFT v0.3.0 leads StringTie 3.0.3 on Lexogen SIRV PE (`30.93` vs `29.71`) and *S. pombe* PE (`66.10` vs `65.20`) and narrows Human chr22 PE from `36.47` (v0.2.0) to `48.43` (vs `51.51`), on sparse whole-genome metazoan/plant short-read runs (*Drosophila* `DRR051048` `16.91` vs `22.24`, *Arabidopsis* `DRR016125` `5.63` vs `9.48`) and ultra-sparse ONT (`mouse chr9` `3.24` vs StringTie `-L` `8.35` / IsoQuant `15.11`), WEFT maintains higher intron-chain precision (`58.0%` vs `45.7%` on *Drosophila*, `30.8%` vs `25.9%` on *Arabidopsis*) and strictly zero uniform/GT-AG-gap background false positives at lower overall sensitivity.
2. **Large single-end shared-repeat gene families in de novo mode:** In pure single-end de novo mode, very large gene families sharing an identical internal repeat (e.g., 100 transcripts sharing one 300-bp repeat without paired-end mates) collapse into a single high-degree de Bruijn component where unspanned repeat resolution fails (paired-end reads mitigate this via mate threading).
3. **Cross-cell phasing identifiability & clumpy background nulls:** Cross-cell NNLS phasing assumes molecule-level isoform proportions covary across cells; if upstream and downstream exons are independently co-regulated across cells without physical linkage, cell-level covariance can still certify a false linkage. Null calibration (`0` false transcripts at 0.2x-5x including GT-AG-targeted splice gaps) applies to uniform unspliced genomic background; strongly clumped (gamma-rate) intronic piles can emit ~2 false single-exon calls per Mb.
4. **Noisy long-read de novo assembly:** High-error (>5%) raw ONT/PacBio de novo assembly without a reference genome requires overlap-consensus graphs rather than exact $k$-mers (use reference-guided mode for raw noisy long reads).

---

## License & Citation

Released under the **MIT License** (`Copyright (c) 2026 Alexander Tarashansky, OpenEvidence`). See [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff).
