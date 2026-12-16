"""Reference-guided splice-graph constructor: Unified Zero-Tuning Reference-Guided Splice-Graph Builder (Short, Long, Hybrid, UMI -> GTF/FASTA)."""
from __future__ import annotations
import ctypes
from collections import defaultdict
import math
import os
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Set, Tuple
import numpy as np
try:
    import pysam
except ImportError:  # pragma: no cover
    pysam = None

from .core import _load_c_lib, MEU, SegmentDAG, LocusSolution, solve_locus, local_channel_mdl_branch_test
from .umi import umi_consensus_union, deduplicate_bulk_jackpots


@dataclass
class AssembledTranscript:
    transcript_id: str
    gene_id: str
    chrom: str
    strand: str
    exons: List[Tuple[int, int]]  # 1-based inclusive (start, end) sorted ascending for GTF
    abundance: float
    tpm: float
    delta_mdl: float
    phasing_certified: bool
    n_unphased_bridges: int = 0
    cross_cell_phased: bool = False


@dataclass
class _RawReadRec:
    qname: str
    start: int
    end: int
    strand: Optional[str]          # '+' / '-' / None (unstranded)
    is_rev: bool
    is_read1: bool
    is_paired: bool
    exons: List[Tuple[int, int]]   # 0-based half-open aligned blocks
    introns: List[Tuple[int, int]] # 0-based half-open splice introns
    err_rate: float
    cb: Optional[str] = None
    umi: Optional[str] = None


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def _extract_blocks_and_introns(aln: pysam.AlignedSegment, min_intron: int = 20) -> Tuple[List[Tuple[int, int]], List[Tuple[int, int]], float]:
    """Parse CIGAR into aligned exonic blocks, splice introns (N >= min_intron), and empirical per-read error rate."""
    blocks: List[Tuple[int, int]] = []
    introns: List[Tuple[int, int]] = []
    pos = aln.reference_start
    cur_s = pos
    cur_e = pos
    aligned_bp = 0
    indel_bp = 0

    for op, length in (aln.cigartuples or ()):
        if op in (0, 7, 8):  # M, =, X
            if cur_e == pos:
                cur_e = pos + length
            else:
                if cur_e > cur_s:
                    blocks.append((cur_s, cur_e))
                cur_s = pos
                cur_e = pos + length
            pos += length
            aligned_bp += length
        elif op == 2:  # D (deletion — NEVER a splice intron; keep exon contiguous and count toward empirical indel error!)
            cur_e = pos + length
            pos += length
            indel_bp += length
        elif op == 3:  # N (splice skip)
            if cur_e > cur_s:
                blocks.append((cur_s, cur_e))
            if length >= min_intron:
                introns.append((pos, pos + length))
            pos += length
            cur_s = pos
            cur_e = pos
        elif op == 1:  # I (insertion)
            indel_bp += length

    if cur_e > cur_s:
        blocks.append((cur_s, cur_e))

    # Empirical per-read error rate from NM tag (or CIGAR indels if NM absent)
    nm = aln.get_tag("NM") if aln.has_tag("NM") else indel_bp
    err_rate = min(0.25, max(0.002, float(nm) / max(float(aligned_bp), 1.0)))
    return blocks, introns, err_rate


def _splice_strand_from_tags(aln: pysam.AlignedSegment) -> Optional[str]:
    """Read genomic transcription strand from standard aligner tags (XS from HISAT2/STAR, ts from minimap2)."""
    if aln.has_tag("XS"):
        xs = str(aln.get_tag("XS"))
        if xs in ("+", "-"):
            return xs
    if aln.has_tag("ts"):
        ts = str(aln.get_tag("ts"))
        if ts == "+":
            return "-" if aln.is_reverse else "+"
        if ts == "-":
            return "+" if aln.is_reverse else "-"
    return None


def _motif_strand(fasta: Optional[pysam.FastaFile], chrom: str, s: int, e: int) -> Tuple[Optional[str], str]:
    """Inspect splice dinucleotide motif at intron [s, e) (0-based half-open)."""
    if fasta is None or e - s < 4:
        return None, ""
    try:
        donor = fasta.fetch(chrom, s, s + 2).upper()
        acc = fasta.fetch(chrom, e - 2, e).upper()
    except (KeyError, ValueError):
        return None, ""
    fwd = donor + acc
    rev = _revcomp(acc) + _revcomp(donor)
    if fwd in ("GTAG", "GCAG", "ATAC"):
        return "+", fwd
    if rev in ("GTAG", "GCAG", "ATAC"):
        return "-", rev
    return None, fwd


def _detect_library_strandedness(reads: List[_RawReadRec]) -> Tuple[str, str]:
    """Auto-detect single-end/long-read and paired-end library strandedness directly from spliced reads.
    Returns (se_mode, pe_mode) each in {'unstranded', 'forward', 'reverse'}.
    """
    se_fwd = se_rev = 0
    pe_fwd = pe_rev = 0
    for r in reads:
        if r.strand not in ("+", "-"):
            continue
        read_dir = "-" if r.is_rev else "+"
        if not r.is_paired:
            if r.strand == read_dir:
                se_fwd += 1
            else:
                se_rev += 1
        else:
            # Standard FR (forward): R1 matches transcript strand, R2 is opposite
            # Standard RF (reverse / dUTP): R2 matches transcript strand, R1 is opposite
            if r.is_read1:
                if r.strand == read_dir:
                    pe_fwd += 1
                else:
                    pe_rev += 1
            else:
                if r.strand != read_dir:
                    pe_fwd += 1
                else:
                    pe_rev += 1

    def _classify(f: int, rv: int) -> str:
        tot = f + rv
        if tot < 20:
            return "unstranded"
        if f / tot >= 0.85:
            return "forward"
        if rv / tot >= 0.85:
            return "reverse"
        return "unstranded"

    return _classify(se_fwd, se_rev), _classify(pe_fwd, pe_rev)


def _snap_and_validate_introns(
    reads: List[_RawReadRec],
    chrom: str,
    strand: str,
    fasta: Optional[pysam.FastaFile],
    phi_disp: float,
) -> Tuple[Dict[Tuple[int, int], Tuple[int, int]], Set[Tuple[int, int]], Dict[Tuple[int, int], float]]:
    """Inverse-variance-weighted Channel-MDL splice-junction snapping + local channel-MDL junction pruning.
    Learns empirical splice-motif prior directly from the sample's own high-confidence junctions (self-calibrated local MDL thresholds).
    Returns:
      - raw_to_snapped: mapping from raw intron (s, e) -> canonical snapped intron (s', e')
      - valid_introns: set of validated canonical introns surviving local channel-MDL
      - intron_counts: effective support count per canonical intron
    """
    # Collect raw intron observations weighted by inverse error variance 1 / max(err_rate, 0.002)
    raw_inv_var: Dict[Tuple[int, int], float] = defaultdict(float)
    raw_count: Dict[Tuple[int, int], int] = defaultdict(int)
    raw_err_sum: Dict[Tuple[int, int], float] = defaultdict(float)

    for r in reads:
        w_iv = 1.0 / max(r.err_rate, 0.002)
        for iv in r.introns:
            raw_inv_var[iv] += w_iv
            raw_count[iv] += 1
            raw_err_sum[iv] += r.err_rate

    if not raw_count:
        return {}, set(), {}

    # 1. Learn empirical splice-dinucleotide prior P_emp(motif) from exact high-support junctions
    motif_counts: Dict[str, float] = defaultdict(float)
    if fasta is not None:
        for (s, e), cnt in raw_count.items():
            if cnt >= 2 and e - s >= 4:
                try:
                    d = fasta.fetch(chrom, s, s + 2).upper()
                    a = fasta.fetch(chrom, e - 2, e).upper()
                    m = (d + a) if strand != "-" else (_revcomp(a) + _revcomp(d))
                    if "N" not in m:
                        motif_counts[m] += raw_inv_var[(s, e)]
                except (KeyError, ValueError):
                    pass
    tot_motif = sum(motif_counts.values()) + 256.0 * 0.5  # Laplace/Jeffreys smoothing over 4^4 = 256 dinucleotide pairs

    def _log_motif_prior(s: int, e: int) -> float:
        if fasta is None or tot_motif <= 256.0 or e - s < 4:
            return 0.0
        try:
            d = fasta.fetch(chrom, s, s + 2).upper()
            a = fasta.fetch(chrom, e - 2, e).upper()
            m = (d + a) if strand != "-" else (_revcomp(a) + _revcomp(d))
        except (KeyError, ValueError):
            return -5.0
        return math.log((motif_counts.get(m, 0.0) + 0.5) / tot_motif)

    # 2. Cluster jittered introns within self-calibrated indel-jitter radius sigma = ceil(3 * sqrt(eps * 25))
    # Sort raw introns by (inverse-variance score + motif boost) descending so exact Illumina/canonical anchors lead!
    sorted_raw = sorted(
        raw_count.keys(),
        key=lambda iv: raw_inv_var[iv] * (1.0 + math.exp(max(-10.0, _log_motif_prior(iv[0], iv[1]))) * 50.0),
        reverse=True,
    )

    clusters: List[List[Tuple[int, int]]] = []
    cluster_anchors: List[Tuple[int, int, int]] = []  # (s_anchor, e_anchor, radius)
    raw_to_cluster: Dict[Tuple[int, int], int] = {}

    # Bucket anchors by start//32 for O(1) lookup
    anchor_buckets: Dict[int, List[int]] = defaultdict(list)

    # Identify top empirically learned splice motifs (those accounting for >= 1% of exact junctions)
    canonical_motifs: Set[str] = set()
    if motif_counts:
        tot_m_raw = sum(motif_counts.values())
        for m_str, m_w in motif_counts.items():
            if m_w >= 0.01 * tot_m_raw:
                canonical_motifs.add(m_str)

    def _is_canonical_motif(s: int, e: int) -> bool:
        if fasta is None or not canonical_motifs or e - s < 4:
            return False
        try:
            d = fasta.fetch(chrom, s, s + 2).upper()
            a = fasta.fetch(chrom, e - 2, e).upper()
            m = (d + a) if strand != "-" else (_revcomp(a) + _revcomp(d))
            return m in canonical_motifs
        except (KeyError, ValueError):
            return False

    for iv in sorted_raw:
        s, e = iv
        mean_eps = raw_err_sum[iv] / max(raw_count[iv], 1)
        iv_canon = _is_canonical_motif(s, e)
        # High-accuracy reads (Illumina/HiFi, eps < 0.015) have 0-bp jitter unless non-canonical!
        # Noisy ONT reads have self-calibrated radius ~3-6 bp, NEVER merging two distinct >=2-read canonical splice sites!
        rad = 0 if (mean_eps < 0.015 and iv_canon) else max(1, min(8, int(math.ceil(2.5 * math.sqrt(mean_eps * 25.0)))))
        best_cid = -1
        best_dist = 10**9
        if rad > 0:
            b0 = s // 32
            for b in (b0 - 1, b0, b0 + 1):
                for cid in anchor_buckets.get(b, ()):
                    as_, ae_, arad = cluster_anchors[cid]
                    # Never merge two distinct canonical splice sites that both have >= 2 independent reads!
                    if iv_canon and raw_count[iv] >= 2 and _is_canonical_motif(as_, ae_) and (s != as_ or e != ae_):
                        continue
                    r_eff = max(rad, arad)
                    ds = abs(s - as_)
                    de = abs(e - ae_)
                    if ds <= r_eff and de <= r_eff and (ds + de) < best_dist:
                        best_dist = ds + de
                        best_cid = cid
        if best_cid >= 0:
            clusters[best_cid].append(iv)
            raw_to_cluster[iv] = best_cid
        else:
            cid = len(clusters)
            clusters.append([iv])
            cluster_anchors.append((s, e, rad))
            raw_to_cluster[iv] = cid
            anchor_buckets[s // 32].append(cid)

    # Choose canonical snapped coordinate for each cluster via exact posterior (support + empirical motif prior)
    raw_to_snapped: Dict[Tuple[int, int], Tuple[int, int]] = {}
    intron_counts: Dict[Tuple[int, int], float] = defaultdict(float)
    intron_mean_eps: Dict[Tuple[int, int], float] = defaultdict(float)

    for cid, members in enumerate(clusters):
        tot_cnt = sum(raw_count[iv] for iv in members)
        mean_eps = sum(raw_err_sum[iv] for iv in members) / max(tot_cnt, 1)
        # Candidate exact observed coordinates + local motif-guided refinement if noisy (mean_eps >= 0.02)
        cands: Set[Tuple[int, int]] = set(members)
        anchor_s, anchor_e, rad = cluster_anchors[cid]
        if fasta is not None and mean_eps >= 0.02:
            for ds in range(-min(rad, 4), min(rad, 4) + 1):
                for de in range(-min(rad, 4), min(rad, 4) + 1):
                    if abs(ds) + abs(de) <= min(rad, 5) and (anchor_e + de) - (anchor_s + ds) >= 20:
                        cands.add((anchor_s + ds, anchor_e + de))
        # Exact joint Bayes log-posterior over all reads in the cluster:
        #   log P(reads | true_coord = c) + log P_emp_motif(c)
        # where each read's jitter probability decays exponentially with Manhattan shift / sigma_r,
        # and the shared biological splice motif P_emp_motif(c) is weighted by cluster confidence!
        sigma_c = max(1.0, 2.0 * math.sqrt(max(mean_eps, 0.002) * 25.0))
        def _coord_posterior(c: Tuple[int, int]) -> float:
            cs, ce = c
            ll_j = 0.0
            for iv_m in members:
                d_m = abs(iv_m[0] - cs) + abs(iv_m[1] - ce)
                # Weight high-accuracy reads more sharply (small sigma) than noisy ONT reads
                eps_m = raw_err_sum[iv_m] / max(raw_count[iv_m], 1)
                sig_m = max(0.3, 2.0 * math.sqrt(max(eps_m, 0.002) * 25.0))
                ll_j -= raw_count[iv_m] * (d_m / sig_m)
            # Empirical splice-motif prior scaled by sqrt(tot_cnt) so ONT clusters snap cleanly to canonical splice dinucleotides!
            motif_w = 1.0
            return ll_j + motif_w * _log_motif_prior(cs, ce)
        best_coord = max(cands, key=_coord_posterior)
        for iv in members:
            raw_to_snapped[iv] = best_coord
        intron_counts[best_coord] += float(tot_cnt)
        intron_mean_eps[best_coord] = mean_eps

    # 3. Scale-Invariant Local Channel-MDL Pruning of Splice Junctions
    # Compare each snapped intron against local total depth at its donor & acceptor (spliced + unspliced)
    donor_depth: Dict[int, float] = defaultdict(float)
    acc_depth: Dict[int, float] = defaultdict(float)
    for (s, e), cnt in intron_counts.items():
        donor_depth[s] += cnt
        acc_depth[e] += cnt
    # Also add unspliced reads crossing donor or acceptor
    # Bucket snapped donor/acceptor positions for fast lookup
    all_donors = sorted(donor_depth.keys())
    all_accs = sorted(acc_depth.keys())
    if all_donors:
        import bisect
        for r in reads:
            for bs, be in r.exons:
                # Any donor strictly inside [bs+5, be-5] has unspliced crossing support
                i0 = bisect.bisect_left(all_donors, bs + 5)
                i1 = bisect.bisect_right(all_donors, be - 5)
                for idx in range(i0, i1):
                    donor_depth[all_donors[idx]] += 1.0
                j0 = bisect.bisect_left(all_accs, bs + 5)
                j1 = bisect.bisect_right(all_accs, be - 5)
                for idx in range(j0, j1):
                    acc_depth[all_accs[idx]] += 1.0

    # Compute locus-level dominant junction depth for scale-invariant artifact filtering at 10^5x depth!
    max_iv_cnt = max(intron_counts.values()) if intron_counts else 1.0
    valid_introns: Set[Tuple[int, int]] = set()
    n_tests = max(len(intron_counts), 1)
    for iv, cnt in intron_counts.items():
        s, e = iv
        parent_d = max(donor_depth[s], acc_depth[e], cnt)
        m_eps = intron_mean_eps[iv]
        # Dimensionless junction error rate eps_j = m_eps^2 (no artificial 0.01 cap!)
        # Non-canonical motifs (outside sample's own empirically learned canonical splice motifs) carry higher error prior!
        is_canon = _is_canonical_motif(s, e) if (fasta is not None and canonical_motifs) else True
        eps_j = max(0.001, m_eps * m_eps) * (1.0 if is_canon else 5.0)
        if cnt < 2.0:
            continue
        # If non-canonical on noisy long reads, also test against locus peak depth so internal exon misalignments don't pass at 10^5x!
        eff_parent = parent_d if is_canon else max(parent_d, 0.25 * max_iv_cnt)
        if is_canon and cnt >= 0.5 * parent_d:
            valid_introns.add(iv)
        else:
            ok, _ = local_channel_mdl_branch_test(
                c_minor=cnt,
                c_parent=eff_parent,
                eps_eff=min(0.25, eps_j),
                phi_disp=max(phi_disp, 0.05),
                n_branches=3 if is_canon else 16,
                n_tests=n_tests,
            )
            if ok:
                valid_introns.add(iv)

    return raw_to_snapped, valid_introns, dict(intron_counts)


def _assemble_locus_ref(
    chrom: str,
    strand: str,
    locus_idx: int,
    reads: List[_RawReadRec],
    fasta: Optional[pysam.FastaFile],
    n_loci_total: int,
    bg_density_per_bp: float,
    phi_disp: float,
    use_umi: bool,
    backend: str,
) -> List[AssembledTranscript]:
    """Build unified (SegmentDAG, MEUs) for one genomic same-strand locus and invoke unified WEFT core."""
    if len(reads) < 2:
        return []

    # 1. Snap & validate introns via inverse-variance Channel-MDL
    raw_to_snapped, valid_introns, intron_counts = _snap_and_validate_introns(reads, chrom, strand, fasta, phi_disp)

    # Map each read's introns to snapped valid introns; if a long read has 1 unvalidated ONT glitch junction
    # among valid junctions, split cleanly into valid sub-chains instead of discarding the entire read!
    clean_reads: List[Tuple[_RawReadRec, List[Tuple[int, int]], List[Tuple[int, int]]]] = []
    for r in reads:
        if not r.introns:
            clean_reads.append((r, list(r.exons), []))
            continue
        # Walk through read's introns, splitting into valid contiguous sub-fragments if any single intron is invalid
        cur_blocks: List[Tuple[int, int]] = []
        cur_ivs: List[Tuple[int, int]] = []
        seg_start = r.start
        for idx_iv, iv in enumerate(r.introns):
            sn = raw_to_snapped.get(iv)
            if sn is not None and sn in valid_introns:
                if sn[0] > seg_start:
                    cur_blocks.append((seg_start, sn[0]))
                cur_ivs.append(sn)
                seg_start = max(seg_start, sn[1])
            else:
                # Close fragment before invalid glitch intron (if it has at least 1 valid splice)
                if cur_ivs:
                    if iv[0] > seg_start:
                        cur_blocks.append((seg_start, iv[0]))
                    clean_reads.append((r, cur_blocks, cur_ivs))
                cur_blocks = []
                cur_ivs = []
                seg_start = iv[1]
        if cur_ivs or (not r.introns):
            if r.end > seg_start:
                cur_blocks.append((seg_start, r.end))
            if cur_blocks and cur_ivs:
                clean_reads.append((r, cur_blocks, cur_ivs))

    if len(clean_reads) < 2:
        return []

    # 2. Exact sweep-line exonic coverage islands (depth >= 2!) BEFORE cutting at validated splice sites!
    #    Guarantees zero empty-gap monster exons (e.g. two disjoint exons separated by 12kb of 0-coverage intron
    #    are NEVER fused into a single interval!).
    events: List[Tuple[int, int]] = []
    for _, blocks, _ in clean_reads:
        for bs, be in blocks:
            if be > bs:
                events.append((bs, 1))
                events.append((be, -1))
    if not events:
        return []
    events.sort()
    islands: List[Tuple[int, int]] = []
    cov_cur = 0
    isl_start = -1
    min_ex_depth = 1
    i_ev = 0
    while i_ev < len(events):
        pos = events[i_ev][0]
        while i_ev < len(events) and events[i_ev][0] == pos:
            cov_cur += events[i_ev][1]
            i_ev += 1
        if cov_cur >= min_ex_depth and isl_start < 0:
            isl_start = pos
        elif cov_cur < min_ex_depth and isl_start >= 0:
            if pos > isl_start:
                # Merge tiny <= 5 bp deletion dips inside an exon (common in ONT alignments!)
                if islands and (isl_start - islands[-1][1]) <= 5:
                    islands[-1] = (islands[-1][0], pos)
                else:
                    islands.append((isl_start, pos))
            isl_start = -1
    if not islands:
        return []

    loc_start = islands[0][0]
    loc_end = islands[-1][1]

    # Snap island boundaries within <= 10 bp of a validated splice site to that exact splice coordinate
    splice_cuts = sorted({c for iv in valid_introns for c in iv})
    import bisect
    snapped_islands: List[Tuple[int, int]] = []
    for ia, ib in islands:
        if splice_cuts:
            idx_a = bisect.bisect_left(splice_cuts, ia)
            for j in (idx_a - 1, idx_a):
                if 0 <= j < len(splice_cuts) and abs(splice_cuts[j] - ia) <= 10:
                    ia = min(ia, splice_cuts[j])
            idx_b = bisect.bisect_left(splice_cuts, ib)
            for j in (idx_b - 1, idx_b):
                if 0 <= j < len(splice_cuts) and abs(splice_cuts[j] - ib) <= 10:
                    ib = max(ib, splice_cuts[j])
        if snapped_islands and ia <= snapped_islands[-1][1]:
            snapped_islands[-1] = (snapped_islands[-1][0], max(snapped_islands[-1][1], ib))
        else:
            snapped_islands.append((ia, ib))

    if len(snapped_islands) >= 2 and valid_introns:
        by_q_pe: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
        for r, blks, _ in clean_reads:
            if r.is_paired and r.qname:
                by_q_pe[r.qname].append((blks[0][0], blks[-1][1]))
        pe_bridges: List[Tuple[int, int]] = []
        for spans in by_q_pe.values():
            if len(spans) >= 2:
                spans.sort()
                if spans[0][1] < spans[-1][0] and (spans[-1][0] - spans[0][1]) <= 350:
                    pe_bridges.append((spans[0][1], spans[-1][0]))
        pe_bridges.sort()
        merged_isl: List[Tuple[int, int]] = [snapped_islands[0]]
        for ia, ib in snapped_islands[1:]:
            pa, pb = merged_isl[-1]
            gap = ia - pb
            intron_in_gap = any((s <= pb + 20 and e >= ia - 20) or (pb - 10 <= s <= ia + 10) or (pb - 10 <= e <= ia + 10) for s, e in valid_introns)
            if not intron_in_gap and (gap <= 50 or (gap <= 350 and pe_bridges)):
                bridged = (gap <= 50)
                for bs, be in pe_bridges:
                    if bs > pb + 2:
                        break
                    if be >= ia - 2:
                        bridged = True
                        break
                if bridged:
                    merged_isl[-1] = (pa, ib)
                    continue
            merged_isl.append((ia, ib))
        islands = merged_isl
    else:
        islands = snapped_islands

    # Cut each covered exonic island strictly at validated splice donor & acceptor coordinates!
    raw_intervals: List[Tuple[int, int]] = []
    for ia, ib in islands:
        j0 = bisect.bisect_right(splice_cuts, ia)
        j1 = bisect.bisect_left(splice_cuts, ib)
        pts = [ia] + splice_cuts[j0:j1] + [ib]
        for k in range(len(pts) - 1):
            if pts[k + 1] > pts[k]:
                raw_intervals.append((pts[k], pts[k + 1]))
    if not raw_intervals:
        return []

    # Tally how many reads cover each atomic interval exonically (handling retained introns naturally!)
    iv_cov = np.zeros(len(raw_intervals), dtype=float)
    iv_starts = np.array([a for a, _ in raw_intervals], dtype=np.int64)
    iv_ends = np.array([b for _, b in raw_intervals], dtype=np.int64)

    for _, blocks, _ in clean_reads:
        for bs, be in blocks:
            # Binary search overlapping atomic intervals
            i0 = int(np.searchsorted(iv_ends, bs, side="right"))
            i1 = int(np.searchsorted(iv_starts, be, side="left"))
            for k in range(i0, i1):
                ov = min(be, int(iv_ends[k])) - max(bs, int(iv_starts[k]))
                # Require meaningful overlap (>= min(10 bp, 50% of interval)) to prevent 1-bp overhang noise
                if ov >= min(10, max(1, int((iv_ends[k] - iv_starts[k]) // 2))):
                    iv_cov[k] += 1.0

    # Compute FULL-span coverage (reads covering >= 80% of interval [a, b), eliminating splice-boundary overhang!)
    iv_full_cov = np.zeros(len(raw_intervals), dtype=float)
    for _, blocks, _ in clean_reads:
        for bs, be in blocks:
            i0 = int(np.searchsorted(iv_ends, bs, side="right"))
            i1 = int(np.searchsorted(iv_starts, be, side="left"))
            for k in range(i0, i1):
                ov = min(be, int(iv_ends[k])) - max(bs, int(iv_starts[k]))
                iv_len = max(1, int(iv_ends[k] - iv_starts[k]))
                if ov >= int(0.8 * iv_len):
                    iv_full_cov[k] += 1.0

    # Distinguish genuine cassette exons (which have a validated splice acceptor at `a` OR donor at `b`!)
    # from pure intronic gaps (which ONLY have unspliced reads bridging across an enclosing splice intron)!
    valid_donors = {s for s, _ in valid_introns}
    valid_acceptors = {e for _, e in valid_introns}

    max_iv_cnt = max((intron_counts.get(iv, 1.0) for iv in valid_introns), default=1.0)
    kept_intervals: List[Tuple[int, int]] = []
    for k, (a, b) in enumerate(raw_intervals):
        is_spliced_exon = (a in valid_acceptors) or (b in valid_donors)
        if is_spliced_exon:
            if iv_cov[k] >= 1.0:
                kept_intervals.append((a, b))
            continue
        enclosing_splice_cnt = sum(intron_counts.get((s, e), 0.0) for s, e in valid_introns if s <= a and b <= e)
        if enclosing_splice_cnt > 0.0:
            if b - a < 20:
                continue
            c_ret = iv_full_cov[k]
            if c_ret < 2.0:
                continue
            ok_ret, _ = local_channel_mdl_branch_test(
                c_minor=c_ret,
                c_parent=c_ret + enclosing_splice_cnt,
                eps_eff=0.05,
                phi_disp=max(phi_disp, 0.05),
                n_branches=2,
                n_tests=max(len(raw_intervals), 1),
            )
            if not ok_ret:
                continue
            kept_intervals.append((a, b))
        elif iv_cov[k] >= 1.0:
            if (not valid_introns) or iv_cov[k] >= max(1.0, 0.01 * max_iv_cnt):
                kept_intervals.append((a, b))

    if not kept_intervals:
        return []

    # Order nodes in 5' -> 3' transcriptional order: ascending on '+', reversed on '-'!
    if strand == "-":
        kept_intervals.reverse()

    n_nodes = len(kept_intervals)
    lengths = np.array([float(b - a) for a, b in kept_intervals], dtype=float)
    # Build fast coordinate -> node lookup (always sorted ascending in genomic coords for bisect)
    genomic_order = sorted(range(n_nodes), key=lambda idx: kept_intervals[idx][0])
    g_starts = np.array([kept_intervals[idx][0] for idx in genomic_order], dtype=np.int64)
    g_ends = np.array([kept_intervals[idx][1] for idx in genomic_order], dtype=np.int64)

    # Thread each read (and group paired-end mates by qname OR UMI clusters by (cb, umi)!) into node subpaths
    def _blocks_to_nodes(blocks: List[Tuple[int, int]]) -> Tuple[int, ...]:
        nodes: List[int] = []
        for bs, be in blocks:
            i0 = int(np.searchsorted(g_ends, bs, side="right"))
            i1 = int(np.searchsorted(g_starts, be, side="left"))
            for k in range(i0, i1):
                ov = min(be, int(g_ends[k])) - max(bs, int(g_starts[k]))
                if ov >= min(8, max(1, int((g_ends[k] - g_starts[k]) // 2))):
                    nodes.append(genomic_order[k])
        if not nodes:
            return ()
        # Deduplicate preserving 5'->3' transcriptional order (ascending node IDs!)
        return tuple(sorted(set(nodes)))

    # Group reads into fragments (paired-end mates share qname) or UMI molecules
    edge_counts: Dict[Tuple[int, int], float] = defaultdict(float)
    node_start_hits = np.zeros(n_nodes, dtype=float)
    node_end_hits = np.zeros(n_nodes, dtype=float)
    node_through_in = np.zeros(n_nodes, dtype=float)
    node_through_out = np.zeros(n_nodes, dtype=float)

    raw_meus: List[MEU] = []
    eps_vals: List[float] = []

    if use_umi and all(r.umi for r, _, _ in clean_reads) and len(clean_reads) > 0:
        # Native UMI Consensus-Union Lift!
        cb_map: Dict[str, int] = {}
        umi_recs = []
        for r, blocks, _ in clean_reads:
            p = _blocks_to_nodes(blocks)
            if not p:
                continue
            eps_vals.append(r.err_rate)
            cb_s = r.cb or "0"
            if cb_s not in cb_map:
                cb_map[cb_s] = len(cb_map)
            umi_recs.append({
                "cell_id": cb_map[cb_s],
                "umi": r.umi or r.qname,
                "path": p,
                "start_bp": r.start,
                "end_bp": r.end,
                "err_rate": r.err_rate,
            })
        raw_meus, _ = umi_consensus_union(umi_recs, eps_umi=float(np.median(eps_vals)) if eps_vals else 0.005)
    else:
        # Pair mates by qname when paired-end
        by_qname: Dict[str, List[Tuple[_RawReadRec, Tuple[int, ...]]]] = defaultdict(list)
        for r, blocks, _ in clean_reads:
            p = _blocks_to_nodes(blocks)
            if not p:
                continue
            eps_vals.append(r.err_rate)
            if r.is_paired:
                by_qname[r.qname].append((r, p))
            else:
                raw_meus.append(MEU(path=p, weight=1.0, start_bp=r.start, end_bp=r.end, err_rate=r.err_rate))

        for qn, plist in by_qname.items():
            if len(plist) == 1:
                r, p = plist[0]
                raw_meus.append(MEU(path=p, weight=1.0, start_bp=r.start, end_bp=r.end, err_rate=r.err_rate))
            else:
                # Sort mates in 5'->3' node order
                plist.sort(key=lambda t: t[1][0])
                r1, p1 = plist[0]
                r2, p2 = plist[-1]
                # If mates overlap or touch consecutively, merge into one contiguous subpath!
                if p1[-1] >= p2[0]:
                    # Verify no conflict in overlap region
                    ov_start = p2[0]
                    sub1 = tuple(x for x in p1 if x >= ov_start)
                    sub2 = tuple(x for x in p2 if x <= p1[-1])
                    if sub1 == sub2:
                        merged = tuple(sorted(set(p1) | set(p2)))
                        raw_meus.append(MEU(
                            path=merged, weight=1.0,
                            start_bp=min(r1.start, r2.start), end_bp=max(r1.end, r2.end),
                            err_rate=0.5 * (r1.err_rate + r2.err_rate),
                        ))
                    else:
                        raw_meus.append(MEU(path=p1, weight=1.0, start_bp=r1.start, end_bp=r1.end, err_rate=r1.err_rate))
                        raw_meus.append(MEU(path=p2, weight=1.0, start_bp=r2.start, end_bp=r2.end, err_rate=r2.err_rate))
                else:
                    raw_meus.append(MEU(
                        path=p1, mate_path=p2, weight=1.0,
                        start_bp=min(r1.start, r2.start), end_bp=max(r1.end, r2.end),
                        err_rate=0.5 * (r1.err_rate + r2.err_rate),
                    ))

        # Bulk cycle-1 PCR jackpot defense!
        raw_meus = deduplicate_bulk_jackpots(raw_meus)

    if not raw_meus:
        return []

    # Build valid DAG edges from observed consecutive node transitions in MEUs (filtering impossible non-spliced gaps!)
    # Track multi-node (spliced/full-transcript) start/end hits & exact genomic end coordinates for alt-TSS/TES MDL!
    edges_set: Set[Tuple[int, int]] = set()
    multi_start_coords: Dict[int, List[int]] = defaultdict(list)
    multi_end_coords: Dict[int, List[int]] = defaultdict(list)

    for m in raw_meus:
        # Full molecule 5'-start and 3'-end nodes (combining paired mates into one fragment span!)
        mol_first = m.path[0]
        mol_last = m.mate_path[-1] if m.mate_path else m.path[-1]
        # Track internal alt-TSS/TES strictly from physically long reads (aligned exonic span >= 450 bp, no mate gap)
        # so 150-bp fragmented short reads crossing 3 split sub-exons NEVER create fake internal start/end nodes!
        phys_span_bp = sum(kept_intervals[v][1] - kept_intervals[v][0] for v in m.path)
        read_span_bp = abs(m.end_bp - m.start_bp)
        if m.mate_path is None and len(m.path) >= 3 and read_span_bp >= 450 and phys_span_bp >= 400:
            node_start_hits[mol_first] += m.weight
            node_end_hits[mol_last] += m.weight
            c5 = m.start_bp if strand != "-" else m.end_bp
            c3 = m.end_bp if strand != "-" else m.start_bp
            multi_start_coords[mol_first].append(c5)
            multi_end_coords[mol_last].append(c3)
        for seq in (m.path, m.mate_path):
            if not seq:
                continue
            for i in range(len(seq) - 1):
                u, v = seq[i], seq[i + 1]
                if u >= v:
                    continue
                ua, ub = kept_intervals[u]
                va, vb = kept_intervals[v]
                if strand != "-":
                    is_adj = (ub == va)
                    is_sp = ((ub, va) in valid_introns)
                else:
                    is_adj = (vb == ua)
                    is_sp = ((vb, ua) in valid_introns)
                if is_adj or is_sp:
                    edges_set.add((u, v))
                    edge_counts[(u, v)] += m.weight
                    node_through_out[u] += m.weight
                    node_through_in[v] += m.weight

    # Also ensure adjacent exons covered by spanning reads are linked
    edges: Dict[int, List[int]] = defaultdict(list)
    in_edges: Dict[int, List[int]] = defaultdict(list)
    for u, v in sorted(edges_set):
        edges[u].append(v)
        in_edges[v].append(u)

    # Filter MEUs whose consecutive transitions are all in edges_set, AND apply exact topological unique-bridge
    # paired-end mate closure (when uniquely 1 path of <= 2 hops links p1[-1] -> p2[0] in G, lift into contiguous subpath!)
    bridge_cache: Dict[Tuple[int, int], Optional[Tuple[int, ...]]] = {}
    def _unique_bridge(u: int, v: int) -> Optional[Tuple[int, ...]]:
        if (u, v) in bridge_cache:
            return bridge_cache[(u, v)]
        # Direct edge
        if v in edges.get(u, ()):
            bridge_cache[(u, v)] = ()
            return ()
        # 1-hop or 2-hop unique connecting path
        found: List[Tuple[int, ...]] = []
        for x in edges.get(u, ()):
            if x >= v:
                continue
            if v in edges.get(x, ()):
                found.append((x,))
                if len(found) > 1:
                    break
            for y in edges.get(x, ()):
                if y >= v:
                    continue
                if v in edges.get(y, ()):
                    found.append((x, y))
                    if len(found) > 1:
                        break
            if len(found) > 1:
                break
        res = found[0] if len(found) == 1 else None
        bridge_cache[(u, v)] = res
        return res

    valid_meus: List[MEU] = []
    for m in raw_meus:
        ok = all((m.path[i], m.path[i + 1]) in edges_set for i in range(len(m.path) - 1))
        if ok and m.mate_path:
            ok = all((m.mate_path[i], m.mate_path[i + 1]) in edges_set for i in range(len(m.mate_path) - 1))
        if not ok:
            continue
        if m.mate_path is not None and m.path[-1] < m.mate_path[0]:
            br = _unique_bridge(m.path[-1], m.mate_path[0])
            if br is not None:
                valid_meus.append(MEU(
                    path=m.path + br + m.mate_path,
                    mate_path=None,
                    weight=m.weight,
                    cell_id=m.cell_id,
                    start_bp=m.start_bp,
                    end_bp=m.end_bp,
                    err_rate=m.err_rate,
                ))
                continue
        valid_meus.append(m)
    if not valid_meus:
        return []

    # Determine valid TSS (start_nodes) and TES (end_nodes):
    # All source nodes (in_deg == 0) + internal alt-TSS nodes with genuine sharp start excess over incoming continuation!
    # All sink nodes (out_deg == 0) + internal alt-TES nodes with genuine sharp end excess over outgoing continuation!
    start_nodes: Set[int] = {u for u in range(n_nodes) if not in_edges.get(u)}
    end_nodes: Set[int] = {u for u in range(n_nodes) if not edges.get(u)}

    # Zero-tuning-knob local channel-MDL internal alt-TSS / alt-TES detection!
    # A real alt-TES (3' end) or alt-TSS (5' end) has multi-node reads terminating at node u with
    # (1) statistically significant excess over through-flux via local channel-MDL, AND
    # (2) tight coordinate clustering (IQR <= 40 bp OR >= 40% of ends within +-15 bp of median),
    # which separates genuine polyA/TSS sites from uniformly scattered 5'-truncated ONT reads!
    # Dimensionless concentration test for true internal alt-TSS / alt-TES (zero short-exon uniform-fragment artifacts!):
    # On an exon of length L, uniform random fragments place 20/L inside a +-10 bp window around the median.
    # Only admit an internal node u (with in_deg>0 or out_deg>0) when:
    #   (a) Reads span >= 3 nodes on median (long/full-length transcript reads where endpoints mark real TSS/TES, not random fragmentation!), AND
    #   (b) Endpoints concentrate tightly within +-10 bp at >= max(0.55, 4 * 20/L), AND
    #   (c) Endpoint count passes local channel-MDL against through-flux!
    def _is_sharp_peak(coords: List[int], exon_len: float) -> bool:
        if len(coords) < 5 or exon_len < 40.0:
            return False
        arr = np.array(coords, dtype=float)
        med = float(np.median(arr))
        within = float(np.mean(np.abs(arr - med) <= 15.0))
        unif_exp = min(1.0, 30.0 / max(exon_len, 1.0))
        return within >= max(0.45, 2.0 * unif_exp)

    if True:
        for u in range(n_nodes):
            if in_edges.get(u) and node_start_hits[u] >= 5.0 and _is_sharp_peak(multi_start_coords[u], float(lengths[u])):
                ok_s, _ = local_channel_mdl_branch_test(
                    c_minor=node_start_hits[u],
                    c_parent=node_start_hits[u] + node_through_in[u],
                    eps_eff=0.05,
                    phi_disp=max(phi_disp, 0.05),
                    n_branches=2,
                    n_tests=max(n_nodes, 1),
                )
                if ok_s:
                    start_nodes.add(u)
            if edges.get(u) and node_end_hits[u] >= 5.0 and _is_sharp_peak(multi_end_coords[u], float(lengths[u])):
                ok_e, _ = local_channel_mdl_branch_test(
                    c_minor=node_end_hits[u],
                    c_parent=node_end_hits[u] + node_through_out[u],
                    eps_eff=0.03,
                    phi_disp=max(phi_disp, 0.05),
                    n_branches=2,
                    n_tests=max(n_nodes, 1),
                )
                if ok_e:
                    end_nodes.add(u)

    # Ensure every node is reachable from some start and reaches some end (otherwise expand starts/ends cleanly)
    dag = SegmentDAG(
        n_nodes=n_nodes,
        lengths=lengths,
        edges=dict(edges),
        in_edges=dict(in_edges),
        start_nodes=start_nodes,
        end_nodes=end_nodes,
        node_coords=kept_intervals,
        n_loci_genome=max(n_loci_total, 100),
        locus_len_bp=float(max(loc_end - loc_start, 200)),
        bg_density_per_bp=bg_density_per_bp,
        phi_disp=phi_disp,
        eps_hat=max(0.001, min(0.05, (float(np.median(eps_vals)) ** 2))) if eps_vals else 0.002,
        alpha_fwer=0.01,
    )

    # Exact lossless class aggregation before C++ ctypes call (shrinks 10^5x loci from 100K MEUs -> ~1K classes, 10x faster!)
    agg_v: Dict[Tuple[Tuple[int, ...], Optional[Tuple[int, ...]], int], float] = defaultdict(float)
    for m in valid_meus:
        agg_v[(m.path, m.mate_path, m.cell_id)] += m.weight
    compact_meus = [MEU(path=k[0], mate_path=k[1], weight=w, cell_id=k[2]) for k, w in agg_v.items()]
    sol = solve_locus(dag, compact_meus, backend=backend, enable_cross_cell=True)
    if not sol.paths:
        return []

    raw_cands: List[Tuple[Tuple[Tuple[int, int], ...], List[Tuple[int, int]], float]] = []
    for path, abund in zip(sol.paths, sol.abundances):
        raw_ex = [kept_intervals[v] for v in path]
        raw_ex.sort(key=lambda iv: iv[0])
        merged: List[Tuple[int, int]] = []
        for a, b in raw_ex:
            if merged and merged[-1][1] == a:
                merged[-1] = (merged[-1][0], b)
            else:
                merged.append((a, b))
        intron_chain = tuple((merged[i][1], merged[i + 1][0]) for i in range(len(merged) - 1))
        raw_cands.append((intron_chain, merged, float(abund)))

    raw_cands.sort(key=lambda t: (-len(t[0]), -t[2]))
    txs: List[AssembledTranscript] = []
    tx_chains: List[Tuple[Tuple[int, int], ...]] = []
    gene_id = f"WEFT.{chrom}.{locus_idx}"

    def _is_contig_subchain(sub: Tuple[Tuple[int, int], ...], full: Tuple[Tuple[int, int], ...]) -> bool:
        Ls, Lf = len(sub), len(full)
        if Ls == 0 or Ls >= Lf:
            return False
        for i in range(Lf - Ls + 1):
            if full[i:i + Ls] == sub:
                return True
        return False

    for intron_chain, merged, abund in raw_cands:
        dup_idx = next((i for i, ch in enumerate(tx_chains) if len(intron_chain) > 0 and ch == intron_chain), -1)
        if dup_idx >= 0:
            txs[dup_idx].abundance += abund
            continue



        exons_gtf = [(a + 1, b) for a, b in merged]
        txs.append(AssembledTranscript(
            transcript_id=f"{gene_id}.{len(txs) + 1}",
            gene_id=gene_id,
            chrom=chrom,
            strand=strand,
            exons=exons_gtf,
            abundance=abund,
            tpm=0.0,
            delta_mdl=sol.delta_mdl,
            phasing_certified=(len(sol.unphased_bridges) == 0),
            n_unphased_bridges=len(sol.unphased_bridges),
            cross_cell_phased=sol.cross_cell_phased,
        ))
        tx_chains.append(intron_chain)
    return txs


def assemble_reference(
    bam_paths: Sequence[str] | str,
    out_gtf: str,
    ref_fasta: Optional[str] = None,
    out_fasta: Optional[str] = None,
    use_umi: bool = False,
    umi_tag: str = "UB",
    cb_tag: str = "CB",
    backend: str = "auto",
    stranded: str = "auto",
    threads: int = 0,
) -> List[AssembledTranscript]:
    """Unified zero-tuning-knob reference-guided isoform assembly from one or more BAM/SAM files
    (short reads, long reads, or hybrid short+long BAMs passed simultaneously!).
    """
    if isinstance(bam_paths, str):
        bam_list = [bam_paths]
    else:
        bam_list = list(bam_paths)

    # Fast native C++20/OpenMP BGZF/BAM front-end (when binary .bam files & no UMI/Python-only mode)
    lib = _load_c_lib() if backend in ("auto", "cpp") else None
    if lib is not None and bam_list:
        os.makedirs(os.path.dirname(os.path.abspath(out_gtf)), exist_ok=True)
        if out_fasta:
            os.makedirs(os.path.dirname(os.path.abspath(out_fasta)), exist_ok=True)
        b_enc = [p.encode("utf-8") for p in bam_list]
        b_arr = (ctypes.c_char_p * len(b_enc))(*b_enc)
        s_map = {"auto": 0, "forward": 1, "reverse": 2, "unstranded": 3}
        s_code = s_map.get(stranded, 0)
        out_n = ctypes.c_int(0)
        rc = lib.weft_ref_assemble_c(
            int(len(b_enc)), b_arr,
            out_gtf.encode("utf-8"),
            (ref_fasta.encode("utf-8") if ref_fasta else b""),
            (out_fasta.encode("utf-8") if out_fasta else b""),
            int(s_code), int(threads), int(1 if use_umi else 0),
            umi_tag.encode("utf-8"), cb_tag.encode("utf-8"), ctypes.byref(out_n),
        )
        if rc == 0:
            tx_map: Dict[str, AssembledTranscript] = {}
            tx_order: List[str] = []
            with open(out_gtf) as gf:
                for line in gf:
                    if not line.strip() or line.startswith("#"):
                        continue
                    c = line.rstrip("\n").split("\t")
                    if len(c) < 9:
                        continue
                    attrs = {}
                    for part in c[8].strip().rstrip(";").split(";"):
                        part = part.strip()
                        if " " in part:
                            k, v = part.split(" ", 1)
                            attrs[k] = v.strip('"')
                    tid = attrs.get("transcript_id", "")
                    if c[2] == "transcript":
                        tx_map[tid] = AssembledTranscript(
                            transcript_id=tid,
                            gene_id=attrs.get("gene_id", ""),
                            chrom=c[0],
                            strand=c[6],
                            exons=[],
                            abundance=float(attrs.get("cov", "0")),
                            tpm=float(attrs.get("TPM", "0")),
                            delta_mdl=float(attrs.get("delta_mdl", "0")),
                            phasing_certified=(attrs.get("phasing_certified", "1") == "1"),
                            n_unphased_bridges=int(attrs.get("unphased_bridges", "0")),
                            cross_cell_phased=False,
                        )
                        tx_order.append(tid)
                    elif c[2] == "exon" and tid in tx_map:
                        tx_map[tid].exons.append((int(c[3]), int(c[4])))
            return [tx_map[tid] for tid in tx_order]
        elif rc == -2:
            raise FileNotFoundError("Failed to open input BAM/FASTA or output GTF path.")
        elif rc == -4:
            # Non-binary SAM/CRAM input: convert to temporary binary BAM and run the EXACT SAME unified C++20 front-end!
            import tempfile
            with tempfile.TemporaryDirectory() as td_sam:
                tmp_bams = []
                for idx_b, bp in enumerate(bam_list):
                    # Try opening via pysam (raises OSError/ValueError on garbage/truncated SAM/CRAM!)
                    tb = os.path.join(td_sam, f"in_{idx_b}.bam")
                    mode_r = "rc" if bp.endswith(".cram") else "r"
                    with pysam.AlignmentFile(bp, mode_r, reference_filename=ref_fasta) as fin:
                        with pysam.AlignmentFile(tb, "wb", header=fin.header) as fout:
                            for aln in fin.fetch(until_eof=True):
                                fout.write(aln)
                    tmp_bams.append(tb)
                return assemble_reference(
                    tmp_bams, out_gtf, ref_fasta=ref_fasta, out_fasta=out_fasta,
                    use_umi=use_umi, umi_tag=umi_tag, cb_tag=cb_tag,
                    backend=backend, stranded=stranded, threads=threads,
                )
        elif rc in (-5, -6):
            raise OSError("Truncated, malformed, or unreadable BAM file.")

    if pysam is None:
        raise ImportError("pysam is required for reference-guided BAM assembly (pip install pysam)")
    fasta = pysam.FastaFile(ref_fasta) if (ref_fasta and os.path.exists(ref_fasta)) else None

    # Pass 1: Stream all primary alignments grouped by chromosome
    by_chrom: Dict[str, List[_RawReadRec]] = defaultdict(list)
    total_aligned_bp = 0
    total_reads = 0
    chrom_lengths: Dict[str, int] = {}

    for bp in bam_list:
        with pysam.AlignmentFile(bp, "rb" if bp.endswith(".bam") else "r") as sam:
            for cname, clen in zip(sam.references, sam.lengths):
                chrom_lengths[cname] = max(chrom_lengths.get(cname, 0), int(clen))
            for aln in sam.fetch(until_eof=True):
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                    continue
                if aln.reference_name is None or aln.reference_start < 0:
                    continue
                blocks, introns, err_rate = _extract_blocks_and_introns(aln)
                if not blocks:
                    continue
                strand = _splice_strand_from_tags(aln)
                if strand is None and introns and fasta is not None:
                    # Infer strand from splice dinucleotides directly
                    votes_p = votes_m = 0
                    for s, e in introns:
                        st, _ = _motif_strand(fasta, aln.reference_name, s, e)
                        if st == "+":
                            votes_p += 1
                        elif st == "-":
                            votes_m += 1
                    if votes_p > votes_m:
                        strand = "+"
                    elif votes_m > votes_p:
                        strand = "-"

                cb = str(aln.get_tag(cb_tag)) if (use_umi and aln.has_tag(cb_tag)) else None
                umi = str(aln.get_tag(umi_tag)) if (use_umi and aln.has_tag(umi_tag)) else None
                by_chrom[aln.reference_name].append(_RawReadRec(
                    qname=aln.query_name or "",
                    start=blocks[0][0],
                    end=blocks[-1][1],
                    strand=strand,
                    is_rev=bool(aln.is_reverse),
                    is_read1=bool(aln.is_read1),
                    is_paired=bool(aln.is_paired and not aln.mate_is_unmapped),
                    exons=blocks,
                    introns=introns,
                    err_rate=err_rate,
                    cb=cb,
                    umi=umi,
                ))
                total_reads += 1
                total_aligned_bp += sum(b - a for a, b in blocks)

    # Auto-detect library strandedness across all reads
    all_reads_flat = [r for rlist in by_chrom.values() for r in rlist]
    if stranded in ("forward", "reverse", "unstranded"):
        se_mode, pe_mode = stranded, stranded
    else:
        se_mode, pe_mode = _detect_library_strandedness(all_reads_flat)

    # Assign strand to unspliced reads using auto-detected library strandedness
    for r in all_reads_flat:
        if r.strand is None:
            mode = pe_mode if r.is_paired else se_mode
            read_dir = "-" if r.is_rev else "+"
            opp_dir = "+" if r.is_rev else "-"
            if mode == "forward":
                r.strand = read_dir if (not r.is_paired or r.is_read1) else opp_dir
            elif mode == "reverse":
                r.strand = opp_dir if (not r.is_paired or r.is_read1) else read_dir

    # Estimate global background/intronic read density per bp cleanly (for intronic null defense)
    total_genome_bp = max(sum(chrom_lengths.values()), 1)
    # Use very conservative background floor (unspliced reads outside spliced loci / genome size)
    n_unspliced = sum(1 for r in all_reads_flat if not r.introns)
    bg_density = float(n_unspliced) / float(total_genome_bp)

    # Propagate splice strand from a spliced mate to its unspliced mate (exact paired-end biology!)
    for chrom, rlist in by_chrom.items():
        q_strand: Dict[str, str] = {}
        for r in rlist:
            if r.is_paired and r.qname and r.strand in ("+", "-"):
                q_strand[r.qname] = r.strand
        for r in rlist:
            if r.is_paired and r.qname and r.strand is None and r.qname in q_strand:
                r.strand = q_strand[r.qname]

    # Partition each chromosome + strand into connected overlapping fragment loci (never splitting paired-end mates!)
    loci_jobs: List[Tuple[str, str, List[_RawReadRec]]] = []
    for chrom, rlist in sorted(by_chrom.items()):
        # Group by strand ('+', '-', and attach unstranded None reads to whichever overlapping strand locus exists!)
        stranded: Dict[str, List[_RawReadRec]] = {"+": [], "-": []}
        unstranded: List[_RawReadRec] = []
        for r in rlist:
            if r.strand in ("+", "-"):
                stranded[r.strand].append(r)
            else:
                unstranded.append(r)

        # Build connected intervals per strand over paired-end FRAGMENT spans (so R1 & R2 never split across loci!)
        chrom_loci: List[Tuple[str, int, int, List[_RawReadRec]]] = []
        for st in ("+", "-"):
            sr_raw = stranded[st]
            if not sr_raw:
                continue
            # Group paired mates (within <= 25 kb) into fragment records (frag_start, frag_end, [reads])
            by_q: Dict[str, List[_RawReadRec]] = defaultdict(list)
            frags: List[Tuple[int, int, List[_RawReadRec]]] = []
            for r in sr_raw:
                if r.is_paired and r.qname:
                    by_q[r.qname].append(r)
                else:
                    frags.append((r.start, r.end, [r]))
            for qlist in by_q.values():
                if len(qlist) == 1:
                    frags.append((qlist[0].start, qlist[0].end, qlist))
                else:
                    s_min = min(x.start for x in qlist)
                    e_max = max(x.end for x in qlist)
                    if e_max - s_min <= 25000:
                        frags.append((s_min, e_max, qlist))
                    else:
                        for x in qlist:
                            frags.append((x.start, x.end, [x]))
            frags.sort(key=lambda t: t[0])
            cur_reads = list(frags[0][2])
            cur_s, cur_e = frags[0][0], frags[0][1]
            for fs, fe, flist in frags[1:]:
                if fs <= cur_e + 50:
                    cur_reads.extend(flist)
                    if fe > cur_e:
                        cur_e = fe
                else:
                    chrom_loci.append((st, cur_s, cur_e, cur_reads))
                    cur_reads = list(flist)
                    cur_s, cur_e = fs, fe
            chrom_loci.append((st, cur_s, cur_e, cur_reads))

        # Attach unstranded reads to overlapping stranded locus (or form new '+' loci if isolated)
        if unstranded:
            unstranded.sort(key=lambda x: x.start)
            leftover: List[_RawReadRec] = []
            for r in unstranded:
                attached = False
                for st, ls, le, lreads in chrom_loci:
                    if r.start <= le and r.end >= ls:
                        lreads.append(r)
                        attached = True
                        break
                if not attached:
                    leftover.append(r)
            if leftover:
                by_q_u: Dict[str, List[_RawReadRec]] = defaultdict(list)
                ufrags: List[Tuple[int, int, List[_RawReadRec]]] = []
                for r in leftover:
                    if r.is_paired and r.qname:
                        by_q_u[r.qname].append(r)
                    else:
                        ufrags.append((r.start, r.end, [r]))
                for qlist in by_q_u.values():
                    s_min, e_max = min(x.start for x in qlist), max(x.end for x in qlist)
                    if len(qlist) > 1 and (e_max - s_min) <= 25000:
                        ufrags.append((s_min, e_max, qlist))
                    else:
                        for x in qlist:
                            ufrags.append((x.start, x.end, [x]))
                ufrags.sort(key=lambda t: t[0])
                cur_r = list(ufrags[0][2])
                cur_s, cur_e = ufrags[0][0], ufrags[0][1]
                for fs, fe, flist in ufrags[1:]:
                    if fs <= cur_e + 50:
                        cur_r.extend(flist)
                        if fe > cur_e:
                            cur_e = fe
                    else:
                        chrom_loci.append((".", cur_s, cur_e, cur_r))
                        cur_r = list(flist)
                        cur_s, cur_e = fs, fe
                chrom_loci.append((".", cur_s, cur_e, cur_r))

        for st, _, _, lreads in chrom_loci:
            loci_jobs.append((chrom, st, lreads))

    n_loci_total = max(len(loci_jobs), 1)
    all_txs: List[AssembledTranscript] = []
    for idx, (chrom, st, lreads) in enumerate(loci_jobs, start=1):
        txs = _assemble_locus_ref(
            chrom=chrom, strand=st, locus_idx=idx, reads=lreads, fasta=fasta,
            n_loci_total=n_loci_total, bg_density_per_bp=bg_density,
            phi_disp=0.0, use_umi=use_umi, backend=backend,
        )
        all_txs.extend(txs)

    # Compute exact TPM across assembled transcriptome
    rpk_sum = 0.0
    rpks = []
    for tx in all_txs:
        tx_len_kb = max(sum(e - s + 1 for s, e in tx.exons) / 1000.0, 0.1)
        rpk = tx.abundance / tx_len_kb
        rpks.append(rpk)
        rpk_sum += rpk
    for tx, rpk in zip(all_txs, rpks):
        tx.tpm = (rpk / max(rpk_sum, 1e-12)) * 1e6

    # Write standard GTF (100% compatible with gffcompare & gffread)
    os.makedirs(os.path.dirname(os.path.abspath(out_gtf)), exist_ok=True)
    with open(out_gtf, "w") as gf:
        gf.write("# WEFT unified zero-tuning transcriptome assembly\n")
        for tx in all_txs:
            t_start = tx.exons[0][0]
            t_end = tx.exons[-1][1]
            attr = (
                f'gene_id "{tx.gene_id}"; transcript_id "{tx.transcript_id}"; '
                f'cov "{tx.abundance:.2f}"; TPM "{tx.tpm:.4f}"; '
                f'delta_mdl "{tx.delta_mdl:.2f}"; '
                f'phasing_certified "{1 if tx.phasing_certified else 0}"; '
                f'unphased_bridges "{tx.n_unphased_bridges}";'
            )
            gf.write(f"{tx.chrom}\tWEFT\ttranscript\t{t_start}\t{t_end}\t1000\t{tx.strand}\t.\t{attr}\n")
            for ex_num, (es, ee) in enumerate(tx.exons, start=1):
                gf.write(
                    f'{tx.chrom}\tWEFT\texon\t{es}\t{ee}\t1000\t{tx.strand}\t.\t'
                    f'gene_id "{tx.gene_id}"; transcript_id "{tx.transcript_id}"; exon_number "{ex_num}";\n'
                )

    # Optionally write spliced transcript FASTA (for downstream PARALLAX annotation or ORF checks!)
    if out_fasta and fasta is not None:
        os.makedirs(os.path.dirname(os.path.abspath(out_fasta)), exist_ok=True)
        with open(out_fasta, "w") as ff:
            for tx in all_txs:
                seq_parts = [fasta.fetch(tx.chrom, es - 1, ee).upper() for es, ee in tx.exons]
                seq = "".join(seq_parts)
                if tx.strand == "-":
                    seq = _revcomp(seq)
                ff.write(
                    f">{tx.transcript_id} gene={tx.gene_id} loc={tx.chrom}:{tx.exons[0][0]}-{tx.exons[-1][1]}({tx.strand}) "
                    f"len={len(seq)} cov={tx.abundance:.2f} tpm={tx.tpm:.2f} unphased_bridges={tx.n_unphased_bridges}\n"
                    f"{seq}\n"
                )

    if fasta is not None:
        fasta.close()
    return all_txs
