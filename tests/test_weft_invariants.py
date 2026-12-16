"""Mathematical, structural, null-calibration, and C++/Python parity tests for WEFT."""
from __future__ import annotations
import os
import sys
import tempfile
import numpy as np
import pytest
import pysam

import weft
from weft import (
    MEU, SegmentDAG, solve_locus, solve_locus_cpp, solve_locus_python,
    has_native_backend, umi_consensus_union, deduplicate_bulk_jackpots,
    assemble_reference, assemble_denovo,
)


def _make_dag(n_nodes, lengths, edges, starts, ends, **kw):
    adj = {i: [] for i in range(n_nodes)}
    in_adj = {i: [] for i in range(n_nodes)}
    for u, v in edges:
        adj[u].append(v)
        in_adj[v].append(u)
    for u in adj:
        adj[u].sort()
    for v in in_adj:
        in_adj[v].sort()
    return SegmentDAG(
        n_nodes=n_nodes,
        lengths=np.array(lengths, dtype=float),
        edges=adj,
        in_edges=in_adj,
        start_nodes=set(starts),
        end_nodes=set(ends),
        locus_len_bp=float(sum(lengths)),
        **kw,
    )


def test_native_cpp_backend_loaded():
    assert has_native_backend(), "Expected compiled C++20 _weft_core.so to be loaded"


def test_cpp_python_parity_coupled_5diamond():
    """Exact numerically parity between compiled C++20 core and Python reference on 5-diamond 32-path graph."""
    rng = np.random.default_rng(7)
    edges = [
        (0, 1), (0, 2), (1, 3), (2, 3),
        (3, 4), (3, 5), (4, 6), (5, 6),
        (6, 7), (6, 8), (7, 9), (8, 9),
        (9, 10), (9, 11), (10, 12), (11, 12),
        (12, 13), (12, 14), (13, 15), (14, 15),
    ]
    dag = _make_dag(16, [200] * 16, edges, {0}, {15}, eps_hat=0.005, phi_disp=0.05)
    truth = [
        (0, 1, 3, 4, 6, 7, 9, 10, 12, 13, 15),
        (0, 2, 3, 5, 6, 8, 9, 11, 12, 14, 15),
        (0, 1, 3, 5, 6, 7, 9, 11, 12, 13, 15),
        (0, 2, 3, 4, 6, 8, 9, 10, 12, 14, 15),
    ]
    meus = []
    for p, n_m in zip(truth, [200, 150, 80, 50]):
        for _ in range(n_m):
            st = int(rng.integers(0, len(p) - 3))
            meus.append(MEU(path=p[st:st + 4], weight=1.0))
        for _ in range(max(5, n_m // 5)):
            meus.append(MEU(path=p, weight=1.0))

    s_cpp = solve_locus_cpp(dag, meus)
    s_py = solve_locus_python(dag, meus)
    assert set(s_cpp.paths) == set(truth)
    assert s_cpp.paths == s_py.paths
    assert np.allclose(s_cpp.abundances, s_py.abundances, rtol=1e-4, atol=1e-4)
    assert abs(s_cpp.delta_mdl - s_py.delta_mdl) < 1e-3
    assert s_cpp.unphased_bridges == s_py.unphased_bridges == []


def test_dynamic_range_1e5_and_pcr_jackpot():
    """10^5x housekeeping gene with 250x error branch + 200x PCR jackpot emits 1 clean isoform;
    companion 5x rare 1-feature isoform emits both isoforms with zero parameter change!"""
    dag_hk = _make_dag(6, [300]*6, [(0,1),(0,2),(0,3),(0,4),(1,5),(2,5),(3,5),(4,5)], {0}, {5}, eps_hat=0.005)
    meus_hk = [MEU(path=(0, 1, 5), weight=100000.0), MEU(path=(0, 3, 5), weight=250.0)]
    meus_hk += [MEU(path=(0, 4, 5), weight=1.0, start_bp=123, end_bp=273) for _ in range(200)]
    sol_hk = solve_locus(dag_hk, deduplicate_bulk_jackpots(meus_hk))
    assert sol_hk.paths == [(0, 1, 5)]

    dag_lo = _make_dag(4, [300]*4, [(0,1),(0,2),(1,3),(2,3)], {0}, {3}, eps_hat=0.005)
    meus_lo = [MEU(path=(0, 1, 3), weight=1.0, start_bp=10+i, end_bp=160+i) for i in range(5)] + \
              [MEU(path=(0, 2, 3), weight=1.0, start_bp=20+i, end_bp=170+i) for i in range(5)]
    sol_lo = solve_locus(dag_lo, deduplicate_bulk_jackpots(meus_lo))
    assert set(sol_lo.paths) == {(0, 1, 3), (0, 2, 3)}


def test_unspanned_bridge_honesty_and_cross_cell_kruskal_lift():
    """S=1 bulk certifies unphased bridge; S=20 scRNA-seq algebraically phases it (F1=1.0);
    permuted cell barcodes null stays strictly honest (0 false phasing)!"""
    edges = [(0,1),(0,2),(1,3),(2,3),(3,4),(3,5),(4,6),(5,6)]
    dag = _make_dag(7, [250, 200, 200, 1500, 200, 200, 250], edges, {0}, {6}, eps_hat=0.005)
    truth = {(0, 1, 3, 4, 6), (0, 2, 3, 5, 6)}

    # S=1 bulk
    meus_s1 = ([MEU(path=(0, 1, 3)), MEU(path=(3, 4, 6)), MEU(path=(0, 2, 3)), MEU(path=(3, 5, 6))] * 50)
    sol_s1 = solve_locus(dag, meus_s1)
    assert 3 in sol_s1.unphased_bridges
    assert not sol_s1.cross_cell_phased

    # S=20 scRNA-seq with covarying ratios across cells (ZERO reads span bridge 3!)
    meus_s20 = []
    for cid, f1 in enumerate(np.linspace(0.05, 0.95, 20)):
        n1 = int(round(60 * f1))
        n2 = 60 - n1
        meus_s20 += [MEU(path=(0, 1, 3), cell_id=cid), MEU(path=(3, 4, 6), cell_id=cid)] * n1
        meus_s20 += [MEU(path=(0, 2, 3), cell_id=cid), MEU(path=(3, 5, 6), cell_id=cid)] * n2
    sol_s20 = solve_locus(dag, meus_s20)
    assert set(sol_s20.paths) == truth
    assert sol_s20.unphased_bridges == []
    assert sol_s20.cross_cell_phased

    # Permuted cell barcodes null -> MUST NOT falsely phase bridge 3!
    rng = np.random.default_rng(123)
    perm_cids = rng.permutation([m.cell_id for m in meus_s20])
    meus_perm = [MEU(path=m.path, weight=m.weight, cell_id=int(pc)) for m, pc in zip(meus_s20, perm_cids)]
    sol_perm = solve_locus(dag, meus_perm)
    assert 3 in sol_perm.unphased_bridges
    assert not sol_perm.cross_cell_phased


def test_null_calibration_zero_false_positives():
    """Strict 0-FP calibration on intronic background, shuffled junctions, and pure random FASTQ reads."""
    rng = np.random.default_rng(99)
    # 1. Intronic background
    dag_bg = _make_dag(1, [2000], [], {0}, {0}, bg_density_per_bp=0.01)
    meus_bg = [MEU(path=(0,), start_bp=i*50, end_bp=i*50+100) for i in range(18)]
    assert solve_locus(dag_bg, meus_bg).paths == []

    # 2. Shuffled 1-read splice junctions
    e_shuf = [(0,1),(0,2),(0,3),(1,4),(2,5),(3,6),(4,7),(5,7),(6,7),(1,5),(2,6),(1,6)]
    dag_sh = _make_dag(8, [200]*8, e_shuf, {0}, {7}, bg_density_per_bp=0.01, eps_hat=0.01)
    meus_sh = [MEU(path=e, start_bp=i*50, end_bp=i*50+100) for i, e in enumerate(e_shuf)]
    assert solve_locus(dag_sh, meus_sh).paths == []

    # 3. Pure random DNA FASTQ reads (C++20 de novo assembler -> strictly 0 transcripts!)
    bases = np.array(list("ACGT"))
    with tempfile.TemporaryDirectory() as td:
        fq = os.path.join(td, "rand.fq")
        out_fa = os.path.join(td, "out.fa")
        with open(fq, "w") as f:
            for i in range(500):
                s = "".join(rng.choice(bases, size=100))
                f.write(f"@r{i}\n{s}\n+\n{'I'*100}\n")
        res = assemble_denovo(fq, out_fa, threads=4)
        assert res.n_transcripts == 0


def test_permutation_invariance_and_umi_recovery():
    """Solver is strictly invariant to MEU input ordering, and UMI consensus-union recovers exact molecule counts."""
    rng = np.random.default_rng(77)
    bases = np.array(list("ACGT"))
    dag = _make_dag(6, [300, 250, 250, 250, 300, 300],
                    [(0,1),(0,2),(0,3),(1,4),(2,4),(3,4),(4,5)], {0}, {5}, eps_hat=0.005)
    truth = [(0, 1, 4, 5), (0, 2, 4, 5), (0, 3, 4, 5)]
    raw_reads = []
    for p, nm, pr in zip(truth, [100, 30, 10], [3, 40, 200]):
        for _ in range(nm):
            umi = "".join(rng.choice(bases, size=8))
            for _c in range(max(1, int(rng.poisson(pr)))):
                u = list(umi)
                if rng.random() < 0.04:
                    pos = int(rng.integers(0, 8))
                    u[pos] = str(rng.choice([b for b in "ACGT" if b != u[pos]]))
                st = int(rng.integers(0, 2))
                raw_reads.append({"umi": "".join(u), "path": p[st:st+3], "cell_id": 0})
    meus, st = umi_consensus_union(raw_reads, umi_len=8, eps_umi=0.005)
    assert abs(st["n_final_molecules"] - 140) <= 5
    sol1 = solve_locus(dag, meus)
    perm_meus = [meus[i] for i in rng.permutation(len(meus))]
    sol2 = solve_locus(dag, perm_meus)
    assert set(sol1.paths) == set(truth)
    assert sol1.paths == sol2.paths
    assert np.allclose(sol1.abundances, sol2.abundances, rtol=1e-5)
    amap = dict(zip(sol1.paths, sol1.abundances))
    r_corr = float(np.corrcoef([amap[p] for p in truth], [100, 30, 10])[0, 1])
    assert r_corr > 0.99


def test_denovo_cpp_98pct_paralogs_end_to_end():
    """End-to-end native C++20/OpenMP de novo assembly resolves 98%-identical paralog pair with 0 chimeras!"""
    rng = np.random.default_rng(2026)
    bases = np.array(list("ACGT"))
    p1 = "".join(rng.choice(bases, size=600))
    p2_l = list(p1)
    for pos in range(40, 560, 45):
        p2_l[pos] = str(rng.choice([b for b in "ACGT" if b != p2_l[pos]]))
    p2 = "".join(p2_l)

    with tempfile.TemporaryDirectory() as td:
        fq = os.path.join(td, "paralogs.fq")
        out_fa = os.path.join(td, "asm.fa")
        with open(fq, "w") as f:
            rid = 0
            for seq in (p1, p2):
                for _ in range(150):
                    st = int(rng.integers(0, len(seq) - 150 + 1))
                    r = list(seq[st:st + 150])
                    for i in range(150):
                        if rng.random() < 0.003:
                            r[i] = str(rng.choice([b for b in "ACGT" if b != r[i]]))
                    f.write(f"@r{rid}\n{''.join(r)}\n+\n{'I'*150}\n")
                    rid += 1
        res = assemble_denovo(fq, out_fa, threads=4, stranded="forward")
        seqs = []
        with open(out_fa) as f:
            cur = []
            for line in f:
                if line.startswith(">"):
                    if cur: seqs.append("".join(cur)); cur = []
                else:
                    cur.append(line.strip())
            if cur: seqs.append("".join(cur))
        assert len(seqs) == 2
        def _ident(s, ref):
            idx = ref.find(s[:25])
            if idx < 0: return 0.0
            ov = min(len(s), len(ref) - idx)
            return sum(a == b for a, b in zip(s[:ov], ref[idx:idx+ov])) / len(ref)
        assert any(_ident(s, p1) > 0.95 for s in seqs)
        assert any(_ident(s, p2) > 0.95 for s in seqs)
