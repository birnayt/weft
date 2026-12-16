import os

"""Regenerate the three WEFT figures. Every number is read from benchmarks/all_benchmarks.json
and the PARALLAX annotation table; nothing is typed by hand."""
import json, re, csv, os, sys
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "..", "benchmarks", "all_benchmarks.json")))
TSV = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "benchmarks", "weft_parallax_annotations.tsv")

MM = 1 / 25.4
INK, MUTED, RULE = "#1a1a1a", "#666666", "#d0d0d0"
C = {"WEFT": "#0072B2", "StringTie": "#E69F00", "IsoQuant": "#009E73", "RNA-Bloom": "#CC79A7", "Trinity": "#D55E00"}
V = J["incumbent_versions"]
NAME = {"WEFT": "WEFT " + J["version"], **{t: t + " " + V[t] for t in ("StringTie", "IsoQuant", "RNA-Bloom", "Trinity")}}

def find(d, key):
    if isinstance(d, dict):
        if key in d: return d[key]
        for v in d.values():
            r = find(v, key)
            if r is not None: return r
    return None
mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.edgecolor": INK, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False,
    "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "svg.fonttype": "none", "savefig.dpi": 300, "figure.dpi": 150, "axes.titlelocation": "left",
})

def tool_of(key):
    k = key.lower()
    for t, pat in [("WEFT", "weft"), ("StringTie", "stringtie"), ("IsoQuant", "isoquant"), ("RNA-Bloom", "rna_bloom"), ("Trinity", "trinity")]:
        if pat in k: return t
    raise KeyError(key)

def tools_in(d):
    out = {}
    for k, v in d.items():
        if isinstance(v, dict):
            try: out[tool_of(k)] = v
            except KeyError: pass
    order = ["WEFT", "StringTie", "IsoQuant", "RNA-Bloom", "Trinity"]
    return {t: out[t] for t in order if t in out}

def letter(ax, s, dx=-0.02, dy=1.06):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")

def save(fig, stem):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(HERE, stem + "." + ext), dpi=300, facecolor="white")
    plt.close(fig)

def header(fig, ax, let, text=None, dx=0.1, dy=0.03, sub=None, tdx=0.022):
    b = ax.get_position()
    fig.text(b.x0 - dx, b.y1 + dy, let, fontsize=10, fontweight="bold", va="baseline", ha="left")
    if text: fig.text(b.x0 - dx + tdx, b.y1 + dy, text, fontsize=8, fontweight="bold", va="baseline", ha="left")
    if sub: fig.text(b.x0 - dx + tdx, b.y1 + dy - 0.017, sub, fontsize=6.3, color=MUTED, va="baseline", ha="left")

def hbars(ax, groups, series, xmax=100, fmt="{:.1f}", unit="", show_groups=True, bh=0.8):
    """groups: [(label, getter)], series: {tool: record}. Horizontal grouped bars, value at each bar end."""
    tools = list(series)
    n = len(tools); y = 0; yt = []; 
    for gl, get in groups:
        ys = []
        for t in tools:
            v = get(series[t])
            if v is None:
                ax.text(xmax * 0.012, y, "not reported", va="center", ha="left", fontsize=5.5, color=MUTED, style="italic")
            else:
                ax.barh(y, v, height=bh, color=C[t], lw=0)
                ax.text(v + xmax * 0.015, y, fmt.format(v) + unit, va="center", ha="left", fontsize=5.8,
                        fontweight="bold" if t == "WEFT" else "normal", color=INK)
            ys.append(y); y += 1
        yt.append((np.mean(ys), gl)); y += 0.9
    ax.set_ylim(y - 0.9 - 0.4, -0.6)
    ax.set_yticks([a for a, _ in yt]); ax.set_yticklabels([b for _, b in yt] if show_groups else [])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, xmax * 1.17)
    ax.spines["left"].set_visible(True)

def tool_legend(fig, tools, y=0.985, note=None):
    hs = [Patch(color=C[t], label=NAME[t]) for t in tools]
    fig.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, y), ncol=len(tools), frameon=False,
               handlelength=1.0, handleheight=0.9, columnspacing=1.6, fontsize=7)
    if note: fig.text(0.5, y - 0.024, note, ha="center", va="top", fontsize=6, color=MUTED)

# ───────────────────────────── Figure 1 ─────────────────────────────
def fig1():
    S = J["paradigm_comparison"]
    P = list(S["T1_dynrange_jackpot"].keys())
    PN = {"P1_MDL_CG": "P1  Minimum description length\n      + column generation",
          "P2_RMT_Tensor": "P2  Random-matrix tensor\n      factorisation",
          "P3_Compat_BNP": "P3  Compatibility-graph\n      Bayesian nonparametric",
          "P4_Gauge_Safe": "P4  Gauge-fixed safe flow",
          "P5_Schrod_CCCP": "P5  Schrödinger bridge\n      (convex–concave)"}
    PS = {p: p.split("_")[0] for p in P}
    T4, T6 = S["T4_unspanned_bridge"], S["T6_null_calibration"]
    cols = [
        ("Dynamic\nrange +\nPCR jackpot", lambda p: (S["T1_dynrange_jackpot"][p]["f1_mean"],) * 2, "{:.2f}"),
        ("3′ bias +\nalternative\npoly(A)", lambda p: (S["T2_bias3p_apa_ont"][p]["f1"],) * 2, "{:.2f}"),
        ("Five\ncoupled\nbubbles", lambda p: (S["T3_coupled_5diamond"][p]["f1"],) * 2, "{:.2f}"),
        ("Unspanned,\n1 cell: left\nunphased?", lambda p: (float(T4[p]["S1_honest_unphased"]), "yes" if T4[p]["S1_honest_unphased"] else "no"), None),
        ("Unspanned,\n20 cells:\nphased", lambda p: (T4[p]["S20_kruskal_phased_f1"],) * 2, "{:.2f}"),
        ("Paralogs,\nde novo", lambda p: (S["T5_paralogs_denovo"][p]["f1"],) * 2, "{:.2f}"),
        ("Null inputs\n(false\npositives)", lambda p: (1 - T6[p]["total_null_fps"] / 4.0, str(T6[p]["total_null_fps"])), None),
        ("UMI + PCR\n(abundance\nr)", lambda p: (max(S["T7_umi_pcr_distortion"][p]["abund_r"], 0), S["T7_umi_pcr_distortion"][p]["abund_r"]), "{:.2f}"),
        ("GC bias +\nalternative\nstarts", lambda p: (S["T8_gc_alttss"][p]["f1"],) * 2, "{:.2f}"),
    ]
    M = np.array([[c[1](p)[0] for c in cols] for p in P])
    fig = plt.figure(figsize=(183 * MM, 150 * MM))
    gtop = fig.add_gridspec(1, 1, left=0.275, right=0.985, top=0.835, bottom=0.50)
    gs = fig.add_gridspec(1, 3, left=0.15, right=0.985, top=0.35, bottom=0.115, wspace=0.75, width_ratios=[1, 1.15, 1])
    ax = fig.add_subplot(gtop[0, 0])
    cmap = mpl.colors.LinearSegmentedColormap.from_list("s", ["#FBE3D6", "#F4F6F8", "#BBD7EA", "#0072B2"])
    ax.imshow(M, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    for i, p in enumerate(P):
        for j, c in enumerate(cols):
            s, raw = c[1](p)
            txt = c[2].format(raw) if c[2] else raw
            if c[2] and raw < 0: txt = txt.replace("-", "−")
            ax.text(j, i, txt, ha="center", va="center", fontsize=7, color="white" if s > 0.8 else INK,
                    fontweight="normal" if s >= 1 else "bold")
    ax.set_xticks(range(len(cols))); ax.set_xticklabels([c[0] for c in cols], fontsize=5.8, linespacing=1.15)
    ax.xaxis.tick_top(); ax.tick_params(length=0, pad=3)
    ax.set_yticks(range(len(P))); ax.set_yticklabels([PN[p].replace("\n      ", "\n") for p in P], fontsize=6.5, linespacing=1.15)
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_xticks(np.arange(-.5, len(cols)), minor=True); ax.set_yticks(np.arange(-.5, len(P)), minor=True)
    ax.grid(which="minor", color="white", lw=1.5); ax.tick_params(which="minor", length=0)
    # median runtime column
    med = {p: float(np.median([S[t][p]["ms"] for t in S if isinstance(S[t].get(p), dict) and "ms" in S[t][p]])) for p in P}
    xr = len(cols) - 0.5 + 0.12
    ax.text(xr + 0.42, -0.5 - 0.12, "Median\nruntime", ha="center", va="bottom", fontsize=6, linespacing=1.15, transform=ax.transData, clip_on=False)
    for i, p in enumerate(P):
        ax.text(xr + 0.42, i, "{:.1f} ms".format(med[p]), ha="center", va="center", fontsize=6.8, color=MUTED, clip_on=False)
    ax.set_xlim(-0.5, len(cols) + 0.5)
    npass = {p: int(sum(M[i] >= 1)) for i, p in enumerate(P)}
    full = [PS[p] for p in P if npass[p] == len(cols)]
    fig.text(0.015, 0.975, "a", fontsize=10, va="top", ha="left", fontweight="bold")
    fig.text(0.04, 0.973, "Five assembly paradigms on eight adversarial stress tests", fontsize=8, va="top", ha="left", fontweight="bold")
    fig.text(0.04, 0.948, "Cells show isoform F1 unless the column says otherwise. {} are perfect on every test; pale cells with bold values are failures.".format(" and ".join(full)),
             fontsize=6.3, va="top", ha="left", color=MUTED)

    # b: null calibration tiles
    axb = fig.add_subplot(gs[0, 0])
    nulls = [("fp_intronic", "Intronic reads only"), ("fp_random_denovo", "Random sequence,\nde novo"),
             ("fp_shuffled_junc", "Shuffled splice\njunctions"), ("fp_permuted_cb_phasing", "Permuted cell\nbarcodes")]
    N = np.array([[T6[p][k] for p in P] for k, _ in nulls], float)
    cm2 = mpl.colors.ListedColormap(["#E3EEF6", "#F3B79C"])
    axb.imshow((N > 0).astype(float), cmap=cm2, vmin=0, vmax=1, aspect="auto")
    for i in range(N.shape[0]):
        for j in range(N.shape[1]):
            axb.text(j, i, str(int(N[i, j])), ha="center", va="center", fontsize=7.5, fontweight="bold" if N[i, j] > 0 else "normal")
    axb.set_xticks(range(len(P))); axb.set_xticklabels([PS[p] for p in P]); axb.xaxis.tick_top()
    axb.set_yticks(range(len(nulls))); axb.set_yticklabels([n for _, n in nulls], fontsize=6.3, linespacing=1.1)
    axb.tick_params(length=0)
    for s in axb.spines.values(): s.set_visible(False)
    axb.set_xticks(np.arange(-.5, len(P)), minor=True); axb.set_yticks(np.arange(-.5, len(nulls)), minor=True)
    axb.grid(which="minor", color="white", lw=1.5); axb.tick_params(which="minor", length=0)
    header(fig, axb, "b", "False transcripts on null inputs", dx=0.135, dy=0.065)

    # c: unspanned link phasing
    axc = fig.add_subplot(gs[0, 1])
    x = np.arange(len(P)); w = 0.36
    f1 = [T4[p]["S20_kruskal_phased_f1"] for p in P]; ch = [T4[p]["S20_chimera_rate"] for p in P]
    axc.bar(x - w / 2, f1, w, color=C["WEFT"], lw=0, label="Phased isoform F1")
    axc.bar(x + w / 2, ch, w, color=C["Trinity"], lw=0, label="Chimera rate")
    for xi, a, b in zip(x, f1, ch):
        axc.text(xi - w / 2, a + 0.02, "{:.0f}".format(a) if a in (0, 1) else "{:.2f}".format(a), ha="center", va="bottom", fontsize=6)
        axc.text(xi + w / 2, b + 0.02, "{:.0f}".format(b) if b in (0, 1) else "{:.2f}".format(b), ha="center", va="bottom", fontsize=6)
    axc.set_ylim(0, 1.2); axc.set_yticks([0, 0.5, 1]); axc.set_ylabel("With 20 cells")
    axc.set_xticks(x); axc.set_xticklabels([PS[p] for p in P]); axc.tick_params(axis="x", length=0)
    axc.legend(loc="lower center", bbox_to_anchor=(0.45, 0.98), ncol=2, frameon=False, handlelength=0.9, columnspacing=1.0, fontsize=6.2)
    for xi, p in zip(x, P):
        ok = T4[p]["S1_honest_unphased"]
        axc.text(xi, -0.3, "yes" if ok else "no", ha="center", va="top", fontsize=6.5, transform=axc.get_xaxis_transform(),
                 fontweight="normal" if ok else "bold", color=INK if ok else C["Trinity"])
    axc.text(0.5, -0.16, "With 1 cell, is the link left unphased (no guess)?", ha="center", va="top", fontsize=6.2, color=MUTED, transform=axc.transAxes)
    header(fig, axc, "c", "Splice sites no read spans", dx=0.055, dy=0.065)

    # d: UMI collapse
    axd = fig.add_subplot(gs[0, 2])
    U = S["T7_umi_pcr_distortion"]["umi_stats"]
    rows = [("Raw reads", U["n_raw_reads"], MUTED), ("Raw UMIs", U["n_raw_umis"], MUTED),
            ("Error satellites\nmerged", U["n_merged_satellites"], C["Trinity"]), ("Final molecules", U["n_final_molecules"], C["WEFT"])]
    for i, (l, v, c) in enumerate(rows):
        axd.plot([1, v], [i, i], color=c, lw=1.2, solid_capstyle="butt"); axd.plot(v, i, "o", color=c, ms=5)
        axd.text(v * 1.25, i, "{:,}".format(v), va="center", ha="left", fontsize=7, fontweight="bold" if i == 3 else "normal")
    axd.set_xscale("log"); axd.set_xlim(30, 30000); axd.set_ylim(len(rows) - 0.5, -0.5)
    axd.set_xticks([100, 1000, 10000]); axd.set_xticklabels(["100", "1k", "10k"]); axd.set_xlabel("Count (log scale)")
    axd.set_yticks(range(len(rows))); axd.set_yticklabels([r[0] for r in rows], fontsize=6.3, linespacing=1.1); axd.tick_params(axis="y", length=0)
    assert U["n_raw_umis"] - U["n_merged_satellites"] == U["n_final_molecules"]
    r1 = S["T7_umi_pcr_distortion"]["P1_MDL_CG"]["abund_r"]
    header(fig, axd, "d", "UMI collapse after PCR", dx=0.125, dy=0.065, sub=("{} of {} true molecules, {} PCR".format(U["n_final_molecules"], find(J, "true_molecules"), str(find(J, "pcr_amplification_range")).replace("-", "–"))
                if find(J, "true_molecules") else "P1 abundance correlation afterwards: r = {:.2f}".format(r1)))
    save(fig, "fig1_paradigm_comparison_and_invariants")

# ───────────────────────────── Figure 2 ─────────────────────────────
def fig2():
    g = lambda lvl, k="f1": (lambda r: r[lvl][k] if lvl in r else None)
    note = lambda ax, t: ax.text(0.0, -0.17, t, transform=ax.transAxes, fontsize=5.6, color=MUTED, va="top", ha="left", linespacing=1.15)
    fig = plt.figure(figsize=(183 * MM, 228 * MM))
    outer = fig.add_gridspec(3, 1, height_ratios=[1.0, 1.05, 1.05], left=0.125, right=0.985, top=0.885, bottom=0.075, hspace=0.62)
    tool_legend(fig, ["WEFT", "StringTie", "IsoQuant", "RNA-Bloom", "Trinity"], y=0.997,
                note="StringTie is run in its matching mode for each input (short reads, -L long reads, --mix hybrid). All values in %, WEFT in bold.")
    # Row a: SIRV
    L = J["lexogen_sirv_69"]
    ga = outer[0].subgridspec(1, 5, wspace=0.12, width_ratios=[1, 1, 1, 0.42, 1])
    grp = [("Intron-chain F1", g("intron_chain")), ("Transcript F1", g("transcript")), ("Locus F1", g("locus"))]
    axs = []
    for i, (key, ttl) in enumerate([("ref_long_ont", "Long reads (ONT)"), ("ref_hybrid", "Hybrid"), ("ref_short_pe", "Short paired-end")]):
        ax = fig.add_subplot(ga[0, i]); axs.append(ax)
        hbars(ax, grp, tools_in(L[key]), show_groups=(i == 0), bh=0.82)
        ax.set_title(ttl); ax.set_xticks([0, 50, 100])
    ax = fig.add_subplot(ga[0, 4])
    dn = [("F1", lambda r: r.get("f1")), ("Precision", lambda r: r.get("prec")), ("Chimeric\ncontigs ↓", lambda r: r.get("chimera_pct"))]
    hbars(ax, dn, tools_in(L["denovo_short_pe"]), bh=0.82)
    ax.set_title("De novo, short reads"); ax.set_xticks([0, 50, 100])
    header(fig, axs[0], "a", "Lexogen SIRV spike-ins, {} known isoforms: reference-guided (left three) and de novo (right)".format(L["ref_long_ont"]["WEFT"]["ref_mrnas"]), dx=0.11)
    # Row b: pombe + chr22
    Pm = J["real_pombe_SRR24726866"]; H = J["human_grch38_chr22"]
    gb = outer[1].subgridspec(1, 3, wspace=0.62, width_ratios=[1, 1, 1.05])
    g4 = [("Base precision", g("base", "prec")), ("Intron-chain F1", g("intron_chain")), ("Transcript F1", g("transcript")), ("Locus F1", g("locus"))]
    ax1 = fig.add_subplot(gb[0, 0]); hbars(ax1, g4, tools_in(Pm["ref_short_pe"]))
    ax1.set_title("Reference-guided, {:,} mRNAs".format(Pm["ref_short_pe"]["WEFT"]["ref_mrnas"])); ax1.set_xticks([0, 50, 100])
    ax2 = fig.add_subplot(gb[0, 1])
    dnp = {t: r for t, r in tools_in(Pm["denovo_500k_pairs"]).items() if "prec" in r}
    hbars(ax2, [("Precision", lambda r: r["prec"]), ("Sensitivity", lambda r: r["sens"]), ("F1", lambda r: r["f1"]), ("Chimeric\ncontigs ↓", lambda r: r["chimera_pct"])], dnp)
    ax2.set_title("De novo, 500k read pairs"); ax2.set_xticks([0, 50, 100])
    for t, r in tools_in(Pm["denovo_500k_pairs"]).items():
        if isinstance(r.get("sec"), str):
            m = re.search(r">(\d+).*?(\d+)%.*?(\d+) min", r["sec"])
            note(ax2, "{} did not finish: {}% done at the {}-minute limit".format(t, m.group(2), m.group(3)))
    header(fig, ax1, "b", r"Real $\mathbfit{S.\,pombe}$ NovaSeq paired-end (SRR24726866)", dx=0.11)
    a3 = fig.add_subplot(gb[0, 2])
    modes = [("ref_long_ont", "Long reads\n(ONT)", lambda r: r["intron_chain"]["f1"]), ("ref_hybrid", "Hybrid", lambda r: r["intron_chain"]["f1"]),
             ("ref_short_pe", "Short\npaired-end", lambda r: r["intron_chain"]["f1"]), ("denovo_short_pe", "De novo,\nshort reads*", lambda r: r["f1"])]
    y = 0; yt = []
    for key, lab, get in modes:
        ys = []
        for t, r in tools_in(H[key]).items():
            v = get(r)
            a3.barh(y, v, height=0.8, color=C[t], lw=0)
            a3.text(v + 1.5, y, "{:.1f}".format(v), va="center", fontsize=5.8, fontweight="bold" if t == "WEFT" else "normal")
            ys.append(y); y += 1
        yt.append((np.mean(ys), lab)); y += 0.9
    a3.set_ylim(y - 1.3, -0.6); a3.set_yticks([a for a, _ in yt]); a3.set_yticklabels([b for _, b in yt]); a3.tick_params(axis="y", length=0)
    a3.set_xlim(0, 117); a3.set_xticks([0, 50, 100]); a3.set_title("Intron-chain F1 by input type")
    note(a3, "* F1 of reference transcripts recovered")
    header(fig, a3, "c", "Human chr22, {} isoforms".format(H["ref_long_ont"]["WEFT"]["ref_mrnas"]), dx=0.1)
    # Row c: harder long-read sets + real short-read sets
    R = J["real_sirv_ont_SRR12961088"]; Mo = J["mouse_chr9_ont_sparse"]; D = J["real_drosophila_DRR051048"]; At = J.get("real_arabidopsis_DRR016125") or J["holdout_arabidopsis_DRR016125"]
    gc = outer[2].subgridspec(1, 5, wspace=0.12, width_ratios=[1, 1, 0.55, 1, 1])
    g3 = [("Intron-chain\nsensitivity", g("intron_chain", "sens")), ("Intron-chain\nprecision", g("intron_chain", "prec")), ("Intron-chain\nF1", g("intron_chain"))]
    c1 = fig.add_subplot(gc[0, 0]); hbars(c1, g3, tools_in(R)); c1.set_title("SIRV, real MinION"); c1.set_xticks([0, 50, 100])
    note(c1, "SRR12961088, direct RNA,\n{:,}k reads".format(round(R["primary_mapped_reads"] / 1000)))
    c2 = fig.add_subplot(gc[0, 1]); hbars(c2, g3, tools_in(Mo), show_groups=False); c2.set_title("Mouse chr9, sparse"); c2.set_xticks([0, 50, 100])
    note(c2, "{} reference mRNAs,\nvery low coverage".format(Mo["WEFT"]["ref_mrnas"]))
    c3 = fig.add_subplot(gc[0, 3]); hbars(c3, g4, tools_in(D)); c3.set_title(r"$\mathit{D.\,melanogaster}$"); c3.set_xticks([0, 50, 100])
    note(c3, "DRR051048,\n{:,} reference mRNAs".format(D["WEFT"]["ref_mrnas"]))
    c4 = fig.add_subplot(gc[0, 4]); hbars(c4, g4, tools_in(At), show_groups=False); c4.set_title(r"$\mathit{A.\,thaliana}$"); c4.set_xticks([0, 50, 100])
    note(c4, "DRR016125,\n{:,} reference mRNAs".format(At["WEFT"]["ref_mrnas"]))
    header(fig, c1, "d", "Long reads, reference-guided", dx=0.11)
    header(fig, c3, "e", "Real short reads, reference-guided", dx=0.11)
    save(fig, "fig2_real_and_reference_benchmarks")

# ───────────────────────────── Figure 3 ─────────────────────────────
def fig3():
    L, H, R, Pm = J["lexogen_sirv_69"], J["human_grch38_chr22"], J["real_sirv_ont_SRR12961088"], J["real_pombe_SRR24726866"]
    fig = plt.figure(figsize=(183 * MM, 215 * MM))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.45, 1.0], left=0.235, right=0.865, top=0.9, bottom=0.055, hspace=0.52)
    hs = [Line2D([], [], marker="o", ls="", color=C[t], ms=5.5, label=NAME[t]) for t in C]
    fig.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, 0.997), ncol=5, frameon=False, handletextpad=0.2, columnspacing=1.6, fontsize=7)
    gt = outer[0].subgridspec(1, 2, wspace=0.42, width_ratios=[1, 1])
    pombe = r"$\mathit{S.\,pombe}$, 500k read pairs"
    rows = [("Long reads, reference-guided", None),
            ("SIRV spike-ins (simulated)", tools_in(L["ref_long_ont"]), "IsoQuant"),
            ("Human chr22", tools_in(H["ref_long_ont"]), "IsoQuant"),
            ("SIRV, real direct RNA, {}k reads".format(round(R["primary_mapped_reads"] / 1000)), tools_in(R), "IsoQuant"),
            ("Short reads, de novo", None),
            ("SIRV spike-ins", tools_in(L["denovo_short_pe"]), "RNA-Bloom"),
            ("Human chr22", tools_in(H["denovo_short_pe"]), "RNA-Bloom"),
            (pombe, tools_in(Pm["denovo_500k_pairs"]), "RNA-Bloom")]
    def dotrows(ax, rows, key, unit, fmtv, lo, hi, ratio_word, labels=True):
        y = 0; yt = []; yl = []
        for row in rows:
            if row[1] is None:
                if labels: ax.text(-0.02, y, row[0], transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.6, fontweight="bold")
                nxt = rows[rows.index(row) + 1][2]
                ax.text(1.02, y, nxt + " ÷ WEFT", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=5.6, color=MUTED); y += 0.8; continue
            lab, ts, vs = row
            ax.plot([lo, min(hi, 1500 if key == "sec" else hi)], [y, y], color=RULE, lw=0.5, zorder=0)
            vals = {}; above = []
            for t, r in ts.items():
                v = r.get(key)
                if v is None: continue
                if isinstance(v, str):
                    m = re.search(r">(\d+).*?(\d+)%", v); lim = float(m.group(1))
                    ax.plot(lim, y, marker=">", color=C[t], ms=6, zorder=3, clip_on=False)
                    ax.text(lim * 1.6, y - 0.56, "> {:.0f} s ({}% done)".format(lim, m.group(2)), ha="right", va="bottom", fontsize=5.5, color=C[t])
                    continue
                failed = (r.get("n_contigs") == 0)
                ax.plot(v, y, "o", ms=9 if failed else 6.2 if t == "WEFT" else 5.2, zorder=3 if t == "WEFT" else 2 if failed else 4,
                        mfc="white" if failed else C[t], mec=C[t], mew=1.0)
                vals[t] = v
                below = (t == "WEFT")
                lift = 0.0
                if not below:
                    if any(max(v, abs(u)) / min(v, abs(u)) < 6 for u in above) : lift = 0.27
                    above.append(v)
                if failed:
                    ax.text(v / 2.1, y, "no output", ha="right", va="center", fontsize=5.5, color=C[t],
                            bbox=dict(fc="white", ec="none", pad=0.8)); continue
                ax.text(v, y + (0.34 if below else -0.3 - lift), fmtv(v), ha="center", va="top" if below else "bottom", fontsize=5.5,
                        fontweight="bold" if below else "normal", color=C[t] if t != "StringTie" else "#9a6a00")
            if vs in vals and "WEFT" in vals:
                f = vals[vs] / vals["WEFT"]
                ax.text(1.02, y, ("{:.0f}×" if f >= 100 else "{:.1f}×").format(f), transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.3,
                        fontweight="bold" if f > 1 else "normal", color=INK)
            if len(vals) == 1 and len(ts) > 1:
                ax.text(hi / 1.15, y - 0.3, "incumbents not measured", ha="right", va="bottom", fontsize=5.5, color=MUTED, style="italic")
            yt.append(y); yl.append(lab if labels else ""); y += 1.5
        ax.set_ylim(y - 0.55, -0.6); ax.set_yticks(yt); ax.set_yticklabels(yl); ax.tick_params(axis="y", length=0)
        ax.set_xscale("log"); ax.set_xlim(lo, hi); ax.spines["left"].set_visible(False)
    axa = fig.add_subplot(gt[0, 0])
    dotrows(axa, rows, "sec", "s", lambda v: ("{:.2f}" if v < 1 else "{:.1f}" if v < 100 else "{:.0f}").format(v), 0.02, 6000, "WEFT vs\nIsoQuant /\nRNA-Bloom")
    axa.set_xticks([0.1, 1, 10, 100, 1000]); axa.set_xticklabels(["0.1", "1", "10", "100", "1,000"])
    axa.set_xlabel("Wall-clock time (s, log scale; lower is better)")
    header(fig, axa, "a", "Runtime", dx=0.22, dy=0.02)
    rrows = rows
    axb = fig.add_subplot(gt[0, 1])
    dotrows(axb, rrows, "peak_ram_mb", "MB", lambda v: ("{:.0f} MB" if v < 1000 else "{:.1f} GB").format(v if v < 1000 else v / 1000), 8, 15000, "", labels=False)
    axb.set_xticks([10, 100, 1000, 10000]); axb.set_xticklabels(["10 MB", "100 MB", "1 GB", "10 GB"])
    axb.set_xlabel("Peak memory (log scale; lower is better)")
    header(fig, axb, "b", "Peak memory (same rows as a)", dx=0.02, dy=0.02)
    # bottom: PARALLAX
    A = J["parallax_zero_ref_annotation"]
    T = list(csv.DictReader(open(TSV), delimiter="\t"))
    ln = np.array([float(r.get("transcript_len") or r["tx_len_nt"]) for r in T]); bs = np.array([float(r["bitscore"]) for r in T])
    pid = np.array([float(r["pident"]) for r in T]); cert = np.array([r["phasing_certified"] == "1" for r in T])
    assert len(T) == A["n_annotated_transcripts"]
    gb = outer[1].subgridspec(1, 2, wspace=0.5, width_ratios=[1.9, 1])
    outer.update(left=0.235)
    axc = fig.add_subplot(gb[0, 0])
    o = np.argsort(pid)
    sc = axc.scatter(ln[o][cert[o]], bs[o][cert[o]], c=pid[o][cert[o]], cmap="viridis", vmin=0, vmax=100, s=20, lw=0.3, ec="white", zorder=3)
    if (~cert).any():
        axc.scatter(ln[~cert], bs[~cert], c=pid[~cert], cmap="viridis", vmin=0, vmax=100, s=26, marker="X", lw=0.6, ec=INK, zorder=4)
    cb = fig.colorbar(sc, ax=axc, pad=0.02, fraction=0.045, aspect=22); cb.set_label("Amino-acid identity (%)", fontsize=6.5); cb.outline.set_visible(False); cb.ax.tick_params(length=2)
    axc.set_xlabel("Assembled transcript length (nt)"); axc.set_ylabel("Best protein hit bitscore")
    axc.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: "{:,.0f}".format(v)))
    axc.set_ylim(0, bs.max() * 1.48); axc.set_yticks([t for t in axc.get_yticks() if t <= bs.max() * 1.05]); axc.set_xlim(ln.min() - 120, ln.max() + 120)
    full = pid >= 100
    if full.any():
        assert int(full.sum()) == A.get("n_exact_100pct_identity", int(full.sum()))
        lo_, hi_ = ln[full].min() / 1000, ln[full].max() / 1000
        axc.text(0.035, 0.845, "{} transcripts at 100% identity, {:.1f}–{:.1f} kb long".format(int(full.sum()), lo_, hi_),
                 transform=axc.transAxes, fontsize=6.3, va="top", ha="left", color=INK)
    hs = [Line2D([], [], marker="o", ls="", mfc=MUTED, mec="white", ms=5, label="Phasing-certified ({:.1f}%)".format(100 * cert.mean())),
          Line2D([], [], marker="X", ls="", mfc=MUTED, mec=INK, mew=0.5, ms=5.5, label="Not certified ({})".format(int((~cert).sum())))]
    axc.legend(handles=hs, loc="upper left", bbox_to_anchor=(0.0, 1.0), frameon=False, fontsize=6.3, handletextpad=0.3, borderaxespad=0.2)
    assert abs(100 * cert.mean() - A["phasing_certified_pct"]) < 0.01
    header(fig, axc, "c", r"No reference genome: WEFT de novo transcripts from real $\mathbfit{S.\,pombe}$ reads, annotated by PARALLAX " + V["PARALLAX"], dx=0.22, dy=0.045,
           sub="The {} longest de novo transcripts from WEFT {}: {} matched a protein ({} distinct proteins); index and search took {:.0f} s on one GPU".format(
               A.get("n_query_denovo_transcripts") or A["n_input_denovo_transcripts"], A.get("weft_version", J["version"]), A["n_annotated_transcripts"], A["n_unique_proteins_recovered"], A["total_sec"]))
    axd = fig.add_subplot(gb[0, 1])
    axd.hist(pid, bins=np.arange(0, 105, 5), color=C["WEFT"], lw=0.4, ec="white")
    axd.axvline(pid.mean(), color=INK, lw=0.7, ls=(0, (3, 2)))
    axd.text(pid.mean() - 2, axd.get_ylim()[1] * 0.97, "mean {:.0f}%".format(pid.mean()), fontsize=6.3, va="top", ha="right")
    axd.set_xlabel("Amino-acid identity of best hit (%)"); axd.set_ylabel("Transcripts"); axd.set_xlim(0, 100)
    axd.set_title("Identity of the {} hits".format(len(T)), pad=6, fontsize=7.2)
    save(fig, "fig3_systems_scaling_and_parallax_bridge")

if __name__ == "__main__":
    fig1(); fig2(); fig3(); print("ok")
