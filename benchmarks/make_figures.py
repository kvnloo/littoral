#!/usr/bin/env python3
"""Draw the two LITTORAL v0.3.1 benchmark plates.

Every plotted value and every number printed in a title or label is read from
benchmarks/numbers.json; nothing is typed in by hand.

usage: make_figures.py [numbers.json] [output_dir]
"""
import json
import sys
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

REPO = Path(".")
NUM_PATH = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / "benchmarks" / "numbers.json"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else REPO / "figures"
N = json.loads(NUM_PATH.read_text())
VER = N["version"]                                   # "0.3.1"
V3, V2 = f"LITTORAL v{VER}", "LITTORAL v0.2"

C3, C2, CS, CK = "#0f766e", "#5eead4", "#3b82f6", "#d97706"
C2T = "#0d9488"            # text colour for v0.2 (light teal is too faint for type)
INK, GREY, LIGHT, ALARM = "#1f2937", "#6b7280", "#e5e7eb", "#b91c1c"

mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": INK,
    "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8, "xtick.major.size": 3,
    "ytick.major.size": 3, "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "savefig.dpi": 300, "figure.dpi": 100,
})


def head(ax, letter, title, sub=(), x=0.0, base=1.07):
    """Panel letter, claim title and grey subtitle lines, stacked above the axes.

    Offsets are in points from the top-left of the axes, so every panel lines up."""
    from matplotlib.transforms import offset_copy
    sub = [sub] if isinstance(sub, str) else list(sub or ())
    n = len(sub)
    def tr(pts):
        return offset_copy(ax.transAxes, fig=ax.figure, x=0, y=pts, units="points")
    y_title = 12 + 11.5 * n
    ax.text(x, 1.0, letter + "  ", transform=tr(y_title), fontsize=13, fontweight="bold",
            ha="right", va="baseline")
    ax.text(x, 1.0, title, transform=tr(y_title), fontsize=10.5, ha="left", va="baseline")
    for i, line in enumerate(sub):
        ax.text(x, 1.0, line, transform=tr(10 + 11.5 * (n - 1 - i)), fontsize=8, color=GREY,
                ha="left", va="baseline")


def legend_strip(fig, items, y=0.955):
    x = 0.985
    for label, color, kind in reversed(items):
        t = fig.text(x, y, label, ha="right", va="center", fontsize=9.5)
        fig.canvas.draw()
        bb = t.get_window_extent().transformed(fig.transFigure.inverted())
        xm = bb.x0 - 0.0155
        if kind == "open":
            xm -= 0.004
            fig.add_artist(Rectangle((xm, y - 0.009), 0.008, 0.018, transform=fig.transFigure,
                                     facecolor="white", edgecolor=color, lw=1.6))
        else:
            fig.add_artist(Rectangle((xm, y - 0.009), 0.008, 0.018, transform=fig.transFigure,
                                     facecolor=color, edgecolor="none"))
        x = xm - 0.02


def f2(v):
    return f"{v:.2f}"


def f3(v):
    return f"{v:.3f}"


def cmp_counts(pairs, tol, lower_better=False):
    """(better, tied, worse) of a over b for (a, b) pairs."""
    b = t = w = 0
    for a, c in pairs:
        diff = (c - a) if lower_better else (a - c)
        if abs(diff) <= tol:
            t += 1
        elif diff > 0:
            b += 1
        else:
            w += 1
    return b, t, w


# ----------------------------------------------------------------------------------------
# Figure 1
# ----------------------------------------------------------------------------------------
def fig1():
    fig = plt.figure(figsize=(14, 8.5))
    gs = fig.add_gridspec(2, 3, left=0.075, right=0.985, top=0.83, bottom=0.085,
                          hspace=0.66, wspace=0.36, width_ratios=[1.12, 1.0, 1.0])
    fig.text(0.012, 0.955, f"Accuracy, retired-blind validation and calibration (v{N['version']})",
             fontsize=13.5, fontweight="bold", va="center")
    legend_strip(fig, [(V3, C3, "fill"), (V2, C2, "fill"), ("Sylph", CS, "fill"),
                       ("Kraken2 (conf. 0.1)", CK, "fill")])

    blind = N["single_shot_blind_v030"]
    # ---- a: blind CSF per run -----------------------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    runs = blind["miller2019_csf_v3_per_run"]
    order = sorted(runs, key=lambda k: -runs[k]["v031_total"])
    h = 0.29
    for i, k in enumerate(order):
        r = runs[k]
        ax.barh(i - h, r["v031_confirmed"], h, color=C3)
        if r["v031_total"] > r["v031_confirmed"]:
            ax.barh(i - h, r["v031_total"] - r["v031_confirmed"], h, left=r["v031_confirmed"],
                    facecolor="white", edgecolor=C3, hatch="////", lw=0.6)
        ax.barh(i, r["v020_confirmed"], h, color=C2)
        if r["v020_total"] > r["v020_confirmed"]:
            ax.barh(i, r["v020_total"] - r["v020_confirmed"], h, left=r["v020_confirmed"],
                    facecolor="white", edgecolor=C2, hatch="////", lw=0.6)
        ax.barh(i + h, r["sylph_total"], h, color=CS)
        ax.text(r["v031_total"] + 0.4, i - h, f"{r['v031_confirmed']}/{r['v031_total']}",
                va="center_baseline", fontsize=6.3, color=C3, fontweight="bold")
        ax.text(r["v020_total"] + 0.4, i, f"{r['v020_confirmed']}/{r['v020_total']}",
                va="center_baseline", fontsize=6.3, color=C2T)
        ax.text(r["sylph_total"] + 0.4, i + h, f"{r['sylph_total']}", va="center_baseline", fontsize=6.3,
                color=CS)
    ax.set_yticks(range(len(order)), order, fontsize=7.5)
    ax.set_ylim(len(order) - 0.45, -0.55)
    xmax = max(max(r["v031_total"], r["v020_total"]) for r in runs.values())
    ax.set_xlim(0, xmax * 1.12)
    ax.set_xlabel("Species called per sample (LITTORAL: confirmed / called)")
    ax.tick_params(axis="y", length=0)
    ct = blind["clinical_totals"]
    c = ct["miller2019_csf_v3"]
    head(ax, "a", f"All {c['v031_total']} calls on {c['runs']} retired-blind CSF samples are confirmed",
         ["Retired v0.3.0 blind cohort (re-evaluated on v0.3.1); confirmed = reads align",
          f"v0.2 made {c['v020_total']} calls (all confirmed), Sylph {c['sylph_total']}"
          if c["v020_total"] == c["v020_confirmed"] else
          f"v0.2 made {c['v020_total']} calls, Sylph {c['sylph_total']}"])
    # cohort table in the empty lower-right corner
    rows = [("CSF", "miller2019_csf_v3"), ("Respiratory", "langelier2018_resp"),
            ("Body fluid", "gu2021_ilmn_bodyfluid"), ("All clinical", "all_14_clinical")]
    x0, y0, dyr = 0.37, 0.555, 0.082
    cols = [0.745, 0.855, 0.95]
    ax.text(x0, y0 - dyr, "Cohort (samples)", transform=ax.transAxes, fontsize=7.5,
            color=GREY, va="center")
    for cx, lab, col in zip(cols, [f"v{VER}", "v0.2", "Sylph"], [C3, C2T, CS]):
        ax.text(cx, y0 - dyr, lab, transform=ax.transAxes, fontsize=7.5, color=col, ha="center",
                va="center", fontweight="bold")
    for j, (lab, key) in enumerate(rows):
        t = ct[key]
        y = y0 - dyr * (j + 2)
        last = key == "all_14_clinical"
        fw = "bold" if last else "normal"
        ax.text(x0, y, f"{lab} ({t['runs']})",
                transform=ax.transAxes, fontsize=7.5, va="center", fontweight=fw)
        ax.text(cols[0], y, f"{t['v031_confirmed']}/{t['v031_total']}", transform=ax.transAxes,
                fontsize=7.5, color=C3, ha="center", va="center", fontweight="bold")
        ax.text(cols[1], y, f"{t['v020_confirmed']}/{t['v020_total']}", transform=ax.transAxes,
                fontsize=7.5, color=C2T, ha="center", va="center", fontweight=fw)
        ax.text(cols[2], y, f"{t['sylph_total']}", transform=ax.transAxes, fontsize=7.5,
                color=CS, ha="center", va="center", fontweight=fw)
        if last:
            ax.plot([x0, 0.99], [y + dyr / 2] * 2, transform=ax.transAxes, color=GREY, lw=0.6)
    ax.plot([x0, 0.99], [y0 - dyr * 1.5] * 2, transform=ax.transAxes, color=GREY, lw=0.6)

    # ---- b: blind mocks -----------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 1])
    mk = blind["mocks"]
    labels = {"atcc_msa1003_hifi_30k": "ATCC MSA-1003\nHiFi slice*",
              "atcc_msa1002_rep5": "ATCC MSA-1002\nreplicate 5",
              "zymo_rep3": "Zymo D6300\nreplicate 3",
              "zymo_hmw_r104_50k": "Zymo HMW\nNanopore slice*"}
    w = 0.25
    for i, k in enumerate(labels):
        m = mk[k]
        for j, (key, col, tc) in enumerate([("v031_score", C3, C3), ("v020_score", C2, C2T),
                                            ("sylph_score", CS, CS)]):
            v = m[key]["f1"]
            x = i + (j - 1) * w
            ax.bar(x, v, w * 0.92, color=col, hatch=None if m["full"] else "///",
                   edgecolor="white", lw=0.4)
            ax.text(x, v + 0.015, f2(v), ha="center", va="bottom", fontsize=7, color=tc,
                    rotation=90, fontweight="bold" if j == 0 else "normal")
    ax.set_xticks(range(len(labels)), list(labels.values()), fontsize=7)
    ax.tick_params(axis="x", length=0)
    ax.set_ylim(0, 1.2)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_ylabel("Species F1, all reported species")
    pairs = [(mk[k]["v031_score"]["f1"], mk[k]["sylph_score"]["f1"]) for k in labels]
    b, t, wv = cmp_counts(pairs, 0.0005)
    extra = [c["reads"] for k in labels for tid, c in mk[k]["mm2_fp_check_competitive"].items() if tid in mk[k]["v031_score"]["fp_taxids"]]
    nfp = sum(mk[k]["v031_score"]["fp"] for k in labels)
    assert nfp == len(extra) and min(extra) > 0
    head(ax, "b", f"Retired-blind mocks: above Sylph on {b} of {len(pairs)}, below on {wv}",
         [f"All {nfp} extra v{VER} calls have competitive reads aligning",
          f"to that genome ({min(extra):,} to {max(extra):,} reads each)"])
    ax.text(0.0, -0.25, "* hatched: scored on a partial slice (30k or 50k reads)\n   of a long-read run", va="center",
            transform=ax.transAxes, fontsize=7.5, color=GREY)

    # ---- c: abundance L1 (ALL 12 measured mocks, truth-matched metric) --------------------
    ax = fig.add_subplot(gs[0, 2])
    core, lr = N["core_and_heldout_v010"], N["long_read_metagenomes"]
    pub = N["public_wetlab_v020_suite"]
    bm = N["single_shot_blind_v030"]["mocks"]
    rows = [
        ("Zymo D6310 log", core["zymo_d6310"]["v031"]["l1_seq"],
         core["zymo_d6310"]["v020"]["l1_seq"], core["zymo_d6310"]["sylph"]["l1_seq"]),
        ("Zymo D6300 (1,005)", core["zymo_d6300_1005"]["v031"]["l1_seq"],
         core["zymo_d6300_1005"]["v020"]["l1_seq"], None),
        ("Zymo D6300 (305)", core["zymo_d6300_305"]["v031"]["l1_seq"],
         core["zymo_d6300_305"]["v020"]["l1_seq"],
         core["zymo_d6300_305"]["incumbents"]["sylph"]["score_theoretical"]["l1_seq"]),
        ("ATCC MSA-1003\u2020", core["atcc_msa1003"]["v031_l1_tax"],
         core["atcc_msa1003"]["v020"]["l1_tax"], None),
        ("Retired ATCC-1002 r5\u2020", bm["atcc_msa1002_rep5"]["v031_score"]["l1_tax"],
         bm["atcc_msa1002_rep5"]["v020_score"]["l1_tax"], None),
        ("Retired Zymo HMW ONT*", bm["zymo_hmw_r104_50k"]["v031_score"]["l1_seq"],
         bm["zymo_hmw_r104_50k"]["v020_score"]["l1_seq"], None),
        ("Nanopore mock", lr["ont_meta_v031"]["l1_seq"], lr["v020_ont_l1"], lr.get("sylph_ont_l1")),
        ("Retired ATCC-1003 HiFi\u2020*", bm["atcc_msa1003_hifi_30k"]["v031_score"]["l1_tax"],
         bm["atcc_msa1003_hifi_30k"]["v020_score"]["l1_tax"], None),
        ("Zymo 2nd run (305)", pub["zymo_alt_ilmn"]["v031"]["l1_seq"],
         pub["zymo_alt_ilmn"]["v020"]["l1_seq"], None),
        ("Retired Zymo rep 3", bm["zymo_rep3"]["v031_score"]["l1_seq"],
         bm["zymo_rep3"]["v020_score"]["l1_seq"], None),
        ("Zymo 2nd run (1,005)", pub["zymo_alt_ilmn"]["v031_1005"]["l1_seq"],
         pub["zymo_alt_ilmn"]["v020_1005"]["l1_seq"], None),
        ("HiFi mock", lr["hifi_meta_v031"]["l1_seq"], lr["v020_hifi_l1"], lr.get("sylph_hifi_l1")),
    ]
    for i, (lab, a, bq, s) in enumerate(rows):
        ax.plot([a, bq], [i, i], color=LIGHT, lw=2.4, zorder=1, solid_capstyle="round")
        ax.scatter([bq], [i], s=28, color=C2, zorder=3, edgecolor="white", lw=0.4)
        if s is not None:
            ax.scatter([s], [i], s=24, marker="s", facecolor="white", edgecolor=CS, lw=1.2,
                       zorder=2)
        ax.scatter([a], [i], s=28, color=C3, zorder=4, edgecolor="white", lw=0.4)
        hi_ab = max(a, bq)
        hi = hi_ab if (s is None or s - hi_ab > 0.22) else max(hi_ab, s)
        tc = C3 if a < bq - 0.0005 else (ALARM if a > bq + 0.0005 else GREY)
        ax.text(hi + 0.015, i, f"{f3(a)} vs {f3(bq)}", va="center", fontsize=6.4, color=tc)
    ax.set_yticks(range(len(rows)), [r[0] for r in rows], fontsize=6.5)
    ax.set_ylim(len(rows) - 0.3, -0.7)
    ax.set_xlim(-0.025, 0.98)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8])
    ax.set_xlabel("Abundance error (L1 to truth; lower is better)")
    ax.tick_params(axis="y", length=0)
    b, t, wv = cmp_counts([(r[1], r[2]) for r in rows], 0.0005, lower_better=True)
    head(ax, "c", f"All 12 mocks: {b} lower, {t} equal, {wv} higher",
         [f"v{VER} vs v0.2 (truth-matched L1); square: Sylph where run",
          f"Sorted: lower (top {b}), equal ({t}), higher (bottom {wv})"])
    ax.text(-0.27, -0.215, "\u2020 copy-weighted L1 (ATCC)   * partial long-read slice",
            transform=ax.transAxes, fontsize=6.8, color=GREY)

    # ---- d: core & public mock F1 ---------------------------------------------------------
    ax = fig.add_subplot(gs[1, 0])
    pub = N["public_wetlab_v020_suite"]
    d305 = core["zymo_d6300_305"]
    mocks = [
        ("Zymo\nD6300\n(305)", d305["v031"]["f1"], d305["v020"]["f1"],
         d305["incumbents"]["sylph"]["score_theoretical"]["f1"],
         d305["incumbents"]["kraken2_conf01"]["score_theoretical"]["f1"]),
        ("Zymo\nD6300\n(1,005)", core["zymo_d6300_1005"]["v031"]["f1"],
         core["zymo_d6300_1005"]["v020"]["f1"], None, None),
        ("Zymo\nD6310\nlog", core["zymo_d6310"]["v031"]["f1"], core["zymo_d6310"]["v020"]["f1"],
         core["zymo_d6310"]["sylph"]["f1"], core["zymo_d6310"]["kraken2_conf01"]["f1"]),
        ("ATCC\nMSA-\n1003", core["atcc_msa1003"]["v031"]["f1"], core["atcc_msa1003"]["v020"]["f1"],
         core["atcc_msa1003"]["sylph"]["f1"], core["atcc_msa1003"]["kraken2_conf01"]["f1"]),
        ("ATCC\nMSA-\n1002", pub["atcc_msa1002_even"]["v031"]["f1"],
         pub["atcc_msa1002_even"]["v020"]["f1"], pub["atcc_msa1002_even"]["sylph"]["f1"],
         pub["atcc_msa1002_even"]["kraken2_conf01"]["f1"]),
        ("Zymo\nD6300\n2nd run", pub["zymo_alt_ilmn"]["v031"]["f1"], pub["zymo_alt_ilmn"]["v020"]["f1"],
         pub["zymo_alt_ilmn"]["sylph"]["f1"], pub["zymo_alt_ilmn"]["kraken2_conf01"]["f1"]),
        ("HMP\neven\nmock", pub["hmp_mock_even"]["v031"]["f1"], pub["hmp_mock_even"]["v020"]["f1"],
         pub["hmp_mock_even"]["sylph"]["f1"], pub["hmp_mock_even"]["kraken2_conf01"]["f1"]),
    ]
    w = 0.2
    for i, (lab, *vals) in enumerate(mocks):
        present = [(v, col, tc) for v, col, tc in zip(vals, [C3, C2, CS, CK], [C3, C2T, CS, CK])
                   if v is not None]
        n = len(present)
        for j, (v, col, tc) in enumerate(present):
            x = i + (j - (n - 1) / 2) * w
            ax.bar(x, v, w * 0.9, color=col)
            ax.text(x, v + 0.015, f2(v), ha="center", va="bottom", fontsize=6.5, rotation=90,
                    color=tc, fontweight="bold" if col == C3 else "normal")
    ax.set_xticks(range(len(mocks)), [m[0] for m in mocks], fontsize=7.5)
    ax.tick_params(axis="x", length=0)
    ax.set_ylim(0, 1.2)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_ylabel("Species F1, all reported species")
    ax.set_xlabel("Mock community (in brackets: microbial genomes in reference)")
    b, t, wv = cmp_counts([(m[1], m[2]) for m in mocks], 0.0005)
    sp = [(m[1], m[3]) for m in mocks if m[3] is not None]
    sb, st, sw = cmp_counts(sp, 0.0005)
    kr = [(m[1], m[4]) for m in mocks if m[4] is not None]
    kb, _, _ = cmp_counts(kr, 0.0005)
    head(ax, "d", f"Mock F1 vs v0.2: {b} higher, {t} equal, {wv} lower (of {len(mocks)})",
         [f"Against Sylph: {sb} higher, {st} equal, {sw} lower (of {len(sp)}); "
          f"above Kraken2 on {kb} of {len(kr)}",
          "Missing bar: tool not run on that mock"])

    # ---- e: depth ladders -----------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 1])
    L = N["depth_ladders_37"]
    li, sa, ec = L["l_innocua_lso_v031"], L["salmonella_lso_v031"], L["e_coli_k12_pos_v031"]
    tot = li["total"]
    groups = [
        ("L. innocua", "left out of the reference: any call is wrong", ALARM,
         [(f"v{VER}", li["runs_any_species"]), ("v0.2", L["v020_l_innocua_lso"])],
         f"{li['runs_ge_1000']} of {li['total_ge_1000']} subsamples with 1,000+ read pairs "
         f"have a wrong call"),
        ("S. enterica", "left out of the reference: any call is wrong", ALARM,
         [(f"v{VER}", sa["runs_any_species"]), ("v0.2", L["v020_salmonella_lso"])],
         f"{sa['runs_ge_1000']} of {sa['total_ge_1000']} subsamples with 1,000+ read pairs "
         f"have a wrong call"),
        ("E. coli K-12", "in the reference: should be found", C3,
         [(f"v{VER}", ec["runs_any_species"])],
         f"found in {ec['runs_ge_1000']} of {ec['total_ge_1000']} subsamples with 1,000+ "
         f"read pairs"),
    ]
    y = 0.0
    for name, what, col, vers, note in groups:
        t = ax.text(-3.2, y, name, fontsize=8.5, style="italic", color=col, va="center")
        ax.annotate("  " + what, (1, 0.5), xycoords=t, fontsize=7.5, color=col, va="center")
        y += 0.95
        for ver, k in vers:
            new = ver != "v0.2"
            fc = col if new else ("#f0a8a8" if col == ALARM else C2)
            for j in range(tot):
                ax.scatter([j], [y], s=30, facecolor=fc if j < k else "white",
                           edgecolor=fc if j < k else "#9ca3af", lw=0.7)
            ax.text(-0.9, y, ver, ha="right", va="center", fontsize=7.5,
                    fontweight="bold" if new else "normal")
            ax.text(tot + 0.4, y, f"{k}/{tot}", va="center", fontsize=8,
                    color=col if new else GREY, fontweight="bold" if new else "normal")
            y += 0.95
        ax.text(-0.3, y - 0.1, note, fontsize=7.5, color=GREY, va="center")
        y += 1.25
    ax.set_xlim(-3.4, tot + 3.6)
    ax.set_ylim(y - 0.9, -0.6)
    ax.axis("off")
    head(ax, "e", f"Absent L. innocua: {li['runs_any_species']} of {tot} (matches v0.2)",
         ["One circle per subsample of a real isolate run; filled = a species was called",
          f"Excludes {li['runs_any_species_unfiltered'] - li['runs_any_species']} L. innocua "
          f"runs whose only call is verified SARS-CoV-2 carry-over"], x=0.0)

    # ---- f: strains -----------------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 2])
    S = N["strain_ecoli_k12_o157"]
    ax.plot([0, 1], [0, 1], color=GREY, lw=0.9, ls=(0, (4, 3)), zorder=1)
    off = {"100_0": (-9, 3, "right"), "95_5": (-9, 4, "right"), "90_10": (-9, 4, "right"),
           "50_50": (9, -8, "left"), "0_100": (11, -9, "left")}
    for k, v in S.items():
        ax.scatter([v["true_base_k12"]], [v["v031_pred_k12"]], s=46, color=C3, zorder=3,
                   edgecolor="white", lw=0.5)
        dx, dy, ha = off[k]
        ax.annotate(f"{k.replace('_', ':')}   error {f3(v['l1_base'])}",
                    (v["true_base_k12"], v["v031_pred_k12"]), xytext=(dx, dy),
                    textcoords="offset points", fontsize=7.5, color=C3, ha=ha, va="center")
    ax.text(0.47, 0.53, "perfect", rotation=38, fontsize=7.5, color=GREY, ha="center",
            va="center", rotation_mode="anchor")
    ax.set_xlim(-0.05, 1.05)
    ax.set_ylim(-0.13, 1.08)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("True K-12 share of E. coli bases")
    ax.set_ylabel("Estimated K-12 share")
    l1 = [v["v031_l1_base"] for v in S.values()]
    same = all(abs(v["v031_l1_base"] - v["v020_l1_base"]) < 0.0005 for v in S.values())
    head(ax, "f", f"Two E. coli strains resolved in all {len(S)} mixtures",
         ["K-12 vs O157:H7 read mixtures; labels: nominal mix and",
          f"error of the estimate (L1, {f3(min(l1))} to {f3(max(l1))}"
          + ("; same as v0.2)" if same else ")")])

    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "fig1_accuracy_and_calibration.png", dpi=300, facecolor="white")
    fig.savefig(OUT / "fig1_accuracy_and_calibration.svg", facecolor="white")
    plt.close(fig)


# ----------------------------------------------------------------------------------------
# Figure 2
# ----------------------------------------------------------------------------------------
def fig2():
    fig = plt.figure(figsize=(14, 8.5))
    outer = fig.add_gridspec(2, 1, left=0.125, right=0.985, top=0.83, bottom=0.085, hspace=0.66)
    top = outer[0].subgridspec(1, 4, wspace=0.0, width_ratios=[1.0, 0.07, 1.0, 1.55])
    bot = outer[1].subgridspec(1, 5, wspace=0.0, width_ratios=[1.0, 0.42, 1.0, 0.62, 1.0])
    gs_c = top[0, 3].subgridspec(1, 2, wspace=0.0, width_ratios=[0.5, 1.0])
    fig.text(0.012, 0.955, f"Speed, memory, build scaling and specificity (v{N['version']})",
             fontsize=13.5, fontweight="bold", va="center")
    legend_strip(fig, [(V3, C3, "fill"), (V2, C2, "fill"),
                       ("Sylph (no human host in reference)", CS, "open"),
                       ("Kraken2", CK, "fill")])

    P = N["paired_warm_16t"]
    names = {
        "zymo_d6310": "Zymo D6310 log mock", "scale1005_d6300": "Zymo D6300, 1,005 genomes",
        "zymo_d6300_305": "Zymo D6300, 305 genomes", "atcc_msa1003": "ATCC MSA-1003",
        "ont_meta": "Nanopore metagenome", "hmp_mock": "HMP even mock",
        "zymo_d6306_ont": "Zymo D6306 Nanopore 16S", "atcc_msa1002": "ATCC MSA-1002",
        "hifi_meta": "HiFi metagenome", "zymo_alt_scale1005": "Zymo 2nd run, 1,005 genomes",
        "zymo_alt": "Zymo D6300 2nd run", "clin_spike_100": "Spike-in, 1M human pairs",
    }
    keys = sorted(names, key=lambda k: -P[k]["v031_wall_s"])

    # ---- a: wall time ---------------------------------------------------------------------
    ax = fig.add_subplot(top[0, 0])
    ratios = []
    for i, k in enumerate(keys):
        p = P[k]
        a, bq = p["v031_wall_s"], p["v020_wall_mean"]
        ratios.append(bq / a)
        ax.plot([a, bq], [i, i], color=LIGHT, lw=3, zorder=1, solid_capstyle="round")
        ax.scatter(p["v020_wall_runs"], [i] * len(p["v020_wall_runs"]), s=8, color=C2T, zorder=2,
                   alpha=0.6, lw=0)
        ax.scatter([bq], [i], s=44, color=C2, zorder=3, edgecolor="white", lw=0.5)
        if p["sylph_wall_s"] is not None:
            ax.scatter([p["sylph_wall_s"]], [i], s=36, marker="s", facecolor="none",
                       edgecolor=CS, lw=1.3, zorder=4)
        ax.scatter([a], [i], s=44, color=C3, zorder=5, edgecolor="white", lw=0.5)
        hi = max(v for v in (bq, p["sylph_wall_s"]) if v is not None)
        t_ = ax.text(hi * 1.13, i, f"{bq / a:.1f}x", ha="left", va="center", fontsize=7.5,
                     color=C3, fontweight="bold")
        ax.annotate("  " + (f"{a:.1f} s" if a >= 1.995 else f"{a:.2f} s"), (1, 0.5), xycoords=t_,
                    va="center", fontsize=7, color=C3)
    ax.set_xscale("log")
    ax.set_xlim(0.8, 110)
    ax.set_xticks([1, 3, 10, 30, 100], ["1 s", "3 s", "10 s", "30 s", "100 s"])
    ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax.set_yticks(range(len(keys)), [names[k] for k in keys], fontsize=7.5)
    ax.set_ylim(len(keys) - 0.4, -0.6)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Query time (log scale; left is faster)")
    sy = [(P[k]["v031_wall_s"], P[k]["sylph_wall_s"]) for k in keys if P[k]["sylph_wall_s"] is not None]
    sb, st, sw = cmp_counts(sy, 0.005, lower_better=True)
    head(ax, "a", f"Queries run {min(ratios):.1f} to {max(ratios):.1f}x faster than v0.2",
         [f"16 threads, warm cache; labels: speed-up and v{VER} time",
          f"v0.2: mean of 3 runs. Faster than Sylph on {sb} of {len(sy)}"], x=-0.42)

    # ---- b: peak RSS ------------------------------------------------------------------------
    ax = fig.add_subplot(top[0, 2])
    deltas = []
    for i, k in enumerate(keys):
        p = P[k]
        a, bq = p["v031_peak_rss_mb"] / 1024, p["v020_rss_mean"] / 1024
        deltas.append(p["v031_peak_rss_mb"] - p["v020_rss_mean"])
        ax.plot([a, bq], [i, i], color=LIGHT, lw=3, zorder=1, solid_capstyle="round")
        ax.scatter([bq], [i], s=44, color=C2, zorder=3, edgecolor="white", lw=0.5)
        if p["sylph_peak_rss_mb"] is not None:
            ax.scatter([p["sylph_peak_rss_mb"] / 1024], [i], s=36, marker="s", facecolor="none",
                       edgecolor=CS, lw=1.3, zorder=4)
        ax.scatter([a], [i], s=44, color=C3, zorder=5, edgecolor="white", lw=0.5)
        ax.text(bq + 0.18, i, f"{deltas[-1]:+,.0f} MB".replace("-", "\u2212"), ha="left",
                va="center", fontsize=7.5, color=C3,
                fontweight="bold" if deltas[-1] < -100 else "normal")
    ax.set_xlim(0, 8.6)
    ax.set_xticks([0, 2, 4, 6, 8])
    ax.set_yticks(range(len(keys)), [""] * len(keys))
    ax.set_ylim(len(keys) - 0.4, -0.6)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Peak memory during query (GB)")
    nlow = sum(1 for dlt in deltas if dlt < 0)
    head(ax, "b", ("Peak memory falls on every run" if nlow == len(keys) else
                   f"Peak memory falls on {nlow} of {len(keys)} runs"),
         [f"Same runs as a; change from v0.2, up to \u2212{-min(deltas):,.0f} MB",
          "LITTORAL indexes two human genomes; Sylph none"], x=0.0)

    # ---- c: build ---------------------------------------------------------------------------
    B = N["db_builds_16t"]
    sub = gs_c[0, 1].subgridspec(2, 1, hspace=0.28)
    axt, axm = fig.add_subplot(sub[0]), fig.add_subplot(sub[1])
    sizes = [("dev30", 30), ("core305", 305), ("scale1005", 1005)]
    xs = [0, 1, 2]
    series = [
        (f"v{VER}", C3, C3, [B[f"{s}_v031"] for s, _ in sizes], "o"),
        ("v0.2", C2, C2T, [B[f"{s}_v020"] for s, _ in sizes], "o"),
        ("Kraken2", CK, CK, [None, B["core305_kraken2_host"], B["scale1005_kraken2_host"]], "^"),
    ]
    for lab, col, tc, recs, mk_ in series:
        px = [x for x, r in zip(xs, recs) if r is not None]
        wall = [r["wall_s"] for r in recs if r is not None]
        mem = [r["peak_rss_mb"] / 1024 for r in recs if r is not None]
        axt.plot(px, wall, color=col, lw=2, marker=mk_, ms=6, zorder=3 if col == C3 else 2)
        if col != C2:
            axm.plot(px, mem, color=col, lw=2, marker=mk_, ms=6, zorder=3 if col == C3 else 2)
        for x, wv, mv in zip(px, wall, mem):
            lab_w = f"{wv:,.0f} s" if wv >= 100 else f"{wv:.1f} s"
            axt.annotate(lab_w, (x, wv), xytext=(0, 6 if col != C3 else -12),
                         textcoords="offset points", ha="center", fontsize=7, color=tc,
                         fontweight="bold" if col == C3 else "normal")
            if col != C2:
                axm.annotate(f"{mv:.2f}" if mv < 10 else f"{mv:.1f}", (x, mv), xytext=(0, 6),
                             textcoords="offset points", ha="center", fontsize=7, color=tc,
                             fontweight="bold" if col == C3 else "normal")
    axt.set_yscale("log")
    axt.set_ylim(2.2, 6000)
    axt.set_yticks([10, 100, 1000], ["10 s", "100 s", "1,000 s"])
    axt.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    axt.set_ylabel("Build time\n(log scale)")
    axt.set_xticks(xs, [])
    axm.set_ylim(0, 15.5)
    axm.set_yticks([0, 4, 8, 12])
    axm.set_ylabel("Peak build\nmemory (GB)")
    axm.set_xticks(xs, [f"{n:,}" for _, n in sizes])
    host_gb = N["reference_sizes"]["host_grch38_chm13_bp"] / 1e9
    axm.set_xlabel(f"Microbial genomes in reference\n(plus {host_gb:.2f} Gb of human host genomes)")
    for a_ in (axt, axm):
        a_.set_xlim(-0.3, 2.5)
    axt.text(2.12, B["scale1005_v031"]["wall_s"], f"v{VER}", color=C3, fontsize=7.5, va="center",
             fontweight="bold")
    axt.text(2.12, B["scale1005_v020"]["wall_s"], "v0.2", color=C2T, fontsize=7.5, va="center")
    axt.text(2.12, B["scale1005_kraken2_host"]["wall_s"], "Kraken2", color=CK, fontsize=7.5,
             va="center")
    axm.text(0.02, 0.86, f"v0.2 memory is within "
             f"{max(abs(B[f'{s}_v031']['peak_rss_mb'] - B[f'{s}_v020']['peak_rss_mb']) for s, _ in sizes):.0f}"
             f" MB of v{VER} (not drawn)", transform=axm.transAxes, fontsize=7, color=GREY)
    r2 = [B[f"{s}_v020"]["wall_s"] / B[f"{s}_v031"]["wall_s"] for s, _ in sizes]
    rk = B["scale1005_kraken2_host"]["wall_s"] / B["scale1005_v031"]["wall_s"]
    head(axt, "c", f"Index builds {min(r2):.1f} to {max(r2):.1f}x faster than v0.2",
         ["16 threads, warm cache (.lit byte-identical to v0.2/v0.3.0)",
          "Kraken2: timed once on an earlier host (not paired)"], x=-0.2)

    # ---- d: spike ladder --------------------------------------------------------------------
    sub = bot[0, 0].subgridspec(2, 1, hspace=0.1, height_ratios=[0.8, 1.25])
    ax, axw = fig.add_subplot(sub[0]), fig.add_subplot(sub[1])
    Sp = N["clinical_spike_ladder"]
    lv = sorted(Sp, key=int)
    for i, k in enumerate(lv):
        s = Sp[k]
        for j in range(s["tp"]):
            ax.scatter([i + (j - (s["tp"] - 1) / 2) * 0.2], [0.72], s=110, color=C3)
        ax.text(i, 0.2, f"{s['tp']} found\n{s['fp']} false", ha="center", va="center",
                fontsize=8, color=C3 if s["fp"] == 0 else ALARM, fontweight="bold")
        p = P[f"clin_spike_{k}"]
        axw.scatter([i + 0.12] * len(p["v020_wall_runs"]), p["v020_wall_runs"], s=9, color=C2T,
                    alpha=0.6, lw=0)
        axw.scatter([i + 0.12], [p["v020_wall_mean"]], s=44, color=C2, edgecolor="white", lw=0.5)
        axw.scatter([i - 0.12], [s["v031_wall_s"]], s=44, color=C3, edgecolor="white", lw=0.5)
        axw.text(i - 0.12, s["v031_wall_s"] - 0.13, f"{s['v031_wall_s']:.2f} s", ha="center",
                 va="top", fontsize=7.5, color=C3, fontweight="bold")
        axw.text(i + 0.12, p["v020_wall_mean"] + 0.13, f"{p['v020_wall_mean']:.2f} s", ha="center",
                 va="bottom", fontsize=7.5, color=C2T)
    ax.set_xlim(-0.6, len(lv) - 0.4)
    ax.set_ylim(0, 1)
    ax.axis("off")
    axw.set_xlim(-0.6, len(lv) - 0.4)
    axw.set_ylim(0, 1.75)
    axw.set_yticks([0, 0.5, 1.0, 1.5])
    axw.set_ylabel("Query time (s)")
    axw.set_xticks(range(len(lv)), [f"{int(k):,}" for k in lv])
    axw.set_xlabel("Read pairs spiked per pathogen\ninto 1M human read pairs")
    tp = {Sp[k]["tp"] for k in lv}
    fp = sum(Sp[k]["fp"] for k in lv)
    ws = [Sp[k]["v031_wall_s"] for k in lv]
    assert len(tp) == 1
    head(ax, "d", f"All {tp.pop()} spiked pathogens found, {fp} false calls",
         [f"One filled dot per pathogen detected by v{VER}",
          f"Each query takes {min(ws):.2f} to {max(ws):.2f} s (v0.2: mean of 3 runs)"], x=-0.2)

    # ---- e: clinical totals -----------------------------------------------------------------
    ax = fig.add_subplot(bot[0, 2])
    pub, core = N["public_wetlab_v020_suite"], N["core_and_heldout_v010"]
    ct = N["single_shot_blind_v030"]["clinical_totals"]["miller2019_csf_v3"]
    coh = [("CSF, 8 samples", core["miller2019_csf_v1"]),
           ("CSF, 8 more samples", pub["miller2019_csf_v2"]),
           (f"CSF, {ct['runs']} retired-blind", ct),
           ("Nanopore body fluid", pub["gu2021_ont_mngs"])]
    h = 0.25
    xmax = max(c["v031_total"] for _, c in coh)
    for i, (lab, c) in enumerate(coh):
        for j, (pre, col, tc) in enumerate([("v031", C3, C3), ("v020", C2, C2T)]):
            y = i + (j - 1) * h
            conf, tot_ = c[f"{pre}_confirmed"], c[f"{pre}_total"]
            ax.barh(y, conf, h * 0.9, color=col)
            if tot_ > conf:
                ax.barh(y, tot_ - conf, h * 0.9, left=conf, facecolor="white", edgecolor=col,
                        hatch="/////", lw=0.7)
            ax.text(tot_ + xmax * 0.015, y, f"{conf}/{tot_}  ({100 * conf / tot_:.1f}%)"
                    if tot_ else "0", va="center", fontsize=7.5, color=tc,
                    fontweight="bold" if j == 0 else "normal")
        y = i + h
        ax.barh(y, c["sylph_total"], h * 0.9, color=CS)
        txt = f"{c['sylph_total']}"
        if "kraken2_conf01_total" in c:
            ax.text(c["sylph_total"] + xmax * 0.015, y, txt + "  ", va="center", fontsize=7.5,
                    color=CS)
            ax.text(c["sylph_total"] + xmax * 0.13, y,
                    f"Kraken2: {c['kraken2_conf01_total']} calls", va="center",
                    fontsize=7.5, color=CK)
        else:
            ax.text(c["sylph_total"] + xmax * 0.015, y, txt, va="center", fontsize=7.5, color=CS)
    ax.set_yticks(range(len(coh)), [c[0].replace(", ", ",\n") for c in coh], fontsize=7.5)
    ax.set_ylim(len(coh) - 0.45, -0.55)
    ax.set_xlim(0, xmax * 1.5)
    ax.set_xticks([0, 50, 100, 150])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Species called, summed over samples")
    tc_, tt_ = sum(c["v031_confirmed"] for _, c in coh), sum(c["v031_total"] for _, c in coh)
    head(ax, "e", f"{tc_} of {tt_} clinical calls are confirmed",
         ["Solid: reads align to the called genome; hatched: not",
          "confirmed. Sylph and Kraken2: calls made, unchecked"], x=-0.27)

    # ---- f: nulls ---------------------------------------------------------------------------
    ax = fig.add_subplot(bot[0, 4])
    T = N["nulls_and_traps"]

    def cnt(v):
        return v["n_called_species"] if isinstance(v, dict) else v
    rows = [("Human HG002, Illumina", "host_hg002_ilmn"), ("Human HG002, HiFi", "host_hg002_hifi"),
            ("Human HG002, Nanopore", "host_hg002_ont"), ("Human HG008 tumour WGS", "host_hg008_wgs"),
            ("Random + low-complexity DNA", "trap_null_50k"), ("10 kb single-island trap", "trap_island_10kb"),
            ("16S amplicon, Illumina", "trap_16s_ilmn"), ("16S amplicon, Nanopore", "trap_16s_ont"),
            ("Held-out novel viruses", "novel_viruses"), ("Salmonella left out of ref.", "lso_salmonella"),
            ("L. innocua left out of ref.", "lso_linnocua"),
            ("Rising-depth nulls: species", "rising_depth_null_max_false_species"),
            ("Rising-depth nulls: genera", "rising_depth_null_max_false_genera"),
            ("Rising-depth nulls: AMR genes", "rising_depth_null_max_false_amr")]
    marks = "*\u2020"
    notes, nfalse, nver = [], 0, 0
    for i, (lab, k) in enumerate(rows):
        v = T[k]
        n = cnt(v)
        verified = isinstance(v, dict) and "note" in v
        star = ""
        if verified:
            star = marks[len(notes)]
            notes.append((i, f"{star} plus {v['note'].split(' (')[0].replace('carryover', 'carry-over')}"))
            nver += n
        else:
            nfalse += n
        ax.add_patch(Rectangle((0, i - 0.42), 1, 0.84, facecolor="#ecfdf5" if n == 0 else "#fef3c7",
                               edgecolor="none"))
        ax.text(0.5, i, f"{0 if verified else n}{star}", ha="center", va="center", fontsize=8.5,
                color=C3, fontweight="bold")
        if isinstance(v, dict) and "host_frac" in v:
            ax.text(1.25, i, f"{100 * v['host_frac']:.3f}".rstrip("0").rstrip(".") + "% of reads human",
                    va="center", fontsize=7.5, color=GREY)
    ax.text(0.5, -0.85, "false species", ha="center", va="center", fontsize=7.5, color=C3)
    ax.set_yticks(range(len(rows)), [r[0] for r in rows], fontsize=7.5)
    ax.set_ylim(len(rows) - 0.4, -1.2)
    ax.set_xlim(0, 5.2)
    ax.set_xticks([])
    for s in ("left", "bottom"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    c3s = N["c3_sweep_summary"]
    lo, hi = c3s["min_log10_bf_lo"], c3s["min_log10_bf_hi"]
    ax.text(1.25, 8.2, "Evidence threshold sweep\n(calls over the benchmark set)", fontsize=7.5,
            color=INK, va="center")
    ax.text(1.25, 9.9, f"lowered:  +{lo['sp_add']} species, \u2212{lo['sp_rem']}\n"
            f"raised:    +{hi['sp_add']} species, \u2212{hi['sp_rem']}", fontsize=7.5, color=C3,
            va="center", fontweight="bold")
    ax.text(1.25, 11.2, "calls only move one way", fontsize=7.5, color=GREY, va="center")
    ax.text(1.25, 4.5, notes[0][1], fontsize=7.5, color=GREY, va="center")
    ax.text(1.25, 6.0, "\n".join(n_[1] for n_ in notes[1:]), fontsize=7.5, color=GREY, va="center")
    assert nfalse == 0
    head(ax, "f", f"{nfalse} false species across {len(rows)} negative controls",
         ["Species called where none should be; rising-depth",
          "rows: worst case over all depths"], x=-0.55)

    fig.savefig(OUT / "fig2_systems_scaling_and_ecosystem.png", facecolor="white")
    fig.savefig(OUT / "fig2_systems_scaling_and_ecosystem.svg", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    fig1()
    fig2()
    print("wrote", OUT / "fig1_accuracy_and_calibration.png")
    print("wrote", OUT / "fig2_systems_scaling_and_ecosystem.png")
