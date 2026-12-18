#!/usr/bin/env python3
"""
Codon usage analysis: trnG-UCC and trnG-UCC-aadA vs WT (61 sense codons) - volcano plots only

Input : CSV, first column = codon (extracted_codon), remaining columns = fraction per replicate
        (WT-1..3, trnG-UCC-1..3, trnG-UCC-aadA-1..3), each column sums to 1.

Output (in OUTDIR):
    codon_stats_all.csv            statistics for all 61 codons x 2 comparisons
    codon_stats_significant.csv    significant codons only
    volcano_vs_WT.png/.svg         volcano plots (log2FC vs -log10 adjusted P), Arg codons labelled

Significance = BH-adjusted P (FDR) < FDR_CUTOFF  AND  fold-change threshold (see FC_MODE).
All circles share one size and thin outline: grey outline = not significant, black outline =
significant. Arg codons are filled with colour (grey outline if n.s., black if significant). No stars are used (the y axis already shows the adjusted P value).

Usage:
    python codon_analysis_volcano.py -i c1_overall_fraction.csv -o codon_results

Requires: pandas, numpy, scipy, matplotlib
"""
import argparse
import os

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

# ----------------------------------------------------------------------------
# Settings you may want to change
# ----------------------------------------------------------------------------
CONTROL = "WT"
MUTANTS = ["trnG-UCC", "trnG-UCC-aadA"]      # compared against CONTROL
GENOTYPES = [CONTROL] + MUTANTS

FDR_CUTOFF = 0.05          # Benjamini-Hochberg adjusted p-value cutoff

# Fold-change threshold, applied in addition to FDR:
#   "percentile": log2FC must be <= the lower or >= the upper percentile of the log2FC
#                 distribution of all 61 codons (computed separately for each comparison)
#   "fixed"     : |log2FC| >= FIXED_LOG2FC   (1.0 = 2-fold, 0.585 = 1.5-fold)
#   "none"      : FDR only
FC_MODE = "fixed"
FC_PERCENTILES = (10, 90)
FIXED_LOG2FC = 1.0       # log2(2) -> 2-fold change in either direction

LABEL_AA = ("Arg",)      # codons of these amino acids are always labelled (plus all significant codons)
LABEL_MUTANTS = ("trnG-UCC",)   # labels only in the volcano plot(s) of these comparisons

COL_ARG = "#E4572E"        # fill colour of Arg codons

# ----------------------------------------------------------------------------
# Fonts: Arial (falls back to Liberation Sans / DejaVu Sans if Arial is missing)
# Math text (log$_2$, italic P) uses the same sans font.
# ----------------------------------------------------------------------------
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "sans",
    "mathtext.it": "sans:italic",
    "mathtext.bf": "sans:bold",
    "svg.fonttype": "none",      # keep text as text in SVG (editable in Illustrator/Inkscape)
    "pdf.fonttype": 42,
    "font.size": 10,
    "axes.linewidth": 1.0,
    "xtick.major.width": 1.0,
    "ytick.major.width": 1.0,
})

# ----------------------------------------------------------------------------
# Standard genetic code
# ----------------------------------------------------------------------------
_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON2AA = {a + b + c: _AA[16 * i + 4 * j + k]
            for i, a in enumerate(_B) for j, b in enumerate(_B) for k, c in enumerate(_B)}
AA3 = {"R": "Arg", "G": "Gly", "S": "Ser", "L": "Leu", "A": "Ala", "V": "Val", "P": "Pro",
       "T": "Thr", "I": "Ile", "M": "Met", "F": "Phe", "Y": "Tyr", "W": "Trp", "C": "Cys",
       "H": "His", "Q": "Gln", "N": "Asn", "K": "Lys", "D": "Asp", "E": "Glu", "*": "Stop"}


def bh_fdr(p):
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    return out


def U(codon):
    return codon.replace("T", "U")


def save(fig, outbase):
    for ext in ("png", "svg"):
        fig.savefig(f"{outbase}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------------------
# 1. Load data + statistics
# ----------------------------------------------------------------------------
def load(path):
    df = pd.read_csv(path).set_index("extracted_codon")
    df = df * 100.0  # fraction -> percent
    df.index = df.index.str.upper().str.replace("U", "T")
    unknown = [c for c in df.index if c not in CODON2AA]
    if unknown:
        raise ValueError(f"Unrecognised codons: {unknown}")
    cols = {g: [c for c in df.columns if c.rsplit("-", 1)[0] == g] for g in GENOTYPES}
    for g, c in cols.items():
        if len(c) < 2:
            raise ValueError(f"Need >=2 replicates for {g}, found {c}")
    return df, cols


def fc_thresholds(log2fc):
    """(lower, upper) log2FC thresholds according to FC_MODE."""
    if FC_MODE == "percentile":
        lo, hi = np.percentile(log2fc, FC_PERCENTILES)
        return min(lo, 0.0), max(hi, 0.0)
    if FC_MODE == "fixed":
        return -FIXED_LOG2FC, FIXED_LOG2FC
    return 0.0, 0.0


def run_stats(df, cols):
    rows = []
    for mut in MUTANTS:
        wt = df[cols[CONTROL]]
        mu = df[cols[mut]]
        t, p = stats.ttest_ind(mu.values, wt.values, axis=1, equal_var=False)  # Welch t-test
        p = np.nan_to_num(p, nan=1.0)
        res = pd.DataFrame({
            "codon": df.index,
            "aa": [AA3[CODON2AA[c]] for c in df.index],
            "comparison": f"{mut} vs {CONTROL}",
            "mutant": mut,
            "WT_mean_%": wt.mean(axis=1).values,
            "mut_mean_%": mu.mean(axis=1).values,
            "WT_sd_%": wt.std(axis=1, ddof=1).values,
            "mut_sd_%": mu.std(axis=1, ddof=1).values,
            "diff_%": (mu.mean(axis=1) - wt.mean(axis=1)).values,
            "log2FC": np.log2(mu.mean(axis=1) / wt.mean(axis=1)).values,
            "t": t,
            "p_value": p,
        })
        res["FDR"] = bh_fdr(res["p_value"].values)        # correction across the 61 codons
        lo, hi = fc_thresholds(res["log2FC"].values)
        res["fc_lo"], res["fc_hi"] = lo, hi
        res["pass_FDR"] = res["FDR"] < FDR_CUTOFF
        res["pass_FC"] = (res["log2FC"] <= lo) | (res["log2FC"] >= hi) if FC_MODE != "none" else True
        res["significant"] = res["pass_FDR"] & res["pass_FC"]
        res["direction"] = np.where(res["significant"], np.where(res["log2FC"] > 0, "up", "down"), "ns")
        rows.append(res)
    return pd.concat(rows, ignore_index=True)


# ----------------------------------------------------------------------------
# 2. Volcano plots
# ----------------------------------------------------------------------------
def _flags(d):
    d = d.copy()
    d["isArg"] = d["aa"] == "Arg"
    return d


def _criteria():
    """Text describing the significance criteria."""
    if FC_MODE == "percentile":
        fc = f" and log2FC beyond the {FC_PERCENTILES[0]}th/{FC_PERCENTILES[1]}th percentile of all codons"
    elif FC_MODE == "fixed":
        fc = f" and |log2FC| >= {FIXED_LOG2FC:g}"
    else:
        fc = ""
    return f"adjusted $\\mathit{{P}}$ < {FDR_CUTOFF}{fc}"


def _footnote(fig, y=0.005):
    fig.text(0.5, y, f"Sig. = {_criteria()} (Welch t-test, BH-adjusted over 61 codons).",
             ha="center", fontsize=8, color="#555555")


def _draw_points(ax, d, xcol, ycol):
    """All circles: same size and thin outline (lw 1).
    Outline: grey = not significant, black = significant.
    Fill: none for other codons, Arg colour for all Arg codons."""
    LW, S = 1.0, 60
    groups = [
        (~d.isArg & ~d.significant, "none",   "#8C8C8C", "Not significant"),
        (~d.isArg &  d.significant, "none",   "black",   "Significant"),
        ( d.isArg & ~d.significant, COL_ARG,  "#8C8C8C", "Arg codon, not significant"),
        ( d.isArg &  d.significant, COL_ARG,  "black",   "Arg codon, significant"),
    ]
    for mask, fill, edge, name in groups:
        g = d[mask]
        ax.scatter(g[xcol], g[ycol], s=S, facecolor=fill, edgecolor=edge, lw=LW,
                   zorder=4 if fill != "none" else 3, label=name)


def _place_labels(ax, rows, all_xy, xcol, ycol, obstacles=(), marker_s=60):
    """Write codon names next to their points without overlaps and join each name to its
    point with a thin grey leader line.  Self-contained (no adjustText needed): for every
    label, candidate positions on rings around the point are tried (nearest first) and the
    one that overlaps no other label, point or obstacle (legend) is taken."""
    fig = ax.figure
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    dpi = fig.dpi
    rad = (marker_s ** 0.5 / 2 + 1.0) * dpi / 72            # marker radius in pixels
    pts = ax.transData.transform(np.asarray(all_xy, dtype=float))
    axbox = ax.get_window_extent(rend)
    placed = [o.get_window_extent(rend) if hasattr(o, "get_window_extent") else o for o in obstacles]

    def overlap(b1, b2, pad=2):
        w = min(b1.x1, b2.x1) - max(b1.x0, b2.x0) + pad
        h = min(b1.y1, b2.y1) - max(b1.y0, b2.y0) + pad
        return max(w, 0) * max(h, 0) if (w > 0 and h > 0) else 0.0

    items = []
    for _, r in rows.iterrows():
        xy = ax.transData.transform((r[xcol], r[ycol]))
        t = ax.text(0, 0, U(r.codon), fontsize=9.5, color="black", ha="center", va="center")
        bb = t.get_window_extent(rend)
        t.remove()
        dens = np.sum(np.hypot(*(pts - xy).T) < 45)           # crowded points are placed first
        items.append((dens, r, xy, bb.width, bb.height))
    items.sort(key=lambda i: -i[0])

    radii = [rad + 18 + 14 * k for k in range(14)]
    angles = np.deg2rad(np.arange(0, 360, 15))
    for _, r, xy, w, h in items:
        best = None
        for ring, R in enumerate(radii):
            for ang in angles:
                cx, cy = xy[0] + R * np.cos(ang), xy[1] + R * np.sin(ang)
                box = mpl.transforms.Bbox.from_extents(cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2)
                cost = 0.0
                cost += 1000 * sum(overlap(box, p) > 0 for p in placed)          # other labels / legend
                pb = [mpl.transforms.Bbox.from_extents(q[0] - rad, q[1] - rad, q[0] + rad, q[1] + rad)
                      for q in pts]
                cost += 300 * sum(overlap(box, b_) > 0 for b_ in pb)             # data points
                if box.x0 < axbox.x0 or box.x1 > axbox.x1 or box.y0 < axbox.y0 or box.y1 > axbox.y1:
                    cost += 5000                                                  # outside axes
                cost += R                                                         # stay close
                if best is None or cost < best[0]:
                    best = (cost, cx, cy, R, box)
            if best[0] < radii[ring] + 1:        # nothing in the way at this ring: stop searching
                break
        _, cx, cy, R, box = best
        placed.append(box)
        dx, dy = (cx - xy[0]) * 72 / dpi, (cy - xy[1]) * 72 / dpi
        ax.annotate(U(r.codon), xy=(r[xcol], r[ycol]), xytext=(dx, dy), textcoords="offset points",
                    ha="center", va="center", fontsize=9.5, color="black", zorder=6,
                    arrowprops=dict(arrowstyle="-", color="#666666", lw=0.7,
                                    shrinkA=0, shrinkB=rad * 72 / dpi, relpos=(0.5, 0.5)))


def volcano_plots(res, outbase):
    n = len(MUTANTS)
    fig, axes = plt.subplots(1, n, figsize=(4.9 * n, 4.9), sharex=True, sharey=True, squeeze=False)
    axes = axes[0]
    res = res.assign(nlq=-np.log10(res["FDR"].clip(lower=1e-300)))
    xmax = res["log2FC"].abs().max() * 1.12
    ymax = res["nlq"].max() * 1.15
    data = {}

    for ax, mut in zip(axes, MUTANTS):
        d = _flags(res[res.mutant == mut])
        data[mut] = d
        ax.axhline(-np.log10(FDR_CUTOFF), ls="--", lw=1.1, color="#BBBBBB", zorder=0)
        ax.axvline(0, lw=0.8, color="#DDDDDD", zorder=0)
        if FC_MODE != "none":
            for v in (d.fc_lo.iloc[0], d.fc_hi.iloc[0]):
                ax.axvline(v, ls="--", lw=1.1, color="#BBBBBB", zorder=0)
        _draw_points(ax, d, "log2FC", "nlq")
        ax.set_xlim(-xmax, xmax)
        ax.set_ylim(-0.03 * ymax, ymax)
        ax.set_title(f"{mut} vs {CONTROL}", fontsize=12)
        ax.set_xlabel(f"log$_2$ fold change vs {CONTROL}", fontsize=12)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0].set_ylabel("-log$_{10}$ adjusted $\\mathit{P}$", fontsize=12)
    h, l = axes[0].get_legend_handles_labels()
    leg = axes[0].legend(h, l, loc="upper left", frameon=False, fontsize=8.5, handletextpad=0.3)
    _footnote(fig)
    fig.tight_layout(rect=(0, 0.04, 1, 1))

    # codon labels (after the layout is final): all Arg codons + all significant codons
    for ax, mut in zip(axes, MUTANTS):
        if mut in LABEL_MUTANTS:
            d = data[mut]
            rows = d[d["aa"].isin(LABEL_AA) | d.significant]
            _place_labels(ax, rows, d[["log2FC", "nlq"]].values, "log2FC", "nlq",
                          obstacles=[leg] if ax is axes[0] else [])
    save(fig, outbase)


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-i", "--input", default="input/c1_overall_fraction.csv")
    ap.add_argument("-o", "--outdir", default="results")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    df, cols = load(a.input)
    print(f"{len(df)} codons; replicates: " + ", ".join(f"{g}={len(c)}" for g, c in cols.items()))

    # 1) statistics
    res = run_stats(df, cols)
    res.to_csv(os.path.join(a.outdir, "codon_stats_all.csv"), index=False)
    sig = res[res.significant].sort_values(["mutant", "FDR"])
    sig.to_csv(os.path.join(a.outdir, "codon_stats_significant.csv"), index=False)
    for mut in MUTANTS:
        r = res[res.mutant == mut]
        s = sig[sig.mutant == mut]
        print(f"\n{mut} vs {CONTROL}: FDR<{FDR_CUTOFF}: {int(r.pass_FDR.sum())}/{len(r)} codons; "
              f"+ FC filter ({FC_MODE}: log2FC <= {r.fc_lo.iloc[0]:.2f} or >= {r.fc_hi.iloc[0]:.2f}) "
              f"-> {len(s)} significant")
        if len(s):
            print(s[["codon", "aa", "WT_mean_%", "mut_mean_%", "log2FC", "FDR", "direction"]]
                  .to_string(index=False, float_format=lambda v: f"{v:.3g}"))

    # 2) volcano plots
    volcano_plots(res, os.path.join(a.outdir, "volcano_vs_WT"))
    print(f"\nDone. Output in: {os.path.abspath(a.outdir)}")


if __name__ == "__main__":
    main()
