"""Conjecture 290: the manuscript figures, drawn only from the frozen tables.

Figure 1   How many MC38-labelled studies carry each tumor (final assignment, frozen/final_assignments.tsv).
Figure 2   Share of covered published-mutation sites carrying the mutant allele, one study per count, for
           MC38-labelled and B16-F10-labelled studies (studies 1 to 160 per line, the controlled set). The dashed
           line is the registered 10% line: a study to its left lacks its line's published mutations.
Figure 4   A: MC38-labelled studies per deposit year assigned to the published MC38 and to the KRAS G12C tumor
           (the 240 studies with an eligible run). B: the KRAS G12C tumor's share of those two, per year.
Figure 3   One column per assigned study, one row per defining change, colored by the share of reads carrying it.
           Grey = fewer than 8 reads. Columns grouped by final assignment (frozen/final_assignments.tsv).
Figure S1  Figure 2 for every readable study: MC38 studies 1 to 240, B16-F10 studies 1 to 160.
Usage (from the vault root): make_figures.py <frozen/case-counts dir> <out dir>
"""
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

SURFACE, TEXT, TEXT2, GRID = "#ffffff", "#191919", "#666666", "#e4e4e4"
BLUE, ORANGE, MISSING = "#257de0", "#f47230", "#dcdcdc"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": TEXT, "axes.edgecolor": GRID,
                     "axes.labelcolor": TEXT2, "xtick.color": TEXT2, "ytick.color": TEXT2, "figure.facecolor": SURFACE,
                     "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE})


def clean(ax):
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)


def histogram(d: Path, files, path: Path, titles) -> None:
    frac = {"mc38": [], "b16f10": []}
    for name in files:
        for r in csv.DictReader(open(d / name)):
            if r["status"] == "ok":
                frac[r["line"]].append(int(r["mutant_sites"]) / int(r["assessable_sites"]))
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.8), sharey=True)
    top = max(max(len([f for f in frac[k] if f < 0.1]), 10) for k in frac) * 1.2
    for ax, letter, (line, title) in zip(axes, "AB", (("mc38", titles[0]), ("b16f10", titles[1]))):
        v = frac[line]
        bins = [0] * 10
        for f in v:
            bins[min(9, int(f * 10))] += 1
        ax.bar([i + 0.5 for i in range(10)], bins, width=0.86, color=BLUE, linewidth=0)
        for i, n in enumerate(bins):
            if n:
                ax.text(i + 0.5, n + top * 0.015, str(n), ha="center", va="bottom", fontsize=9, color=TEXT)
        ax.axvline(1, color=TEXT2, linewidth=1, linestyle=(0, (4, 3)))
        ax.text(1.15, top * 0.97, "registered 10% line", fontsize=8.5, color=TEXT2, va="top")
        ax.set_title("%s   %s, n = %d" % (letter, title, len(v)), loc="left", fontsize=10.5, color=TEXT)
        ax.set_xticks(range(0, 11))
        ax.set_xticklabels(["0%", "", "20%", "", "40%", "", "60%", "", "80%", "", "100%"])
        ax.set_xlim(0, 10)
        ax.set_xlabel("Covered published-mutation sites carrying the mutant allele\n(bins of 10 percentage points)")
        clean(ax)
    axes[0].set_ylabel("Studies")
    axes[0].set_ylim(0, top)
    fig.tight_layout(w_pad=2.5)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def summary(d: Path, out: Path) -> None:
    """Figure 1: how many MC38-labelled studies carry each tumor (final assignment)."""
    rows = list(csv.DictReader(open(d.parent / "final_assignments.tsv", encoding="utf-8"), delimiter="\t"))
    order = (("published MC38", "The published MC38", "Trp53 G242V, Ptpn11 G503V"),
             ("KRAS G12C tumor", "KRAS G12C tumor", "Kras G12C, Trp53 R245L"),
             ("KRAS G13R tumor", "KRAS G13R tumor", "Kras G13R"),
             ("CT26 (BALB/c colon tumor)", "CT26", "a BALB/c colon tumor"),
             ("APC Q186* tumor", "APC Q186* tumor", "Apc Q186*, Trp53 G263V"),
             ("Lewis lung carcinoma", "Lewis lung carcinoma", "a lung tumor"),
             ("B16-F10 melanoma", "B16-F10", "a melanoma"),
             ("a separate tumor with Trp53 R270C", "Tumor with Trp53 R270C", "not identified"))
    n = {k: sum(r["final_assignment"] == k for r in rows) for k, _, _ in order}
    total = sum(n.values())
    fig, ax = plt.subplots(figsize=(9.2, 4.3))
    ys = list(range(len(order)))[::-1]
    for y, (k, name, note) in zip(ys, order):
        ax.barh(y, n[k], height=0.62, color=BLUE if k == "published MC38" else ORANGE, linewidth=0)
        ax.text(n[k] + 2.5, y, "%d" % n[k], va="center", ha="left", fontsize=10.5, color=TEXT)
        ax.text(-3, y + 0.12, name, va="center", ha="right", fontsize=10, color=TEXT)
        ax.text(-3, y - 0.24, note, va="center", ha="right", fontsize=8, color=TEXT2)
    ax.set_yticks([])
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xlim(0, max(n.values()) * 1.1)
    ax.set_xlabel("Public studies labelled MC38")
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_title("What %d public studies labelled MC38 contain" % total, loc="left", fontsize=11.5, color=TEXT, x=-0.33)
    ax.text(0.98, 0.52, "Blue: the tumor published as MC38 in 2014\nOrange: a different tumor under the same name (%d studies)" % (total - n["published MC38"]),
            transform=ax.transAxes, ha="right", va="center", fontsize=9, color=TEXT2, linespacing=1.6)
    fig.subplots_adjust(left=0.27, right=0.97, top=0.9, bottom=0.14)
    fig.savefig(out / "figure1_what_mc38_studies_contain.png", dpi=200)
    plt.close(fig)
    print("figure 1 bars:", ", ".join("%s %d" % (name, n[k]) for k, name, _ in order), "| total", total, "| not assigned", len(rows) - total)


def figure2(d: Path, out: Path) -> None:
    years = list(range(2015, 2027))
    n = {"published MC38": dict.fromkeys(years, 0), "KRAS G12C tumor": dict.fromkeys(years, 0)}
    for r in csv.DictReader(open(d / "tumor_calls_240.csv")):
        y = int(r["deposited"][:4])
        if r["tumor"] in n and y in n[r["tumor"]]:
            n[r["tumor"]][y] += 1
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.4, 3.9), gridspec_kw={"width_ratios": [1.25, 1]})
    for name, color, dy in (("published MC38", BLUE, -1.6), ("KRAS G12C tumor", ORANGE, 1.6)):
        v = [n[name][y] for y in years]
        ax.plot(years, v, color=color, linewidth=2, marker="o", markersize=5.5, markeredgecolor=SURFACE, markeredgewidth=1.5)
        label = "Published MC38" if name == "published MC38" else "KRAS G12C tumor"
        ax.text(years[-1] + 0.25, v[-1] + dy, "%s  %d" % (label, v[-1]), va="center", ha="left", fontsize=9.5, color=TEXT)
    ax.set_xlim(2014.6, 2031.4)
    ax.set_xticks(years[1::2])
    ax.set_ylim(0, max(max(v.values()) for v in n.values()) + 4)
    ax.set_ylabel("MC38-labelled studies deposited")
    ax.set_xlabel("Year of deposit (2026 to 21 December)")
    ax.set_title("A  Studies per year", loc="left", fontsize=10.5, color=TEXT)
    clean(ax)
    ys = [y for y in years if y >= 2019]
    both = [n["KRAS G12C tumor"][y] + n["published MC38"][y] for y in ys]
    share = [100.0 * n["KRAS G12C tumor"][y] / b for y, b in zip(ys, both)]
    bx.bar(ys, share, width=0.7, color=ORANGE, linewidth=0)
    for y, s, b in zip(ys, share, both):
        bx.text(y, s + 1.5, "%d/%d" % (n["KRAS G12C tumor"][y], b), ha="center", va="bottom", fontsize=8.5, color=TEXT)
    bx.set_ylim(0, 70)
    bx.set_yticks([0, 20, 40, 60])
    bx.set_yticklabels(["0%", "20%", "40%", "60%"])
    bx.set_xticks(ys)
    bx.set_xlabel("Year of deposit")
    bx.set_ylabel("KRAS G12C tumor, share of the two")
    bx.set_title("B   Share that is the KRAS G12C tumor", loc="left", fontsize=10.5, color=TEXT)
    clean(bx)
    fig.tight_layout(w_pad=2.0)
    fig.savefig(out / "figure4_tumor_by_deposit_year.png", dpi=200)
    plt.close(fig)


def figure3(d: Path, out: Path) -> None:
    final = {r["study"]: r["final_assignment"] for r in csv.DictReader(open(d.parent / "final_assignments.tsv", encoding="utf-8"), delimiter="\t")}
    hap = {}
    for r in csv.DictReader(open(d.parent / "kras_haplotypes_mc38.tsv", encoding="utf-8"), delimiter="\t"):
        hap.setdefault(r["study"], r)
    marks = [("Trp53 G242V", "Trp53:725:T"), ("Ptpn11 G503V", "Ptpn11:1520:T"), ("Trp53 R245L", "Trp53:734:T"), ("Kras G12C", "G12C"),
             ("Kras G13R", "G13R"), ("Trp53 G263V", "Trp53:788:T"), ("Apc Q186*", "Apc:556:T"), ("Kras V8M + G12D", "V8M+G12D")]
    groups = [("Published MC38", ["published MC38"], 0), ("KRAS G12C tumor", ["KRAS G12C tumor"], 2), ("KRAS\nG13R", ["KRAS G13R tumor"], 4),
              ("Trp53 G263V\nApc Q186*", ["APC Q186* tumor"], 5), ("CT26", ["CT26 (BALB/c colon tumor)"], 7),
              ("Other\nnamed", ["Lewis lung carcinoma", "B16-F10 melanoma", "a separate tumor with Trp53 R270C"], None)]
    cols = {g: [] for g, _, _ in groups}
    for name in ("tumor_calls_240.csv", "tumor_calls_rest.csv"):
        for r in csv.DictReader(open(d / name)):
            g = next((g for g, members, _ in groups if final.get(r["study"]) in members), None)
            if g is None:
                continue
            v = []
            for _, key in marks:
                if ":" in key:
                    m, t = (int(x) for x in r[key + " mutant/reads"].split("/"))
                else:
                    h = hap.get(r["study"])
                    m, t = (int(h[key]), int(h["window_reads"])) if h else (0, 0)
                v.append(m / t if t >= 8 else None)
            cols[g].append(v)
    for g, _, k in groups:
        if k is not None:
            cols[g].sort(key=lambda v: -(v[k] or 0))
    cmap = LinearSegmentedColormap.from_list("seq", ["#eef4fc", "#9cc3f0", BLUE, "#0b3d82"])
    cmap.set_bad(MISSING)
    widths = [max(len(cols[g]), 22) for g, _, _ in groups]
    fig, axes = plt.subplots(1, len(groups), figsize=(11.6, 3.8), gridspec_kw={"width_ratios": widths, "wspace": 0.06})
    for ax, (g, _, _) in zip(axes, groups):
        a = np.array([[np.nan if x is None else x for x in v] for v in cols[g]], dtype=float).T
        im = ax.imshow(np.ma.masked_invalid(a), aspect="auto", cmap=cmap, vmin=0, vmax=1, interpolation="nearest")
        ax.set_xticks([])
        ax.set_yticks(range(len(marks)))
        ax.set_yticklabels([m for m, _ in marks] if ax is axes[0] else [])
        ax.tick_params(length=0)
        for side in ax.spines.values():
            side.set_visible(False)
        ax.set_title("%s\nn = %d" % (g, len(cols[g])), fontsize=8, color=TEXT, pad=6)
        for y in range(1, len(marks)):
            ax.axhline(y - 0.5, color=SURFACE, linewidth=2)
    cb = fig.colorbar(im, ax=list(axes), fraction=0.018, pad=0.015)
    cb.set_ticks([0, 0.5, 1])
    cb.set_ticklabels(["0%", "50%", "100%"])
    cb.set_label("reads carrying the change", fontsize=8.5)
    cb.outline.set_visible(False)
    fig.text(0.125, 0.02, "One column per study. Grey: fewer than 8 reads at that position.", fontsize=8.5, color=TEXT2)
    fig.savefig(out / "figure3_defining_changes_per_study.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("figure 3 columns:", ", ".join("%s %d" % (g.replace("\n", " "), len(cols[g])) for g, _, _ in groups))


if __name__ == "__main__":
    d, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    histogram(d, ("studies_first80_fulldepth.csv", "studies_81_160.csv"), out / "figure2_mutant_fraction_per_study.png",
              ("Studies labelled MC38", "Studies labelled B16-F10 (control)"))
    histogram(d, ("studies_first80_fulldepth.csv", "studies_81_160.csv", "studies_161_240.csv"), out / "figureS1_all_readable_studies.png",
              ("All readable MC38 studies", "All readable B16-F10 studies"))
    summary(d, out)
    figure2(d, out)
    figure3(d, out)
    print("figures written to", out)
