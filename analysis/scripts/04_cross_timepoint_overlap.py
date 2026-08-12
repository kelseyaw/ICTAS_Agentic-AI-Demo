"""
Step 4 - Cross-timepoint comparison of significant DEGs (7 / 14 / 60 DPI).

Performed separately for upregulated and downregulated gene sets (a gene
significant in opposite directions at two timepoints is NOT counted as
"shared" for either direction-specific set; this is flagged separately as a
QC note, since it is biologically meaningful - a sign-flip across time).

Outputs:
    results/overlap/{direction}_region_membership.csv   (long format)
    results/overlap/{direction}_region_counts.csv        (7-region summary)
    results/overlap/direction_flip_genes.csv             (QC note)
    figures/overlap/upset_{direction}.png / .pdf
    figures/overlap/venn_{direction}.png / .pdf
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib_venn import venn3

from config import TIMEPOINTS, TIMEPOINT_LABELS, RESULTS_DIR, FIGURES_DIR, COLOR_UP, COLOR_DOWN


def load_sig(tp):
    df = pd.read_csv(RESULTS_DIR / "filtered_DEGs" / f"{tp}_DEGs_significant.csv")
    return df


def gene_sets_for_direction(direction_label):
    sets = {}
    for tp in TIMEPOINTS:
        df = load_sig(tp)
        sets[tp] = set(df.loc[df["significance"] == direction_label, "Gene"])
    return sets


def region_breakdown(sets: dict):
    """7 standard 3-set-Venn regions, returned as {region_name: set_of_genes}."""
    a, b, c = sets[TIMEPOINTS[0]], sets[TIMEPOINTS[1]], sets[TIMEPOINTS[2]]
    t1, t2, t3 = TIMEPOINTS
    regions = {
        "all_three": a & b & c,
        f"{t1}_and_{t2}_not_{t3}": (a & b) - c,
        f"{t1}_and_{t3}_not_{t2}": (a & c) - b,
        f"{t2}_and_{t3}_not_{t1}": (b & c) - a,
        f"unique_{t1}": a - b - c,
        f"unique_{t2}": b - a - c,
        f"unique_{t3}": c - a - b,
    }
    return regions


def save_region_outputs(direction, regions, out_dir):
    rows = []
    for region, genes in regions.items():
        for g in sorted(genes):
            rows.append({"region": region, "gene": g})
    membership_df = pd.DataFrame(rows)
    membership_path = out_dir / f"{direction}_region_membership.csv"
    membership_df.to_csv(membership_path, index=False)

    counts_df = pd.DataFrame(
        [{"region": r, "n_genes": len(g), "genes": ";".join(sorted(g))} for r, g in regions.items()]
    )
    counts_path = out_dir / f"{direction}_region_counts.csv"
    counts_df.to_csv(counts_path, index=False)
    print(f"{direction}: " + ", ".join(f"{r}={len(g)}" for r, g in regions.items()))
    return membership_df, counts_df


def plot_upset(direction, sets, color, out_dir):
    """
    Hand-rolled UpSet-style plot (dot matrix + intersection-size bar chart).

    The `upsetplot` package (v0.9.0, the latest available) raises a
    TypeError from inside its own rendering code on this environment's
    matplotlib/numpy versions, reproducible even on a minimal 3-set toy
    example independent of this script's code. Rather than pin a fragile,
    hard-to-reproduce combination of library versions, this implements the
    same visualization directly with matplotlib. With only 3 sets per
    direction (2^3 - 1 = 7 non-empty intersections), this is fully
    equivalent in content to the standard UpSet plot.
    """
    t1, t2, t3 = TIMEPOINTS
    a, b, c = sets[t1], sets[t2], sets[t3]

    combos = [
        ((1, 0, 0), a - b - c),
        ((0, 1, 0), b - a - c),
        ((0, 0, 1), c - a - b),
        ((1, 1, 0), (a & b) - c),
        ((1, 0, 1), (a & c) - b),
        ((0, 1, 1), (b & c) - a),
        ((1, 1, 1), a & b & c),
    ]
    combos = [(mask, genes) for mask, genes in combos if len(genes) > 0]
    combos.sort(key=lambda x: len(x[1]), reverse=True)

    n = len(combos)
    set_labels = [TIMEPOINT_LABELS[t1], TIMEPOINT_LABELS[t2], TIMEPOINT_LABELS[t3]]

    fig = plt.figure(figsize=(1.1 * max(n, 1) + 2.2, 5.0), dpi=300)
    gs = fig.add_gridspec(2, 1, height_ratios=[2.2, 1], hspace=0.05)
    ax_bar = fig.add_subplot(gs[0])
    ax_dot = fig.add_subplot(gs[1], sharex=ax_bar)

    sizes = [len(g) for _, g in combos]
    xs = range(n)
    ax_bar.bar(xs, sizes, color=color, width=0.6)
    for x, s in zip(xs, sizes):
        ax_bar.text(x, s, str(s), ha="center", va="bottom", fontsize=8)
    ax_bar.set_ylabel("Intersection size (n genes)", fontsize=9)
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.tick_params(labelbottom=False, bottom=False)
    ax_bar.set_title(
        f"{direction.capitalize()} DEGs across timepoints (padj<=0.05, |log2FC|>=0.263)",
        fontsize=10,
    )

    for x, (mask, _) in enumerate(combos):
        for y, present in enumerate(mask):
            ax_dot.scatter(
                x, y, s=90,
                color=color if present else "#DDDDDD",
                zorder=3,
            )
        on_ys = [y for y, present in enumerate(mask) if present]
        if len(on_ys) > 1:
            ax_dot.plot([x, x], [min(on_ys), max(on_ys)], color=color, linewidth=1.8, zorder=2)

    ax_dot.set_yticks(range(3))
    ax_dot.set_yticklabels(set_labels, fontsize=9)
    ax_dot.set_xticks([])
    ax_dot.set_ylim(-0.7, 2.7)
    ax_dot.set_xlim(-0.6, n - 0.4)
    for spine in ax_dot.spines.values():
        spine.set_visible(False)

    fig.tight_layout()
    png_path = out_dir / f"upset_{direction}.png"
    pdf_path = out_dir / f"upset_{direction}.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Wrote {png_path} and {pdf_path}")


def plot_venn(direction, sets, color, out_dir):
    fig, ax = plt.subplots(figsize=(5.5, 5.0), dpi=300)
    labels = [TIMEPOINT_LABELS[tp] for tp in TIMEPOINTS]
    v = venn3(
        [sets[tp] for tp in TIMEPOINTS], set_labels=labels, ax=ax,
        set_colors=(color, color, color), alpha=0.55,
    )
    for patch in v.patches:
        if patch is not None:
            patch.set_edgecolor("white")
    ax.set_title(f"{direction.capitalize()} DEGs across timepoints", fontsize=11)
    png_path = out_dir / f"venn_{direction}.png"
    pdf_path = out_dir / f"venn_{direction}.pdf"
    fig.tight_layout()
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Wrote {png_path} and {pdf_path}")


def direction_flip_check(out_dir):
    """Genes significant in opposite directions at different timepoints."""
    per_tp = {}
    for tp in TIMEPOINTS:
        df = load_sig(tp)
        per_tp[tp] = dict(zip(df["Gene"], df["significance"]))

    all_genes = set()
    for tp in TIMEPOINTS:
        all_genes |= set(per_tp[tp].keys())

    rows = []
    for g in sorted(all_genes):
        calls = {tp: per_tp[tp].get(g) for tp in TIMEPOINTS}
        directions = {v for v in calls.values() if v is not None}
        if len(directions) > 1:
            row = {"gene": g}
            row.update({TIMEPOINT_LABELS[tp]: calls[tp] or "NS/not tested" for tp in TIMEPOINTS})
            rows.append(row)

    flip_df = pd.DataFrame(rows)
    path = out_dir / "direction_flip_genes.csv"
    flip_df.to_csv(path, index=False)
    print(f"Direction-flip genes (significant in opposite directions at different timepoints): {len(flip_df)}")
    print(f"Wrote {path}")
    return flip_df


def main():
    out_results = RESULTS_DIR / "overlap"
    out_figs = FIGURES_DIR / "overlap"
    out_results.mkdir(parents=True, exist_ok=True)
    out_figs.mkdir(parents=True, exist_ok=True)

    for direction, label, color in [("upregulated", "Upregulated", COLOR_UP), ("downregulated", "Downregulated", COLOR_DOWN)]:
        sets = gene_sets_for_direction(label)
        regions = region_breakdown(sets)
        save_region_outputs(direction, regions, out_results)
        plot_upset(direction, sets, color, out_figs)
        plot_venn(direction, sets, color, out_figs)

    direction_flip_check(out_results)


if __name__ == "__main__":
    main()
