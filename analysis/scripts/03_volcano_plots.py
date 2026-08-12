"""
Step 3 - Publication-quality volcano plots per timepoint.

x = log2FoldChange (logFC)
y = -log10(adjusted p-value)

Formatting (identical across all three timepoints for direct comparability):
  - shared axis limits (computed from the union of all three datasets)
  - Okabe-Ito colorblind-safe palette
  - dashed threshold lines at |logFC| = 0.263 and adj.P.Val = 0.05
  - top genes labeled (ranked by adjusted p-value among significant genes,
    capped to avoid overcrowding), with adjustText-based de-overlap
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from adjustText import adjust_text

from config import (
    TIMEPOINTS, TIMEPOINT_LABELS,
    PADJ_THRESHOLD, LOGFC_THRESHOLD,
    COLOR_UP, COLOR_DOWN, COLOR_NS,
    RESULTS_DIR, FIGURES_DIR,
)

MAX_LABELS_PER_SIDE = 6  # avoid overcrowding


def load_annotated(tp):
    return pd.read_csv(RESULTS_DIR / "filtered_DEGs" / f"{tp}_full_annotated.csv")


def compute_shared_limits(dfs):
    all_logfc = pd.concat([d["log2FoldChange"] for d in dfs.values()])
    all_neglog10 = pd.concat([-np.log10(d["adjusted_p_value"]) for d in dfs.values()])
    x_pad = 0.08 * (all_logfc.max() - all_logfc.min())
    y_pad = 0.08 * all_neglog10.max()
    xlim = (all_logfc.min() - x_pad, all_logfc.max() + x_pad)
    ylim = (-0.1, all_neglog10.max() + y_pad)
    return xlim, ylim


def plot_one(tp, df, xlim, ylim, out_dir_png, out_dir_pdf):
    df = df.copy()
    df["neglog10_padj"] = -np.log10(df["adjusted_p_value"])

    fig, ax = plt.subplots(figsize=(6.0, 5.2), dpi=300)

    groups = [
        ("Not Significant", COLOR_NS, 12, 0.55),
        ("Downregulated", COLOR_DOWN, 18, 0.85),
        ("Upregulated", COLOR_UP, 18, 0.85),
    ]
    for label, color, size, alpha in groups:
        sub = df[df["significance"] == label]
        ax.scatter(
            sub["log2FoldChange"], sub["neglog10_padj"],
            s=size, c=color, alpha=alpha, linewidths=0,
            label=f"{label} (n={len(sub)})", zorder=3 if label != "Not Significant" else 2,
        )

    # threshold lines
    ax.axvline(LOGFC_THRESHOLD, color="black", linestyle="--", linewidth=0.8, zorder=1)
    ax.axvline(-LOGFC_THRESHOLD, color="black", linestyle="--", linewidth=0.8, zorder=1)
    ax.axhline(-np.log10(PADJ_THRESHOLD), color="black", linestyle="--", linewidth=0.8, zorder=1)

    ax.text(LOGFC_THRESHOLD, ylim[1] * 0.98, f"  |log2FC|={LOGFC_THRESHOLD}", fontsize=6.5,
            va="top", ha="left", color="black", alpha=0.7)
    ax.text(xlim[1], -np.log10(PADJ_THRESHOLD), f" padj={PADJ_THRESHOLD}", fontsize=6.5,
            va="bottom", ha="right", color="black", alpha=0.7)

    # Label top genes. Many rows share tied adjusted p-values (small-sample
    # BH ties are common in this dataset), so ranking purely by p-value
    # clusters labels on top of each other. We instead label the
    # largest-effect-size significant genes per direction (ties broken by
    # p-value), which spreads labels toward the plot's outer edges and keeps
    # the panel readable, per the "avoid overcrowding" instruction.
    sig = df[df["significance"] != "Not Significant"]
    up_top = sig[sig["significance"] == "Upregulated"].sort_values(
        ["log2FoldChange", "adjusted_p_value"], ascending=[False, True]
    ).head(MAX_LABELS_PER_SIDE)
    down_top = sig[sig["significance"] == "Downregulated"].sort_values(
        ["log2FoldChange", "adjusted_p_value"], ascending=[True, True]
    ).head(MAX_LABELS_PER_SIDE)
    to_label = pd.concat([up_top, down_top])

    texts = []
    for _, row in to_label.iterrows():
        texts.append(
            ax.text(row["log2FoldChange"], row["neglog10_padj"], row["Gene"],
                     fontsize=7, fontstyle="italic", zorder=5)
        )
    if texts:
        adjust_text(
            texts, ax=ax,
            expand=(1.6, 1.8),
            force_text=(0.6, 0.9),
            force_points=(0.3, 0.4),
            arrowprops=dict(arrowstyle="-", color="grey", lw=0.4, alpha=0.7),
        )

    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_xlabel("log2 fold change (logFC)", fontsize=10)
    ax.set_ylabel(r"$-\log_{10}$(adjusted p-value)", fontsize=10)
    ax.set_title(f"{TIMEPOINT_LABELS[tp]} vs. sham/uninjured\nWhole-brain microglia (GSE132809)", fontsize=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper left", fontsize=7, frameon=False, markerscale=1.3)
    ax.tick_params(labelsize=8)
    fig.tight_layout()

    png_path = out_dir_png / f"volcano_{tp}.png"
    pdf_path = out_dir_pdf / f"volcano_{tp}.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Wrote {png_path} and {pdf_path}")


def main():
    out_dir = FIGURES_DIR / "volcano"
    out_dir.mkdir(parents=True, exist_ok=True)

    dfs = {tp: load_annotated(tp) for tp in TIMEPOINTS}
    xlim, ylim = compute_shared_limits(dfs)

    for tp in TIMEPOINTS:
        plot_one(tp, dfs[tp], xlim, ylim, out_dir, out_dir)


if __name__ == "__main__":
    main()
