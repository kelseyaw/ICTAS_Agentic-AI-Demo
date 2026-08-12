"""
Step 5+6 - Longitudinal / temporal clustering of DEG logFC trajectories.

METHOD CHOICE AND JUSTIFICATION (documented per project rules)
----------------------------------------------------------------
The input is a point estimate (logFC) per gene at exactly 3 ordered,
unevenly-spaced timepoints (7, 14, 60 DPI), with no per-timepoint replicate
variance passed downstream (only the precomputed logFC/adj.P.Val summary
statistics are available - by design, this pipeline does not touch raw
expression/replicate data).

Three candidate approaches were considered:

1. Mfuzz / fuzzy c-means soft clustering - the standard tool for microarray
   time-course clustering, but it is designed for and validated on time
   courses with more timepoints (typically >=5-8) and assumes access to
   (near-)continuous expression trajectories so that its fuzzifier parameter
   'm' can be estimated meaningfully and soft membership is informative. With
   only 3 timepoints and a single point estimate per gene per timepoint (no
   replicate-level variance), a fuzzifier estimated from the data is not
   statistically well-grounded, and soft membership adds a layer of
   apparent precision the data cannot support. NOT USED - not appropriate
   for this data structure.

2. K-means - requires pre-specifying k, assumes roughly spherical,
   similarly-sized clusters in Euclidean space, and is sensitive to
   initialization/random seed. With only 3 dimensions and small n, these
   assumptions are hard to justify a priori. Used here only as a SECONDARY
   robustness check against the primary method (see concordance below), not
   as the primary clustering.

3. Hierarchical (agglomerative) clustering on standardized (z-scored)
   logFC profiles, using 1-Pearson-correlation as the distance metric and
   average linkage (UPGMA) - the classic approach for expression time-series
   clustering (Eisen et al. 1998, PNAS). It is deterministic, requires no
   distributional assumptions, captures trajectory SHAPE independent of
   magnitude (via correlation distance on standardized profiles, which is
   conceptually the same standardization Mfuzz itself applies before fuzzy
   c-means), and produces a dendrogram that can be inspected/cut at a
   data-driven number of clusters. SELECTED as the primary method.

Number of clusters (k) was chosen by maximizing the average silhouette
width (correlation distance) over k=3..8 (k=2 was excluded from the search
because with only 3 timepoints it trivially recovers a coarse "net
increase over time" vs. "net decrease over time" split, which collapses
exactly the finer temporal-shape distinctions - early/delayed/biphasic -
this analysis is meant to resolve).

Gene inclusion: only genes (a) significant (padj<=0.05 & |logFC|>=0.263) at
>=1 timepoint AND (b) present in all three input files (so a complete
7->14->60 DPI trajectory exists) are clustered. Genes never significant at
any timepoint are excluded (clustering an overwhelmingly flat/non-responsive
background would dilute genuine temporal signal). Significant genes lacking
a complete trajectory (present in <3 files) are excluded and reported
separately - NOT imputed, per project rules.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import pdist, squareform
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score, adjusted_rand_score

from config import (
    TIMEPOINTS, TIMEPOINT_LABELS, RESULTS_DIR, FIGURES_DIR,
    COLOR_UP, COLOR_DOWN, RANDOM_SEED,
)

K_SEARCH_RANGE = range(3, 9)
DIVERGING_CMAP = LinearSegmentedColormap.from_list(
    "up_down", [COLOR_DOWN, "#FFFFFF", COLOR_UP]
)


def load_full():
    return {tp: pd.read_csv(RESULTS_DIR / "filtered_DEGs" / f"{tp}_full_annotated.csv") for tp in TIMEPOINTS}


def build_matrix(dfs):
    common = set(dfs[TIMEPOINTS[0]].Gene) & set(dfs[TIMEPOINTS[1]].Gene) & set(dfs[TIMEPOINTS[2]].Gene)
    sig_union = set()
    for tp in TIMEPOINTS:
        sig_union |= set(dfs[tp].loc[dfs[tp].significance != "Not Significant", "Gene"])

    target_genes = sorted(sig_union & common)
    excluded_incomplete = sorted(sig_union - common)

    mat = pd.DataFrame({tp: dfs[tp].set_index("Gene").loc[target_genes, "log2FoldChange"] for tp in TIMEPOINTS})
    padj_mat = pd.DataFrame({tp: dfs[tp].set_index("Gene").loc[target_genes, "adjusted_p_value"] for tp in TIMEPOINTS})
    return mat, padj_mat, excluded_incomplete, len(sig_union), len(common)


def pattern_label(centroid: pd.Series) -> str:
    """Rule-based descriptive label from a cluster's mean raw-logFC trajectory."""
    v7, v14, v60 = centroid[TIMEPOINTS[0]], centroid[TIMEPOINTS[1]], centroid[TIMEPOINTS[2]]
    thresh = 0.25

    def sign(x):
        return "up" if x > thresh else ("down" if x < -thresh else "flat")

    s7, s14, s60 = sign(v7), sign(v14), sign(v60)

    if s7 == s14 == s60 and s7 != "flat":
        return f"Sustained {('upregulation' if s7=='up' else 'downregulation')} maintained across 7-60 DPI"
    if s7 != "flat" and s14 == "flat" and s60 == "flat":
        return f"Early/transient {('upregulation' if s7=='up' else 'downregulation')} at 7 DPI, resolved toward baseline by 14-60 DPI"
    if s7 == "flat" and (s14 != "flat" or s60 != "flat"):
        return "Delayed response: near baseline at 7 DPI, emerging by 14-60 DPI"
    if s7 != "flat" and s60 != "flat" and s7 != s60:
        return f"Direction reversal: {s7}regulated at 7 DPI, {s60}regulated by 60 DPI (sign flip over time)"
    if s7 != "flat" and s14 != "flat" and s7 == s14 and s60 == "flat":
        return f"Early-to-subacute {('upregulation' if s7=='up' else 'downregulation')} (7-14 DPI), resolving toward baseline by 60 DPI"
    return "Biphasic/oscillating pattern without a consistent monotonic direction"


def main():
    out_res = RESULTS_DIR / "trajectories"
    out_hm = FIGURES_DIR / "heatmaps"
    out_traj = FIGURES_DIR / "trajectories"
    for d in (out_res, out_hm, out_traj):
        d.mkdir(parents=True, exist_ok=True)

    dfs = load_full()
    mat, padj_mat, excluded, n_sig_union, n_common = build_matrix(dfs)

    pd.DataFrame({"gene": excluded}).to_csv(out_res / "genes_excluded_incomplete_trajectory.csv", index=False)
    mat.to_csv(out_res / "gene_by_timepoint_logFC_matrix.csv")
    print(f"Genes significant at >=1 timepoint: {n_sig_union}")
    print(f"Genes present in all 3 files (complete trajectory possible): {n_common}")
    print(f"Genes clustered (significant AND complete trajectory): {len(mat)}")
    print(f"Excluded (significant but incomplete trajectory, not imputed): {len(excluded)} -> {excluded}")

    # standardize (z-score) each gene's own trajectory -> captures SHAPE
    z = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1), axis=0)
    assert not z.isna().any().any(), "unexpected zero-variance trajectory"

    dist_condensed = pdist(z.values, metric="correlation")
    Z = linkage(dist_condensed, method="average")

    sil_scores = {}
    for k in K_SEARCH_RANGE:
        labels_k = fcluster(Z, k, criterion="maxclust")
        sil_scores[k] = silhouette_score(z.values, labels_k, metric="correlation")
    best_k = max(sil_scores, key=sil_scores.get)
    print("Silhouette scores by k:", {k: round(v, 3) for k, v in sil_scores.items()})
    print(f"Selected k={best_k} (max average silhouette width, correlation distance)")

    labels = fcluster(Z, best_k, criterion="maxclust")
    cluster_df = mat.copy()
    cluster_df["cluster"] = labels
    z_df = z.copy()
    z_df["cluster"] = labels

    # representative genes = closest to cluster centroid in z-scored space
    rep_genes = {}
    for c in sorted(set(labels)):
        members = z_df[z_df.cluster == c][list(TIMEPOINTS)]
        centroid = members.mean(axis=0)
        dists = ((members - centroid) ** 2).sum(axis=1) ** 0.5
        rep_genes[c] = dists.sort_values().index[: min(5, len(dists))].tolist()

    # cluster summary
    summary_rows = []
    for c in sorted(set(labels)):
        centroid_raw = mat[cluster_df.cluster == c].mean(axis=0)
        summary_rows.append({
            "cluster": c,
            "n_genes": int((cluster_df.cluster == c).sum()),
            "mean_logFC_7DPI": round(centroid_raw[TIMEPOINTS[0]], 3),
            "mean_logFC_14DPI": round(centroid_raw[TIMEPOINTS[1]], 3),
            "mean_logFC_60DPI": round(centroid_raw[TIMEPOINTS[2]], 3),
            "pattern_description": pattern_label(centroid_raw),
            "representative_genes": ", ".join(rep_genes[c]),
        })
    summary_df = pd.DataFrame(summary_rows).sort_values("n_genes", ascending=False)
    summary_df.to_csv(out_res / "cluster_summary.csv", index=False)
    print(summary_df.to_string(index=False))

    # full per-gene cluster assignment table
    out_table = mat.copy()
    out_table.columns = [f"logFC_{c}" for c in out_table.columns]
    out_table["cluster"] = labels
    out_table["pattern_description"] = out_table["cluster"].map(
        dict(zip(summary_df["cluster"], summary_df["pattern_description"]))
    )
    for tp in TIMEPOINTS:
        out_table[f"adjusted_p_value_{tp}"] = padj_mat[tp]
    out_table = out_table.reset_index().rename(columns={"index": "Gene"})
    out_table = out_table.sort_values(["cluster"])
    out_table.to_csv(out_res / "temporal_clusters.csv", index=False)

    # ---- k-means concordance check (secondary robustness comparison) ----
    km = KMeans(n_clusters=best_k, random_state=RANDOM_SEED, n_init=20)
    km_labels = km.fit_predict(z.values)
    ari = adjusted_rand_score(labels, km_labels)
    with open(out_res / "kmeans_concordance.txt", "w") as f:
        f.write(
            f"Secondary robustness check: k-means (k={best_k}, z-scored profiles, "
            f"random_state={RANDOM_SEED}, n_init=20) vs. primary hierarchical "
            f"clustering.\nAdjusted Rand Index (ARI) = {ari:.3f}\n"
            f"(ARI=1 -> identical partitions; ARI=0 -> random agreement.)\n"
        )
    print(f"K-means vs. hierarchical ARI = {ari:.3f}")

    # ---- Figure: silhouette-vs-k ----
    fig, ax = plt.subplots(figsize=(4.5, 3.5), dpi=300)
    ks = list(sil_scores.keys())
    ax.plot(ks, [sil_scores[k] for k in ks], marker="o", color=COLOR_UP)
    ax.axvline(best_k, color="grey", linestyle="--", linewidth=0.8)
    ax.set_xlabel("Number of clusters (k)")
    ax.set_ylabel("Mean silhouette width\n(correlation distance)")
    ax.set_title(f"Cluster number selection (selected k={best_k})", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_traj / "silhouette_vs_k.png", dpi=300)
    fig.savefig(out_traj / "silhouette_vs_k.pdf")
    plt.close(fig)

    # ---- Figure: dendrogram ----
    fig, ax = plt.subplots(figsize=(10, 4.5), dpi=300)
    dendrogram(Z, no_labels=True, color_threshold=Z[-(best_k - 1), 2], ax=ax)
    ax.set_title(f"Hierarchical clustering dendrogram (average linkage, correlation distance, k={best_k})", fontsize=10)
    ax.set_ylabel("Distance (1 - Pearson correlation)")
    ax.set_xlabel(f"Genes (n={len(mat)})")
    fig.tight_layout()
    fig.savefig(out_traj / "dendrogram.png", dpi=300)
    fig.savefig(out_traj / "dendrogram.pdf")
    plt.close(fig)

    # ---- Figure: heatmap ----
    order = cluster_df.sort_values("cluster").index
    hm_data = mat.loc[order]
    vmax = np.nanmax(np.abs(mat.values))
    fig, ax = plt.subplots(figsize=(4.2, 0.045 * len(hm_data) + 1.5), dpi=300)
    im = ax.imshow(hm_data.values, aspect="auto", cmap=DIVERGING_CMAP, vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(len(TIMEPOINTS)))
    ax.set_xticklabels([TIMEPOINT_LABELS[t] for t in TIMEPOINTS])
    ax.set_yticks([])
    ax.set_ylabel(f"Genes (n={len(hm_data)}), grouped by cluster")

    # cluster boundary lines + labels
    boundaries = cluster_df.loc[order, "cluster"].values
    prev = boundaries[0]
    start = 0
    for i, c in enumerate(boundaries):
        if c != prev:
            ax.axhline(i - 0.5, color="black", linewidth=0.8)
            ax.text(-0.6, (start + i) / 2, f"C{prev}", ha="right", va="center", fontsize=7)
            start = i
            prev = c
    ax.text(-0.6, (start + len(boundaries)) / 2, f"C{prev}", ha="right", va="center", fontsize=7)

    cbar = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.04)
    cbar.set_label("log2FoldChange", fontsize=8)
    ax.set_title("Temporal DEG clusters: logFC by timepoint", fontsize=10)
    fig.tight_layout()
    fig.savefig(out_hm / "temporal_cluster_heatmap.png", dpi=300)
    fig.savefig(out_hm / "temporal_cluster_heatmap.pdf")
    plt.close(fig)

    # ---- Figure: trajectory plots (small multiples, consistent y-axis) ----
    clusters_sorted = summary_df["cluster"].tolist()
    n_clusters = len(clusters_sorted)
    ncols = min(3, n_clusters)
    nrows = int(np.ceil(n_clusters / ncols))
    y_all = mat.values
    ylim = (y_all.min() - 0.3, y_all.max() + 0.3)
    x = np.arange(len(TIMEPOINTS))

    fig, axes = plt.subplots(nrows, ncols, figsize=(4.0 * ncols, 3.4 * nrows), dpi=300, squeeze=False)
    for idx, c in enumerate(clusters_sorted):
        ax = axes[idx // ncols][idx % ncols]
        members = mat[cluster_df.cluster == c]
        for _, row in members.iterrows():
            ax.plot(x, row.values, color="grey", alpha=0.15, linewidth=0.8, zorder=1)
        mean_traj = members.mean(axis=0)
        sem_traj = members.sem(axis=0)
        color = COLOR_UP if mean_traj.iloc[-1] >= mean_traj.iloc[0] else COLOR_DOWN
        ax.plot(x, mean_traj.values, color=color, linewidth=2.4, marker="o", zorder=3, label="Mean logFC")
        ax.fill_between(x, mean_traj - sem_traj, mean_traj + sem_traj, color=color, alpha=0.25, zorder=2)
        ax.axhline(0, color="black", linewidth=0.6, linestyle=":")
        ax.set_xticks(x)
        ax.set_xticklabels([TIMEPOINT_LABELS[t] for t in TIMEPOINTS])
        ax.set_ylim(ylim)
        ax.set_title(f"Cluster {c} (n={int((cluster_df.cluster==c).sum())})", fontsize=9)
        ax.set_ylabel("log2FoldChange", fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    for idx in range(n_clusters, nrows * ncols):
        axes[idx // ncols][idx % ncols].axis("off")

    fig.suptitle("Temporal DEG cluster trajectories (grey = individual genes, colored = mean +/- SEM)", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_traj / "cluster_trajectories.png", dpi=300)
    fig.savefig(out_traj / "cluster_trajectories.pdf")
    plt.close(fig)

    print("Step 5+6 complete.")


if __name__ == "__main__":
    main()
