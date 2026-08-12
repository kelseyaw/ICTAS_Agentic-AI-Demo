"""
Step 2 - Filter existing DE results into significant DEG tables per timepoint.

Significance (fixed, both required):
    adj.P.Val <= 0.05  AND  |logFC| >= 0.263

Outputs (per timepoint):
    results/filtered_DEGs/{tp}_full_annotated.csv   (all genes + classification)
    results/filtered_DEGs/{tp}_DEGs_significant.csv (significant genes only)
    results/summaries/DEG_summary_table.csv         (across all timepoints)
"""
import pandas as pd

from config import (
    INPUT_FILES, TIMEPOINTS, TIMEPOINT_LABELS,
    COL_GENE, COL_LOGFC, COL_PADJ,
    PADJ_THRESHOLD, LOGFC_THRESHOLD,
    RESULTS_DIR,
)


def classify(row):
    sig = row[COL_PADJ] <= PADJ_THRESHOLD and abs(row[COL_LOGFC]) >= LOGFC_THRESHOLD
    if not sig:
        return "Not Significant"
    return "Upregulated" if row[COL_LOGFC] >= LOGFC_THRESHOLD else "Downregulated"


def main():
    out_deg_dir = RESULTS_DIR / "filtered_DEGs"
    out_sum_dir = RESULTS_DIR / "summaries"
    out_deg_dir.mkdir(parents=True, exist_ok=True)
    out_sum_dir.mkdir(parents=True, exist_ok=True)

    summary_rows = []
    annotated = {}

    for tp in TIMEPOINTS:
        df = pd.read_csv(INPUT_FILES[tp])
        df = df.rename(columns={COL_GENE: "Gene"})
        df["significance"] = df.apply(
            lambda r: classify({COL_LOGFC: r[COL_LOGFC], COL_PADJ: r[COL_PADJ]}), axis=1
        )
        df["timepoint"] = tp
        df = df[["Gene", "logFC", "adj.P.Val", "P.Value", "t", "significance", "timepoint"]]
        df = df.rename(columns={"logFC": "log2FoldChange", "adj.P.Val": "adjusted_p_value"})
        df = df.sort_values("adjusted_p_value")

        annotated[tp] = df
        full_path = out_deg_dir / f"{tp}_full_annotated.csv"
        df.to_csv(full_path, index=False)

        sig_df = df[df["significance"] != "Not Significant"].copy()
        sig_path = out_deg_dir / f"{tp}_DEGs_significant.csv"
        sig_df.to_csv(sig_path, index=False)

        n_total = len(df)
        n_sig = len(sig_df)
        n_up = int((sig_df["significance"] == "Upregulated").sum())
        n_down = int((sig_df["significance"] == "Downregulated").sum())

        summary_rows.append({
            "timepoint": TIMEPOINT_LABELS[tp],
            "total_genes_tested": n_total,
            "total_significant": n_sig,
            "n_upregulated": n_up,
            "n_downregulated": n_down,
            "pct_significant": round(100 * n_sig / n_total, 2) if n_total else 0.0,
        })

        print(f"{tp}: tested={n_total}, significant={n_sig} (up={n_up}, down={n_down})")

    summary_df = pd.DataFrame(summary_rows)
    summary_path = out_sum_dir / "DEG_summary_table.csv"
    summary_df.to_csv(summary_path, index=False)
    print(f"Wrote {summary_path}")

    return annotated


if __name__ == "__main__":
    main()
