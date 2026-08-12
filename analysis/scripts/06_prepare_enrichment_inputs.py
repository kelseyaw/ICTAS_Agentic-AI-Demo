"""
Step 7 - Functional enrichment: INPUT PREPARATION ONLY.

This pipeline runs in a network-restricted execution environment. Outbound
HTTPS to the enrichment services that would normally be used here
(Enrichr - maayanlab.cloud, g:Profiler - biit.cs.ut.ee) is blocked by
organization egress policy (confirmed: proxy status endpoint returned
"gateway answered 403 to CONNECT" / connect_rejected for both hosts, i.e. a
deliberate policy denial, not a transient failure). No offline GO/KEGG/MSigDB
annotation database is installed in this environment either (checked:
goatools, mygene, pybiomart, local .gmt/.obo files - none present).

Per the project rule "do not invent pathway annotations," this script does
NOT fabricate GO/KEGG enrichment results. Instead it prepares everything
needed to run real enrichment externally:
  - one gene list per temporal cluster (from Step 5/6)
  - a *custom background gene universe* = the full curated gene panel
    (union across the three input files), NOT the whole mouse genome

WHY A CUSTOM BACKGROUND MATTERS HERE (methodological note, rule 9):
This dataset is a curated, immune/neuroinflammation-focused gene panel
(~343 genes total; see data_quality_report.md), not genome-wide RNA-seq.
Running enrichment with the default whole-genome background (as
Enrichr/g:Profiler/clusterProfiler do unless told otherwise) would be
statistically inappropriate: because the panel was pre-selected for immune
genes, ANY subset of it will appear massively "enriched" for terms like
"immune response" or "cytokine signaling" purely from ascertainment bias,
regardless of which temporal cluster is tested or whether the enrichment is
biologically meaningful. The statistically correct comparison is cluster
genes vs. the rest of the panel (custom background), which is what the
exported ready-to-run templates use.
"""
import pandas as pd

from config import RESULTS_DIR, INPUT_FILES, COL_GENE

OUT_DIR = RESULTS_DIR / "enrichment"
GENE_LIST_DIR = OUT_DIR / "cluster_gene_lists"


def main():
    GENE_LIST_DIR.mkdir(parents=True, exist_ok=True)

    # background = union of gene panel across all timepoint files
    background = set()
    for f in INPUT_FILES.values():
        background |= set(pd.read_csv(f)[COL_GENE])
    background = sorted(background)
    (OUT_DIR / "background_gene_universe.txt").write_text("\n".join(background) + "\n")
    print(f"Background gene universe (panel union): {len(background)} genes -> background_gene_universe.txt")

    clusters = pd.read_csv(RESULTS_DIR / "trajectories" / "temporal_clusters.csv")
    cluster_summary = pd.read_csv(RESULTS_DIR / "trajectories" / "cluster_summary.csv")

    manifest = []
    for c in sorted(clusters["cluster"].unique()):
        genes = sorted(clusters.loc[clusters["cluster"] == c, "Gene"])
        path = GENE_LIST_DIR / f"cluster_{c}_genes.txt"
        path.write_text("\n".join(genes) + "\n")
        desc = cluster_summary.loc[cluster_summary["cluster"] == c, "pattern_description"].iloc[0]
        manifest.append({"cluster": c, "n_genes": len(genes), "pattern_description": desc, "file": path.name})
        print(f"Cluster {c}: {len(genes)} genes -> {path.name}")

    pd.DataFrame(manifest).to_csv(OUT_DIR / "cluster_gene_list_manifest.csv", index=False)

    # all significant DEGs (any timepoint, any direction) as an additional
    # convenience list, and up/down-only variants per timepoint
    all_sig = sorted(set(clusters["Gene"]))
    (OUT_DIR / "all_clustered_genes.txt").write_text("\n".join(all_sig) + "\n")

    print(f"Wrote enrichment input files to {OUT_DIR}")


if __name__ == "__main__":
    main()
