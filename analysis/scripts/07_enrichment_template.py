"""
Step 7 - Functional enrichment, READY-TO-RUN Python/gseapy alternative to
the R template (07_enrichment_template.R). NOT executed as part of this
pipeline - see results/enrichment/README_enrichment_limitation.md for why
(no outbound network access to Enrichr/g:Profiler/MSigDB in this
environment, and no local GO/KEGG annotation database to fall back on).

Run this in an environment with internet access:
    pip install gseapy

gseapy.enrich() runs a LOCAL hypergeometric test against gene sets you
supply (e.g. a downloaded GO/KEGG .gmt file from
https://maayanlab.cloud/Enrichr/#libraries or MSigDB), which lets us pass
a CUSTOM BACKGROUND - the gene panel itself, not the whole genome. See the
docstring in 07_enrichment_template.R for why the custom background matters
for this curated, immune-focused panel.
"""
import pandas as pd
import gseapy as gp

CLUSTER_DIR = "results/enrichment/cluster_gene_lists"
BACKGROUND_FILE = "results/enrichment/background_gene_universe.txt"
MANIFEST = "results/enrichment/cluster_gene_list_manifest.csv"

# Download .gmt files first, e.g.:
#   GO_Biological_Process_2023.gmt, GO_Molecular_Function_2023.gmt,
#   GO_Cellular_Component_2023.gmt, KEGG_2019_Mouse.gmt
# from https://maayanlab.cloud/Enrichr/#libraries and set the paths below.
GENE_SET_GMTS = {
    "GO_BP": "GO_Biological_Process_2023.gmt",
    "GO_MF": "GO_Molecular_Function_2023.gmt",
    "GO_CC": "GO_Cellular_Component_2023.gmt",
    "KEGG": "KEGG_2019_Mouse.gmt",
}


def main():
    background = [g.strip() for g in open(BACKGROUND_FILE) if g.strip()]
    manifest = pd.read_csv(MANIFEST)

    for _, row in manifest.iterrows():
        genes = [g.strip() for g in open(f"{CLUSTER_DIR}/{row['file']}") if g.strip()]
        for label, gmt_path in GENE_SET_GMTS.items():
            res = gp.enrich(
                gene_list=genes,
                gene_sets=gmt_path,
                background=background,   # custom background: the gene panel, not the genome
                outdir=None,
            )
            out_path = f"results/enrichment/cluster_{row['cluster']}_{label}.csv"
            res.results.to_csv(out_path, index=False)
            print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
