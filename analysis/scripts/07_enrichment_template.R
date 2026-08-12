# ---------------------------------------------------------------------------
# Step 7 - Functional enrichment (GO BP/MF/CC + KEGG), READY-TO-RUN TEMPLATE.
#
# NOT executed as part of this pipeline: the analysis environment has no
# outbound network access to annotation databases (see
# results/enrichment/README_enrichment_limitation.md for the confirmed
# policy-level block and the reasoning for not fabricating results instead).
#
# Run this in a normal R session with internet access and org.Mm.eg.db /
# clusterProfiler installed:
#   install.packages("BiocManager")
#   BiocManager::install(c("clusterProfiler", "org.Mm.eg.db"))
# ---------------------------------------------------------------------------
library(clusterProfiler)
library(org.Mm.eg.db)

cluster_dir <- "results/enrichment/cluster_gene_lists"
background_file <- "results/enrichment/background_gene_universe.txt"
manifest <- read.csv("results/enrichment/cluster_gene_list_manifest.csv")

# IMPORTANT: use the gene PANEL as the statistical background (universe),
# not the whole genome - see README_enrichment_limitation.md for why. This
# panel is a curated immune/neuroinflammation gene set, so a whole-genome
# background would trivially "enrich" every cluster for immune terms.
background_symbols <- readLines(background_file)
background_entrez <- bitr(background_symbols, fromType = "SYMBOL",
                           toType = "ENTREZID", OrgDb = org.Mm.eg.db)$ENTREZID

for (i in seq_len(nrow(manifest))) {
  cl <- manifest$cluster[i]
  genes_symbols <- readLines(file.path(cluster_dir, manifest$file[i]))
  genes_entrez <- bitr(genes_symbols, fromType = "SYMBOL",
                        toType = "ENTREZID", OrgDb = org.Mm.eg.db)$ENTREZID

  for (ont in c("BP", "MF", "CC")) {
    ego <- enrichGO(
      gene = genes_entrez,
      universe = background_entrez,      # custom background, not whole genome
      OrgDb = org.Mm.eg.db,
      ont = ont,
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2,
      readable = TRUE
    )
    out_path <- sprintf("results/enrichment/cluster_%s_GO_%s.csv", cl, ont)
    write.csv(as.data.frame(ego), out_path, row.names = FALSE)
  }

  ekegg <- enrichKEGG(
    gene = genes_entrez,
    universe = background_entrez,        # custom background, not whole genome
    organism = "mmu",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05
  )
  write.csv(as.data.frame(ekegg), sprintf("results/enrichment/cluster_%s_KEGG.csv", cl), row.names = FALSE)
}

# Then generate figures/enrichment/ dotplots/barplots with, e.g.:
#   dotplot(ego, showCategory = 15)
#   barplot(ekegg, showCategory = 15)
