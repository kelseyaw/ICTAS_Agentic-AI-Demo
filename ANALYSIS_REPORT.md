# TBI Microglia Longitudinal Differential-Expression Analysis Report

**Dataset:** GSE132809, whole-brain microglia, mouse mTBI/CCI (controlled
cortical impact) model
**Timepoints:** 7, 14, and 60 days post-injury (DPI) vs. sham/uninjured
**Analysis date:** 2026-08-12
**Scope:** Downstream analysis of precomputed differential-expression
statistics only. No differential expression, normalization, alignment, or
quantification was performed or rerun by this pipeline.

---

## 1. Data provenance and mapping (Step 1)

| Timepoint | Source file |
|---|---|
| 7 DPI | `data/GSE132809_WholeBrain_Microglia_mTBI_CCI_acute.csv` |
| 14 DPI | `data/GSE132809_WholeBrain_Microglia_mTBI_CCI_14days.csv` |
| 60 DPI | `data/GSE132809_WholeBrain_Microglia_mTBI_CCI_60days.csv` |

The "acute" → 7 DPI mapping is **not inferable from the data itself** (no
day count appears in the file, filename, or columns) and was explicitly
confirmed with the data owner before any analysis began, per this project's
ambiguity-resolution rule.

**Column mapping** (verbatim source names, identical across all 3 files):

| Role | Column |
|---|---|
| Gene identifier | `Gene.Name` (mouse gene symbol) |
| log2 fold change | `logFC` |
| Adjusted p-value | `adj.P.Val` |
| Raw p-value (unused for significance) | `P.Value` |
| Moderated t-statistic (unused for significance) | `t` |

The column set (`adj.P.Val`, `P.Value`, `t`, `logFC`) is characteristic of
`limma::topTable()` output.

**Data quality:** No missing, infinite, out-of-range, or duplicated values
in `Gene.Name`, `logFC`, or `adj.P.Val` in any file (full detail in
`results/summaries/data_quality_report.md`). No rows were excluded on
quality grounds.

**Important structural finding:** this is a **curated ~343-gene
immune/neuroinflammation panel** (e.g. `Itgax, Cd74, Il1b, Csf1r, Tlr2,
C1qa`), not genome-wide RNA-seq, and panel composition differs slightly
by timepoint (338 / 327 / 318 genes; 306 genes common to all three). This
shaped two downstream decisions: (a) genes without a complete 7→14→60
trajectory were excluded from clustering rather than imputed, and (b)
functional enrichment (Step 7) must use the panel itself as the
statistical background, not the whole genome.

| | 7 DPI | 14 DPI | 60 DPI |
|---|---|---|---|
| Genes tested | 338 | 327 | 318 |

---

## 2. Significance criteria (fixed, applied identically everywhere)

A gene is **significantly dysregulated** if, at a given timepoint:

```
adj.P.Val <= 0.05   AND   |logFC| >= 0.263
```

- **Upregulated**: `logFC >= 0.263 AND adj.P.Val <= 0.05`
- **Downregulated**: `logFC <= -0.263 AND adj.P.Val <= 0.05`

Adjusted p-values (not raw p-values) were used throughout, as instructed.

---

## 3. DEG summary (Step 2)

| Timepoint | Tested | Significant | Up | Down | % significant |
|---|---|---|---|---|---|
| 7 DPI | 338 | 123 | 100 | 23 | 36.4% |
| 14 DPI | 327 | 53 | 5 | 48 | 16.2% |
| 60 DPI | 318 | 78 | 53 | 25 | 24.5% |

7 DPI shows the broadest transcriptional response (predominantly
upregulation); 14 DPI shows the fewest significant genes and is
predominantly downregulation; 60 DPI shows a partial rebound with a
mixture of up- and down-regulated genes.

Per-timepoint filtered tables: `results/filtered_DEGs/`.

---

## 4. Volcano plots (Step 3)

`figures/volcano/volcano_{7,14,60}DPI.{png,pdf}` — consistent axis limits,
Okabe-Ito colorblind-safe palette (vermillion = up, blue = down, grey =
NS), dashed threshold lines at `|log2FC|=0.263` and `padj=0.05`. Gene
labels use the largest-effect-size significant genes per direction rather
than lowest p-value, because many genes in this dataset share tied
adjusted p-values (a small-sample BH tie artifact) that would otherwise
cluster labels on top of each other.

---

## 5. Cross-timepoint overlap (Step 4)

Performed separately for up- and downregulated gene sets. A hand-rolled
UpSet-style plot was used in place of the `upsetplot` package, which
crashes on this environment's matplotlib/numpy versions from a bug
internal to the library itself (reproduced on a minimal 3-set toy example,
independent of this project's code) — see script docstring in
`04_cross_timepoint_overlap.py` for detail. A classic 3-circle Venn is
also provided as a supplementary figure.

**Upregulated:**

| Region | n genes |
|---|---|
| All 3 timepoints | 0 |
| 7 & 14 DPI only | 4 |
| 7 & 60 DPI only | 2 |
| 14 & 60 DPI only | 0 |
| Unique to 7 DPI | 94 |
| Unique to 14 DPI | 1 |
| Unique to 60 DPI | 51 |

**Downregulated:**

| Region | n genes |
|---|---|
| All 3 timepoints | 0 |
| 7 & 14 DPI only | 9 |
| 7 & 60 DPI only | 0 |
| 14 & 60 DPI only | 2 |
| Unique to 7 DPI | 14 |
| Unique to 14 DPI | 37 |
| Unique to 60 DPI | 23 |

**No gene is significant, in the same direction, at all three
timepoints.** Combined with the finding below, this indicates the
microglial transcriptional response to TBI in this dataset is
predominantly **timepoint-specific rather than a persistent core
signature** — see Section 6.

**QC note — direction flips:** 28 genes are significant in *opposite*
directions at different timepoints (e.g., up at 7 DPI, down at 60 DPI);
full list in `results/overlap/direction_flip_genes.csv`. This is
biologically real information (not an error) and is discussed further in
Section 6.

Figures: `figures/overlap/`.

---

## 6. Longitudinal clustering (Steps 5–6)

### Method and justification

Three candidate methods were evaluated for clustering gene trajectories
across 7→14→60 DPI (ordered timepoints, explicitly **not** treated as
replicates):

- **Mfuzz / fuzzy c-means** — the standard tool for expression time-course
  clustering, but designed for and validated on time courses with ≥5-8
  timepoints and (near-)continuous replicate-level data, so its
  fuzzifier parameter can be estimated meaningfully. With only 3 ordered
  points and a single logFC estimate per gene per timepoint (no
  replicate variance passed downstream), a data-estimated fuzzifier is
  not statistically well-grounded, and soft membership would imply a
  precision the data cannot support. **Not used.**
- **K-means** — requires pre-specifying k and assumes roughly spherical,
  similarly-sized clusters; sensitive to initialization. Used only as a
  **secondary robustness check** (see below).
- **Hierarchical (agglomerative) clustering** on z-scored (per-gene
  standardized) logFC profiles, 1-minus-Pearson-correlation distance,
  average linkage — the classic approach for expression time-series
  (Eisen et al. 1998, PNAS). Deterministic, captures trajectory *shape*
  independent of magnitude, and yields a dendrogram for inspection.
  **Selected as the primary method.**

**Gene inclusion:** genes significant at ≥1 timepoint (209 genes) were
intersected with genes present in all 3 panel files (306 genes) to ensure
every clustered gene has a complete trajectory → **198 genes clustered**.
The 11 genes that were significant but lacked a complete trajectory
(`Bcl3, Ccl5, Cd1d1, Cd244, Cx3cl1, Hif1a, Il1rn, Itga4, Lilrb4, Pdcd1,
Sigirr`) were excluded and reported separately, **not imputed**
(`results/trajectories/genes_excluded_incomplete_trajectory.csv`).

**k selection:** average silhouette width (correlation distance) was
maximized over k=3..8 (k=2 excluded — it only recovers a trivial "net up"
vs. "net down" split, collapsing the finer temporal distinctions this
analysis is meant to resolve). **k=4 was selected** (silhouette=0.751; see
`figures/trajectories/silhouette_vs_k.png` and `dendrogram.png`).

**Robustness check:** k-means (k=4, same z-scored input) agreed with
hierarchical clustering at Adjusted Rand Index = **0.656** (moderate-to-
strong concordance between two independent methods).

### Clusters

| Cluster | n genes | Mean logFC (7 / 14 / 60 DPI) | Pattern | Representative genes |
|---|---|---|---|---|
| 1 | 99 | +0.78 / +0.23 / −0.51 | Early upregulation reversing to downregulation by 60 DPI | Icosl, Irf8, Ccl6, Cd164, Cmklr1 |
| 3 | 65 | −0.48 / −0.91 / +1.73 | Progressive downregulation through 14 DPI, sharp reversal to strong upregulation by 60 DPI | Il13, Nos2, Cxcl12, Ccl22, Il1b |
| 4 | 30 | +0.34 / −0.68 / +0.13 | Biphasic/oscillating, no consistent monotonic direction | Ccl4, Cd83, Cd34, Ccl3, Il13ra1 |
| 2 | 4 | −1.46 / +0.49 / +0.65 | Early downregulation converting to sustained upregulation (n=4, low-confidence shape) | Tgfbi, Msr1, Bst1, Cd36 |

Full per-gene assignment: `results/trajectories/temporal_clusters.csv`.
Heatmap: `figures/heatmaps/temporal_cluster_heatmap.png`. Trajectory
plots (individual genes + mean ± SEM, consistent y-axis across clusters):
`figures/trajectories/cluster_trajectories.png`.

**Interpretation (descriptive, not causal):** none of the four clusters
show a simple "sustained" or purely monotonic pattern — all four involve a
change of trend or sign between timepoints. This is consistent with
Section 5's finding of zero genes significant in the same direction at
all three timepoints and the 28 direction-flip genes: the dominant
signal in this dataset is temporal reorganization of the microglial
transcriptional program (most prominently, Cluster 3's late-phase reversal
toward upregulation at 60 DPI in immune/chemokine genes such as `Il1b`,
`Ccl22`, `Cxcl12`), not a fixed early-injury signature that simply persists
or fades. These are descriptive trajectory-shape observations; no causal
biological mechanism is claimed from the transcriptomic pattern alone.

---

## 7. Functional enrichment (Step 7) — not computationally performed

GO (BP/MF/CC) and KEGG enrichment per cluster was **not run**: outbound
network access to both candidate services (Enrichr, g:Profiler) was
tested directly and confirmed **blocked by organization egress policy**
(HTTP 403 "policy denial," not a transient error — see proxy diagnostics
in `results/enrichment/README_enrichment_limitation.md`), and no offline
GO/KEGG annotation database is available in this environment. Per the
explicit "do not invent pathway annotations" rule, no fabricated GO/KEGG
terms are reported anywhere in this analysis.

Instead, everything needed to run real enrichment externally in one step
was prepared:
- Per-cluster gene lists: `results/enrichment/cluster_gene_lists/`
- **Custom background gene universe** (343-gene panel union — see
  methodological note below): `results/enrichment/background_gene_universe.txt`
- Ready-to-run templates: `analysis/scripts/07_enrichment_template.R`
  (clusterProfiler + org.Mm.eg.db, preferred) and `.py` (gseapy alternative)

**Methodological note:** this panel is pre-selected for immune content, so
enrichment run with the *default whole-genome background* would trivially
"enrich" every cluster for generic immune terms regardless of biological
signal (ascertainment bias). Both templates are pre-configured to use the
panel itself as the statistical background instead — see
`results/enrichment/README_enrichment_limitation.md` for the full
rationale before running them.

---

## 8. Output organization (Step 8)

```
results/
    filtered_DEGs/    per-timepoint significant DEG tables + full annotated tables
    summaries/        data QC report, DEG summary table
    overlap/          cross-timepoint region membership/counts, direction-flip QC
    trajectories/      gene x timepoint logFC matrix, cluster assignments/summary
    enrichment/        gene lists, background universe, limitation writeup
figures/
    volcano/          PNG + PDF, all 3 timepoints
    overlap/          UpSet + Venn, up/down, PNG + PDF
    heatmaps/         temporal cluster heatmap, PNG + PDF
    trajectories/      cluster trajectories, dendrogram, silhouette-vs-k, PNG + PDF
    enrichment/        empty (see Section 7); README explains why
analysis/
    scripts/          01-06 pipeline scripts + 00_run_all.py + config.py +
                       07_enrichment_template.{R,py}
    requirements.txt   pinned package versions
```

`data/*.csv` (original inputs) were only ever read, never modified —
verified via `md5sum`/`git diff` before finalizing this report.

---

## 9. Reproducibility

**Software:** Python 3.11.15

**Package versions** (pinned in `analysis/requirements.txt`):
pandas 2.3.3, numpy 2.4.6, scipy 1.17.1, scikit-learn 1.9.0,
matplotlib 3.11.1, adjustText 1.4.0, matplotlib_venn 1.1.2

**To reproduce all results and figures from scratch:**
```bash
pip install -r analysis/requirements.txt
python3 analysis/scripts/00_run_all.py
```
This regenerates every file under `results/` and `figures/` (except
Step 7's actual enrichment CSVs — see Section 7) from the untouched
`data/*.csv` inputs.

**Filtering criteria:** `adj.P.Val <= 0.05 AND |logFC| >= 0.263` (fixed
throughout; never altered).

**Clustering method:** hierarchical (average linkage), 1-Pearson-
correlation distance on per-gene z-scored logFC profiles; k=4 selected by
maximum average silhouette width over k∈[3,8]; validated against k-means
(ARI=0.656). Full justification in Section 6 and in
`analysis/scripts/05_longitudinal_clustering.py`.

**Enrichment method:** not run in this environment (Section 7); ready-to-
run templates use `clusterProfiler::enrichGO`/`enrichKEGG` (R) or
`gseapy.enrich` (Python), both with a custom (panel) background.

**Key assumptions and exclusions:**
1. "acute" file = 7 DPI (confirmed with data owner, not inferable from data).
2. No rows excluded on data-quality grounds — none needed (Section 1).
3. 11 significant genes lacking a complete 3-timepoint trajectory were
   excluded from clustering, not imputed (Section 6).
4. Timepoints treated as an ordered time series, never as replicates.
5. A gene's significance call is independent per timepoint; genes
   significant in opposite directions at different timepoints (n=28) were
   not merged or forced into one "direction" — see
   `results/overlap/direction_flip_genes.csv`.
6. All descriptive temporal-pattern labels (Section 6) are trajectory-shape
   descriptions, not causal biological claims.
