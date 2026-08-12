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

## 7. Functional enrichment and biological interpretation (Step 7)

### 7.1 Gene identifier type and annotation database choice

The `Gene.Name` column in all three input files contains **mouse gene
symbols** (e.g., `Itgax, Cd74, Il1b`), not Ensembl IDs — confirmed by
direct inspection in Step 1 (MGI-style capitalization: first letter
capitalized, rest lowercase, e.g. `Csf1r` not `CSF1R`/`csf1r`). Accordingly,
any enrichment analysis of this gene list must use **mouse-specific
annotation resources** (`org.Mm.eg.db`, mouse GO/Reactome/KEGG gene sets),
never human annotations — there is no documented reason to substitute
human annotations here, and doing so would risk species-mismatched gene
symbol collisions.

### 7.2 Statistical enrichment — not computationally performed

GO (BP/MF/CC), Reactome, and KEGG enrichment per cluster was **not run**
in this environment. This was checked in two rounds:

1. Enrichr (`maayanlab.cloud`) and g:Profiler (`biit.cs.ut.ee`) — both
   blocked.
2. When asked to instead use Reactome/GO/KEGG directly via standard
   programmatic packages (`goatools`, `clusterProfiler`, `ReactomePA`,
   `bioservices`, etc.), **every one of their required hosts was tested
   individually and every one is also blocked**: `reactome.org`,
   `geneontology.org`, `purl.obolibrary.org`, `ftp.ncbi.nlm.nih.gov`,
   `rest.kegg.jp`, `bioconductor.org`, `cran.r-project.org`,
   `*.ensembl.org`. All are confirmed **organization egress policy
   denials** (HTTP 403 on CONNECT), not transient failures. R is not
   installed in this environment at all, and no PyPI package bundles a
   usable offline snapshot of these gene sets. **The blocker is network
   egress policy, not the choice of tool, package, or database** — no
   combination of programmatic resources can produce real enrichment
   statistics in this session. Full diagnostic detail:
   `results/enrichment/README_enrichment_limitation.md`.

Per the explicit "do not fabricate or approximate KEGG [or GO/Reactome]
results" rule, no invented pathway names, term IDs, p-values, or FDR
values are reported anywhere in this analysis.

**What was prepared for running this externally** (unchanged, still
valid): per-cluster gene lists (`results/enrichment/cluster_gene_lists/`),
a **custom background gene universe** — the 343-gene panel union, not the
whole genome (`results/enrichment/background_gene_universe.txt`) — and
ready-to-run templates (`analysis/scripts/07_enrichment_template.R`,
preferred, and `.py`). The custom background matters because this panel is
pre-selected for immune/neuroinflammation content: enrichment against a
default whole-genome background would trivially "enrich" every cluster for
generic immune terms regardless of real biological signal (ascertainment
bias). Both templates are pre-configured with `universe`/`background` set
to the panel, not the genome.

### 7.3 Qualitative biological interpretation (explicitly NOT statistical enrichment)

Given the above hard network constraint, the data owner was asked directly
how to proceed and **chose a qualitative, literature/domain-knowledge-based
synthesis of gene function in place of statistical enrichment.** The full
version with complete gene-to-category tables for all 198 clustered genes
is in `results/enrichment/qualitative_biological_interpretation.md`;
summarized here.

**This section reports no p-values, FDR, odds ratios, or GO/Reactome term
IDs.** It groups each cluster's genes by well-established, textbook-level
molecular function (UniProt/MGI-level knowledge — genes like `Nos2`/iNOS,
`Trem2`, `C1qa`, MHC-II `H2-Aa/Ab1/Eb1`, `Fcgr1/3/4`), and synthesizes what
they have in common. Treat every claim below as descriptive domain
knowledge, not a validated statistical result.

#### Cluster 1 (n=99) — early up (7 DPI), reversing toward down by 60 DPI

Dominated by **immune-receptor and signal-transduction machinery** rather
than terminal effectors: Fc receptors (`Fcgr1/3/4, Fcgrt`), TLRs
(`Tlr3/5/9`), NF-κB/MAPK cascade components (`Nfkb1, Chuk, Ikbkg, Tbk1,
Mapk14`), a broad cytokine-receptor set (`Il6ra/Il6st/Il7r/Il10ra/Il17ra/
Il21r, Ifnar2, Ifngr1`), lymphocyte-lineage transcription factors
(`Batf/Batf3, Ikzf1/2/4, Nfatc1/2, Irf5/8`), and costimulatory/TNFRSF
molecules (`Cd86, Icosl, Tnfrsf13b/14/17`). **Common theme:** the
upstream receptor/signaling toolkit cells use to detect and transduce
injury/danger signals, spanning both innate (microglial) and adaptive
immune biology — notably *not* enriched for terminal effectors like
`Nos2`/`Ptgs2` (those dominate Cluster 3 instead). **Relation to temporal
pattern:** induction of this receptor/signaling apparatus early, fading
and reversing by the chronic phase, is consistent with a priming/sensing
phase preceding a later effector phase — a descriptive association, not a
mechanistic claim.

#### Cluster 3 (n=65) — down through 14 DPI, sharp reversal to strong up by 60 DPI

Dominated by **canonical pro-inflammatory, antigen-presenting "reactive
microglia" effector genes**: `Nos2` (iNOS), `Ptgs2` (COX-2), `Cybb`
(NADPH oxidase), the `S100a8`/`S100a9` alarmin pair, the full MHC-II
presentation module (`H2-Aa/Ab1/Eb1` + `Cd74`), complement (`C3, C4a`),
and a broad chemokine set (`Ccl2, Ccl22, Ccl8, Cxcl1, Cxcl11, Cxcl12/
Cxcr4`). **Common theme:** the molecular signature most associated in the
literature with an activated, antigen-presenting, pro-inflammatory
microglial/macrophage state — effector enzymes, antigen presentation,
complement, and chemokines together — contrasting with Cluster 1's
upstream receptor toolkit. **Relation to temporal pattern:** this effector
program trends slightly *below* baseline through the subacute phase but is
strongly induced by 60 DPI, consistent with the independently
well-documented phenomenon of delayed/chronic neuroinflammatory microglial
activation persisting long after the acute TBI injury phase — stated as
consistent with that literature, not as this dataset proving the same
mechanism.

#### Cluster 4 (n=30) — biphasic/oscillating, no strong net direction

Mixes activating chemokine/interferon signaling (`Ccl3, Ccl4, Stat1,
Jak1, Irf1, Ifih1, Bst2`) with several well-known **negative-feedback
regulators of inflammation**: `Socs3`, `Tnfaip3`/A20, `Relb`. **Common
theme:** the co-occurrence of activating and restraining genes,
distinguishing this cluster from Clusters 1 and 3 (which lack a comparable
negative-regulator signature), is plausibly consistent with a homeostatic
feedback/regulatory module. **Relation to temporal pattern:** the
non-monotonic, modest-effect-size trajectory fits a regulatory-damping
interpretation better than a single directional program, but this
interpretation is held with more caution than Clusters 1 and 3's clearer
patterns.

#### Cluster 2 (n=4) — early down, converts to sustained up *(low confidence, n=4)*

`Cd36` and `Msr1` are both scavenger receptors mediating phagocytic uptake
of lipids/debris; `Tgfbi` is a TGF-β-associated extracellular-matrix/
remodeling gene; `Bst1` is a myeloid adhesion/migration-associated gene.
**Common theme:** scavenger-receptor-mediated phagocytic clearance
co-occurring with a remodeling-associated gene, consistent with delayed
engagement of a clearance/remodeling program. With only 4 genes this
pattern is suggestive, not robust.

#### Cross-cluster synthesis

Clusters 1 and 3 form a striking complementary pair: Cluster 1 (upstream
receptors/signal transduction, both innate and adaptive) rises early and
fades, while Cluster 3 (downstream inflammatory/antigen-presenting
effectors) is initially subdued and rises sharply by the chronic
timepoint. Read together with Section 6's finding of zero genes
significant in the same direction at all three timepoints and 28
direction-flip genes, the qualitative gene-function groupings reinforce
that this dataset's dominant signal is a **temporal handoff from receptor/
signaling induction to effector-program induction**, rather than a single
persistent injury signature — again, a descriptive pattern grounded in
gene identity and trajectory shape, not a claim about causal sequence.

---

## 8. Output organization (Step 8)

```
results/
    filtered_DEGs/    per-timepoint significant DEG tables + full annotated tables
    summaries/        data QC report, DEG summary table
    overlap/          cross-timepoint region membership/counts, direction-flip QC
    trajectories/      gene x timepoint logFC matrix, cluster assignments/summary
    enrichment/        gene lists, background universe, limitation writeup,
                       qualitative_biological_interpretation.md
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

**Enrichment method:** not run in this environment (Section 7.2) —
verified blocked at the network-policy level for Enrichr, g:Profiler,
Reactome, GO, NCBI, KEGG, Bioconductor, CRAN, and Ensembl alike, plus R is
not installed here; ready-to-run templates use
`clusterProfiler::enrichGO`/`enrichKEGG` (R) or `gseapy.enrich` (Python),
both with a custom (panel) background. In place of statistical enrichment,
Section 7.3 reports a qualitative, literature/domain-knowledge-based gene-
function synthesis, explicitly labeled as non-statistical throughout (no
p-values, FDR, or GO/Reactome term IDs) — chosen by the data owner after
being informed of the network constraint.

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
7. Section 7.3's biological interpretation is qualitative domain knowledge,
   not a statistical enrichment result — it should not be cited or reused
   as if it were the output of a hypergeometric/Fisher's-exact test.
8. Gene identifiers are mouse gene symbols throughout (confirmed in 7.1);
   only mouse-specific annotation resources are referenced anywhere in
   this report.
