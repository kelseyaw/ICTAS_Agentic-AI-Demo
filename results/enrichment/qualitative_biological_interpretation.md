# Qualitative Biological Interpretation of Temporal Clusters

**THIS IS NOT A STATISTICAL ENRICHMENT ANALYSIS.**

## Why this document exists

`README_enrichment_limitation.md` documents that Enrichr and g:Profiler are
blocked in this execution environment. When asked to instead use
programmatic GO/Reactome/KEGG tools directly (goatools, clusterProfiler,
ReactomePA, bioservices, etc.), the following were tested and are **also
blocked** by the same organization egress policy (HTTP 403 policy denial,
confirmed via the proxy diagnostic endpoint, on every host tested):

`reactome.org`, `www.reactome.org`, `geneontology.org`,
`current.geneontology.org`, `purl.obolibrary.org` (GO OBO files),
`ftp.ncbi.nlm.nih.gov` (gene2go/gene_info), `rest.kegg.jp`,
`bioconductor.org`, `cran.r-project.org`, `www.ensembl.org`,
`rest.ensembl.org`.

R itself is not installed in this environment, and no PyPI package bundles
a usable offline snapshot of GO/Reactome/KEGG gene sets (checked
`goatools`, `decoupler`; both require the same blocked hosts at runtime).
**No programmatic statistical enrichment tool can produce real results in
this session, regardless of which package or database is chosen** — the
blocker is network egress policy, not tool selection.

Given this, and per the explicit instruction not to fabricate or
approximate results from unavailable databases, the data owner was asked
how to proceed (see `AskUserQuestion` exchange in the session transcript)
and chose: **a qualitative, literature/domain-knowledge-based synthesis of
gene function, explicitly not a substitute for formal enrichment.**

## What this document is (and is not)

- **Is:** a manual grouping of each cluster's genes by their established,
  well-characterized molecular function/pathway membership (the kind of
  domain knowledge found in standard immunology/neuroimmunology references
  and gene-level databases such as UniProt/MGI), synthesized into a
  narrative about what each cluster's genes have in common.
- **Is not:** a hypergeometric/Fisher's-exact enrichment test. There are
  **no p-values, adjusted p-values, FDR, odds ratios, or formal GO/Reactome
  term IDs reported here**, because no such test was run. Any specific GO
  ID or Reactome pathway ID would have to come from querying those
  databases, which was not possible — none are stated or implied here.
- Every gene-function statement below reflects genes that are extremely
  well-characterized in the literature (e.g., `Nos2`/iNOS, `Ptgs2`/COX-2,
  `Trem2`, the `H2-Aa/Ab/Eb` MHC-II genes, `C1qa`/`C3` complement, `Fcgr1/3/4`
  Fc receptors) — not obscure or uncertain annotations.
- Category groupings are illustrative, not exhaustive or mutually
  exclusive; several genes plausibly belong to more than one category and
  are listed once under their most salient role.

---

## Cluster 1 (n=99) — Early upregulation (7 DPI) reversing toward
downregulation by 60 DPI

### Functional groupings (illustrative, from the 99-gene list)

| Category | Genes |
|---|---|
| Fc receptors / phagocytic & myeloid recognition receptors | `Fcgr1, Fcgr3, Fcgr4, Fcgrt, Csf1r, Cx3cr1, Clec5a, Itgb2, Lair1` |
| Toll-like receptors & innate signaling adaptors | `Tlr3, Tlr5, Tlr9, Card9, Casp1` |
| NF-κB / MAPK signal transduction | `Nfkb1, Chuk, Ikbkg, Tbk1, Cebpb, Traf5, Map4k2, Map4k4, Mapk14, Prkcd, Src, Abl1, Btk, Blnk, Lcp2, Ptpn2, Ptpn6` |
| Cytokine / growth-factor / colony-stimulating-factor receptors | `Il6ra, Il6st, Il7r, Il10ra, Il16, Il17ra, Il21r, Ifnar2, Ifngr1, Csf2rb, Csf3r, Csf1r, Gpr183, Ccr5` |
| Lymphocyte-lineage transcription factors | `Batf, Batf3, Ikzf1, Ikzf2, Ikzf4, Pou2f2, Tcf4, Tal1, Nfatc1, Nfatc2, Stat6, Irf5, Irf8` |
| Costimulatory / TNF-receptor-superfamily immune checkpoint molecules | `Cd86, Icosl, Cd81, Cd82, Tnfrsf13b, Tnfrsf14, Tnfrsf17` |
| Complement & antigen-processing machinery | `C1qb, Cfh, H2-Ob, Psmb10, Psmb7, Psmc2` |
| Apoptosis / cell-death regulators | `Bid, Casp1, Casp2, Casp8, Trp53` |
| TGF-β / PDGF signaling | `Tgfbr1, Tgfbr2, Smad3, Pdgfb, Csf1` |
| Other (chemokine, iron handling, misc.) | `Ccl6, Xcl1, Hfe, Cmklr1, Cd164, Cd3eap, Cul9, Rae1, Entpd1, Ski, Zeb1, Ikbkap, Ifngr1, Il7r, Tagap, Nfkb1` |

### What these genes have in common

The dominant, recurring theme across this large and functionally diverse
cluster is **immune-receptor signal transduction machinery** spanning both
innate/myeloid biology (Fc receptors, TLRs, the microglial identity
receptors `Csf1r`/`Cx3cr1`, complement component `C1qb`, NF-κB/MAPK kinase
cascade components) and adaptive/lymphocyte biology (`Batf`/`Batf3`,
`Ikzf1/2/4`, `Nfatc1/2`, costimulatory receptors, TNF-receptor-superfamily
members). Rather than encoding a single effector pathway, this cluster
reads as the **upstream receptor/signaling toolkit** that a cell uses to
detect and respond to cytokine, pattern-recognition, and cell-contact
signals — receptors, adaptors, and transcription factors, more than
terminal effector molecules (e.g., `Nos2`, `Ptgs2`, and inflammatory
chemokines are conspicuously absent here and instead dominate Cluster 3).

### Relation to the temporal pattern (descriptive)

The centroid trajectory (mean logFC +0.78 at 7 DPI → +0.23 at 14 DPI →
−0.51 at 60 DPI) is consistent with **broad induction of immune-receptor
and signal-transduction gene expression during the acute phase, followed
by attenuation and a net decline by the chronic phase**. This pattern —
receptor/signaling-apparatus genes rising early rather than late — is
consistent with what is generally understood as a priming/sensing phase of
an injury response (cells upregulating the machinery needed to detect and
transduce injury/danger signals) preceding a later effector phase. This is
a descriptive association based on gene identity and trajectory shape, not
a causal claim about mechanism.

---

## Cluster 2 (n=4) — Early downregulation converting to sustained
upregulation *(very small cluster; low-confidence pattern)*

Genes: `Bst1, Cd36, Msr1, Tgfbi`

### What these genes have in common

- `Cd36` and `Msr1` (macrophage scavenger receptor 1/CD204) are both
  **scavenger receptors** mediating phagocytic uptake of modified lipids,
  lipoproteins, and cellular debris — canonical markers of a
  phagocytic/clearance-oriented myeloid phenotype.
- `Tgfbi` (TGF-β-induced) encodes a secreted extracellular-matrix-
  associated protein linked to TGF-β signaling and tissue
  remodeling/adhesion.
- `Bst1` (CD157) is an ADP-ribosyl cyclase expressed on myeloid cells,
  implicated in cell adhesion and migration.

### Relation to the temporal pattern

All four genes are below baseline at 7 DPI and above baseline by 14–60
DPI (mean logFC −1.46 → +0.49 → +0.65). The co-occurrence of two scavenger
receptors with a TGF-β-associated remodeling gene is consistent with a
**delayed engagement of phagocytic/debris-clearance and tissue-remodeling
programs** rather than an acute-phase signal. With only 4 genes, this
pattern should be treated as suggestive, not robust.

---

## Cluster 3 (n=65) — Progressive downregulation through the subacute
phase, sharp reversal to strong upregulation by 60 DPI

### Functional groupings

| Category | Genes |
|---|---|
| Complement | `C3, C4a` |
| Chemokines / chemokine receptors | `Ccl2, Ccl22, Ccl8, Ccr2, Cxcl1, Cxcl11, Cxcl12, Cxcr4` |
| MHC class II antigen presentation | `H2-Aa, H2-Ab1, H2-Eb1, Cd74` |
| Classic pro-inflammatory / reactive-microglia effector genes | `Nos2, Ptgs2, Il1b, Cybb, S100a8, S100a9, Trem1, Itgax` |
| Adhesion molecules | `Vcam1, Pecam1, Itgal, Cd44, Fn1, Cd97` |
| Type I/II interferon-stimulated genes | `Ifi204, Ifi35, Ifit2, Ifitm1, Irf3` |
| Death-receptor ligands / cell-cycle arrest | `Tnfsf10, Tnfsf12, Cdkn1a, Cradd` |
| Eicosanoid signaling | `Ptgs2, Ptger4, Ltb4r1` |
| Immunoproteasome | `Psmb9, Psmd7` |
| Other lymphocyte/myeloid markers | `Cd22, Cd24a, Cd274, Cd3d, Cd48, Cd163, Bcl6, Fkbp5, Il13, Il1rl2, Il2rg, Irak3, Jak3, Litaf, Nfil3, Nfkbia, Pdgfrb, Phlpp1, Plaur, Slamf7, Tgfb2, Tlr2, Abcb1a, Defb1` |

### What these genes have in common

This is the cluster most clearly dominated by **canonical pro-inflammatory
and antigen-presenting "reactive microglia/macrophage" effector genes**:
inducible nitric oxide synthase (`Nos2`), cyclooxygenase-2 (`Ptgs2`),
NADPH oxidase (`Cybb`), the S100A8/S100A9 calprotectin alarmin pair, the
full classical MHC class II presentation module (`H2-Aa/Ab1/Eb1` +
invariant chain `Cd74`), complement (`C3`, `C4a`), and a broad
chemokine/chemokine-receptor set (`Ccl2`/MCP-1, `Ccl22`, `Ccl8`, `Cxcl1`,
`Cxcl11`, `Cxcl12`/`Cxcr4`). This combination — effector enzymes, antigen
presentation, complement, and chemokine signaling together — is the
molecular signature most associated in the literature with an activated,
antigen-presenting, pro-inflammatory microglial/macrophage state (broadly
overlapping with what is often termed "disease-associated microglia" or
M1-like activation phenotypes), in contrast to Cluster 1's more
upstream receptor/signaling toolkit.

### Relation to the temporal pattern

The centroid trajectory (mean logFC −0.48 at 7 DPI → −0.91 at 14 DPI →
+1.73 at 60 DPI) shows this canonical inflammatory/antigen-presentation
effector program is **not the dominant acute-phase signal** in this
dataset — if anything it trends slightly below baseline through the
subacute phase — but becomes strongly and broadly induced by the chronic
(60 DPI) timepoint. This is consistent with the general phenomenon,
independently well-documented in the TBI literature, of a **delayed/
chronic neuroinflammatory and antigen-presenting microglial activation
state that persists or emerges long after the acute injury phase**. This
is stated as a pattern consistent with that literature, not as evidence
this dataset demonstrates the same mechanism causally.

---

## Cluster 4 (n=30) — Biphasic/oscillating (mild rise at 7 DPI, dip at
14 DPI, mild rise at 60 DPI)

### Functional groupings

| Category | Genes |
|---|---|
| Antigen presentation / complement | `B2m, C1qa, H2-DMa` |
| Chemokines | `Ccl3, Ccl4, Ccrl2` |
| Interferon / JAK-STAT antiviral signaling | `Bst2, Ifih1, Irf1, Stat1, Jak1` |
| Innate receptors / antigen processing | `Cd14, Trem2, Ctss` |
| Negative-feedback regulators of inflammation | `Socs3, Tnfaip3, Relb` |
| Adhesion | `Icam1, Icam4, Cd9` |
| Other cytokine signaling | `Il18, Il13ra1, Crlf2, Cd34, Cd83, Ets1, Mapkapk2, Plau, Smad5, Stat5b` |

### What these genes have in common

This cluster mixes classic myeloid inflammatory chemokines (`Ccl3`/MIP-1α,
`Ccl4`/MIP-1β), interferon/JAK-STAT antiviral signaling genes
(`Stat1, Jak1, Irf1, Ifih1, Bst2`), and — notably — several well-known
**negative-feedback regulators of inflammatory signaling**: `Socs3`
(suppressor of cytokine signaling), `Tnfaip3`/A20 (a canonical NF-κB brake),
and `Relb` (non-canonical NF-κB). The co-occurrence of activating
chemokine/IFN signaling with these specific inflammation-restraining genes
is notable and distinguishes this cluster from Clusters 1 and 3, which are
dominated by activating/effector genes without a comparable negative-
regulator signature. `Trem2`, a receptor central to microglial homeostatic
and phagocytic function, is also in this group.

### Relation to the temporal pattern

The centroid trajectory (mean logFC +0.34 at 7 DPI → −0.68 at 14 DPI →
+0.13 at 60 DPI) does not show a strong monotonic direction. Given the
mix of activating (chemokines, IFN-stimulated genes) and restraining
(`Socs3`, `Tnfaip3`) genes present, this cluster's oscillating shape is
plausibly consistent with a **homeostatic feedback/regulatory module**
that both drives and dampens inflammatory signaling over time, rather than
a single directional biological program — but given the modest effect
sizes and non-monotonic shape, this interpretation should be held with
more caution than the clearer patterns in Clusters 1 and 3.

---

## Summary table

| Cluster | n | Temporal pattern | Dominant qualitative theme |
|---|---|---|---|
| 1 | 99 | Early up (7 DPI), reversing toward down by 60 DPI | Immune-receptor & signal-transduction machinery (innate + adaptive), upstream of effector response |
| 3 | 65 | Down through 14 DPI, sharp reversal to strong up by 60 DPI | Canonical pro-inflammatory / antigen-presenting reactive-microglia effector program (iNOS, COX-2, MHC-II, complement, chemokines) |
| 4 | 30 | Biphasic/oscillating, no strong net direction | Mixed activating (chemokine/IFN) and negative-feedback (Socs3, Tnfaip3) regulators — plausible homeostatic feedback module |
| 2 | 4 | Early down, converts to sustained up | Scavenger-receptor/phagocytic clearance genes (low-confidence, n=4) |

**Reminder:** none of the above constitutes a statistically validated
enrichment result. It is a transparent, traceable qualitative synthesis
intended to support hypothesis generation, pending real GO/Reactome/KEGG
enrichment run externally (see `07_enrichment_template.R` /
`07_enrichment_template.py`, still valid and unchanged).
