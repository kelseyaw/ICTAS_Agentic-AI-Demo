"""
Shared configuration for the TBI microglia longitudinal DE analysis pipeline.

Data provenance: GSE132809, whole-brain microglia, mouse mTBI/CCI model.
Differential expression statistics were precomputed upstream (limma-style
output: columns adj.P.Val, P.Value, t, logFC, Gene.Name) and are NOT
recomputed by this pipeline.

Timepoint mapping (confirmed with the data owner on 2026-08-12):
    "acute"  file  -> 7  days post-injury (7 DPI)
    "14days" file  -> 14 days post-injury (14 DPI)
    "60days" file  -> 60 days post-injury (60 DPI)
"""

from pathlib import Path

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "data"
RESULTS_DIR = REPO_ROOT / "results"
FIGURES_DIR = REPO_ROOT / "figures"

INPUT_FILES = {
    "7DPI": DATA_DIR / "GSE132809_WholeBrain_Microglia_mTBI_CCI_acute.csv",
    "14DPI": DATA_DIR / "GSE132809_WholeBrain_Microglia_mTBI_CCI_14days.csv",
    "60DPI": DATA_DIR / "GSE132809_WholeBrain_Microglia_mTBI_CCI_60days.csv",
}

# Ordered timepoints (chronological, NOT replicates)
TIMEPOINTS = ["7DPI", "14DPI", "60DPI"]
TIMEPOINT_DAYS = {"7DPI": 7, "14DPI": 14, "60DPI": 60}
TIMEPOINT_LABELS = {"7DPI": "7 DPI", "14DPI": "14 DPI", "60DPI": "60 DPI"}

# ---------------------------------------------------------------------------
# Column mapping (source column names -> analysis roles)
# Determined by direct inspection of the input files (Step 1). Do not assume;
# these are the verbatim column names found in the CSVs.
# ---------------------------------------------------------------------------
COL_GENE = "Gene.Name"
COL_LOGFC = "logFC"
COL_PADJ = "adj.P.Val"
COL_PVAL = "P.Value"
COL_TSTAT = "t"

# ---------------------------------------------------------------------------
# Significance criteria (fixed; must not be silently changed)
# ---------------------------------------------------------------------------
PADJ_THRESHOLD = 0.05
LOGFC_THRESHOLD = 0.263  # applied as |logFC| >= 0.263

# ---------------------------------------------------------------------------
# Colorblind-friendly palette (Okabe-Ito)
# ---------------------------------------------------------------------------
COLOR_UP = "#D55E00"      # vermillion
COLOR_DOWN = "#0072B2"    # blue
COLOR_NS = "#B0B0B0"      # neutral grey
COLOR_ALLTHREE = "#009E73"  # bluish green
PALETTE_OKABE_ITO = [
    "#E69F00", "#56B4E9", "#009E73", "#F0E442",
    "#0072B2", "#D55E00", "#CC79A7", "#000000",
]

RANDOM_SEED = 0
