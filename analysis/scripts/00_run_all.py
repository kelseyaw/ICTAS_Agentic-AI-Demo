"""
Master reproducibility entry point. Runs the full pipeline, Steps 1-2-3-4-5/6-7-prep,
in order. Step 7's actual GO/KEGG enrichment is NOT run here (see
results/enrichment/README_enrichment_limitation.md) - this only regenerates
the ready-to-run inputs for it.

Usage (from repository root):
    pip install -r analysis/requirements.txt
    python3 analysis/scripts/00_run_all.py
"""
import runpy
import sys
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPTS_DIR))

PIPELINE = [
    "01_inspect_data.py",
    "02_filter_degs.py",
    "03_volcano_plots.py",
    "04_cross_timepoint_overlap.py",
    "05_longitudinal_clustering.py",
    "06_prepare_enrichment_inputs.py",
]


def main():
    for script in PIPELINE:
        print("\n" + "=" * 70)
        print(f"Running {script}")
        print("=" * 70)
        runpy.run_path(str(SCRIPTS_DIR / script), run_name="__main__")


if __name__ == "__main__":
    main()
