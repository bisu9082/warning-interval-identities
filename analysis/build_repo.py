#!/usr/bin/env python3
"""Assemble the public repository package for the RESS manuscript.

What goes in: every script that produces a number in the paper, every deposited
result file those scripts write, the derived arrays needed to re-run the
analysis without the raw sources, the quantity dictionary and its checker, and
the figures.

What stays out: raw third-party data. The NIST calorimetry records, the
PhysioNet/CinC 2019 training set and the C-MAPSS partitions are distributed by
their providers under their own terms, two of them behind credentialing, and are
not redistributed here. The derived arrays that the analysis actually consumes
are included instead, so the pipeline runs end to end from this repository.

Run from the scc directory:
    cd scc && python3 build_repo.py
"""
import json, shutil, hashlib
from pathlib import Path

SCC = Path(__file__).resolve().parent
FN2 = SCC.parent / "firenose2"
OUT = SCC / "upload" / "repo_scc"

SUBDIRS = ("analysis", "figures", "tables", "results", "arrays", "dictionary",
           "docs", "manuscript")

# Clear only the content directories. Once the package has been published the
# directory is a git working tree, and removing it wholesale would take .git
# with it.
for d in SUBDIRS:
    if (OUT / d).exists():
        shutil.rmtree(OUT / d)
for d in SUBDIRS:
    (OUT / d).mkdir(parents=True, exist_ok=True)

manifest = []


def put(src, sub, note):
    src = Path(src)
    if not src.exists():
        return False
    dst = OUT / sub / src.name
    shutil.copy2(src, dst)
    h = hashlib.sha256(dst.read_bytes()).hexdigest()[:16]
    manifest.append({"path": f"{sub}/{src.name}", "bytes": dst.stat().st_size,
                     "sha256_16": h, "note": note})
    return True


# --- analysis scripts ----------------------------------------------------
for p in sorted((FN2 / "leakage").glob("*.py")):
    put(p, "analysis", "factorial and composite pipelines, fire corpus")
for name, note in (("scc_diagnostic.py", "domain-agnostic D1/D2 diagnostic"),
                   ("run_fire_reference.py", "fire D1/D2 reference values"),
                   ("fire_scale_revisit.py", "time-scale variants on the fire corpus"),
                   ("run_cmapss_d1.py", "C-MAPSS D1"),
                   ("check_cmapss_alt.py", "C-MAPSS alternative time scales"),
                   ("run_physionet_d0d1.py", "PhysioNet D0/D1"),
                   ("h_restricted.py", "H-restricted re-aggregation, with reproduction gate"),
                   ("h_bundle.py", "size-matched control, four-way categories, reach ratios"),
                   ("fed_threshold_sweep.py", "tenability threshold sweep, with reproduction gate"),
                   ("physionet_reporting_audit.py", "earliness-reporting audit, clinical"),
                   ("fire_reporting_audit.py", "earliness-reporting audit, fire"),
                   ("build_repo.py", "this assembler")):
    put(SCC / name, "analysis", note)

# --- figures and tables --------------------------------------------------
put(SCC / "figure_ress" / "ressstyle.py", "figures", "shared style and palette")
for p in sorted((SCC / "figure_ress").glob("make_fig*.py")):
    put(p, "figures", "figure generator")
for p in sorted((SCC / "figure_ress").glob("*.pdf")):
    put(p, "figures", "figure, vector")
for p in sorted((SCC / "figure_ress").glob("fig*_values.json")):
    put(p, "results", "values quoted in the figure and its caption")
put(SCC / "table_ress" / "make_tables.py", "tables", "table generator")
put(SCC / "table_ress" / "table_values.json", "results", "values quoted in the tables")

# --- deposited results ---------------------------------------------------
for p in sorted(SCC.glob("*.json")):
    put(p, "results", "deposited result")
for p in sorted((FN2 / "leakage").glob("*.json")):
    put(p, "results", "deposited result, fire pipelines")
put(FN2 / "Step4" / "experiment_summary.json", "results",
    "composite pipeline summary")

# --- derived arrays ------------------------------------------------------
put(FN2 / "leakage" / "abs_arrays.npz", "arrays",
    "resampled channels, durations, reference times, reach flags")
put(FN2 / "leakage" / "legacy_probe.npz", "arrays",
    "per-event signed intervals, composite configuration, seed 0")
for p in sorted((FN2 / "leakage").glob("tc_*.npz")):
    put(p, "arrays", "alert times per seed per event, one factorial cell")
for n in ("X.npy", "y.npy", "dur.npy"):
    put(FN2 / "Step4" / n, "arrays", "composite pipeline input")

# --- dictionary and checker ---------------------------------------------
put(SCC / "QUANTITY_DICTIONARY.md", "dictionary",
    "definition, denominator set, seed and pipeline convention for every value")
put(SCC / "check_dictionary.py", "dictionary",
    "re-reads every dictionary value from its source and fails on disagreement")

# --- docs ----------------------------------------------------------------
for n, note in (("ref_verification_log_ress.md", "reference verification record"),
                ("RESS_SCOPE_PANEL.md", "scope decisions and their basis"),
                ("TARGET_DECISION.md", "venue decision record"),
                ("RELATION_TO_FSJ.md", "relation to the earlier fire-safety manuscript")):
    put(SCC / n, "docs", note)

# --- manuscript sources --------------------------------------------------
for p in sorted((SCC / "latex_ress").glob("*.tex")):
    put(p, "manuscript", "manuscript source")
put(SCC / "latex_ress" / "myref_ress.bib", "manuscript", "bibliography")
# The .tex files reference figures as figures/FigN_*.pdf relative to the
# manuscript directory, so the package carries a copy there as well. Without it
# the deposited sources do not compile from the archive as laid out.
(OUT / "manuscript" / "figures").mkdir(parents=True, exist_ok=True)
for p in sorted((SCC / "latex_ress" / "figures").glob("*.pdf")):
    put(p, "manuscript/figures", "figure as referenced by the manuscript source")

total = sum(m["bytes"] for m in manifest)
json.dump({"files": len(manifest), "total_bytes": total,
           "total_mb": round(total / 1048576, 1), "entries": manifest},
          open(OUT / "MANIFEST.json", "w"), indent=2)

print(f"assembled {len(manifest)} files, {total/1048576:.1f} MB -> {OUT}")
for d in sorted(p.name for p in OUT.iterdir() if p.is_dir()):
    n = len(list((OUT / d).iterdir()))
    sz = sum(f.stat().st_size for f in (OUT / d).iterdir()) / 1048576
    print(f"  {d:12s} {n:3d} files  {sz:6.1f} MB")
