#!/usr/bin/env python3
"""Generate the two LaTeX tables from deposited results.

Table 1  the three benchmarks: reach ratio, post-event observation, and how
         units without a reference are scored
Table 2  the full factorial, 8 configurations x 4 estimators, over all events
         and over H, with the span and estimator channel for each scope

Run from the scc directory:
    cd scc && python3 table_ress/make_tables.py
"""
import json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "latex_ress"
hr = json.load(open(ROOT / "h_restricted.json"))
hb = json.load(open(ROOT / "h_bundle.json"))
pn = json.load(open(ROOT / "physionet_reporting_audit.json"))

assert hr["reproduction_passed"], "Omega column must reproduce the deposited factorial"

# ---------------------------------------------------------------- Table 1
def pick(tag):
    hits = [r for r in hb["B3_reach_ratio"]["rows"] if tag in r["benchmark"]]
    assert len(hits) == 1, f"expected one row for {tag}, got {len(hits)}"
    return hits[0]
fire, cm, physio = pick("NIST Fire"), pick("C-MAPSS"), pick("PhysioNet")
st = pn["benchmark_structure_measured"]
ob = pn["official_benchmark_definition"]

t1 = r"""\begin{table}[!htbp]
\centering
\caption{Three benchmarks adjacent to the problem, characterised by the two
properties that determine whether either channel can appear in them. A unit
without a reference produces a substituted reference only if the benchmark
enters it into the same average; a benchmark avoids that either by having a
reach ratio of one or by scoring such units on a separate branch. Post-event
observation determines whether the overshoot of a late alarm is recorded at all.}
\label{tab:benchmarks}
\footnotesize
\setlength{\tabcolsep}{4pt}
\resizebox{\textwidth}{!}{%
\begin{tabular}{@{}lllll@{}}
\toprule
Benchmark & Unit & Reach ratio $w_H$ & Post-event observation & Units without a reference \\
\midrule
NIST FCD & fire test & """ + f"{fire['ratio_H_over_omega']:.4f} ({fire['n_H']}/{fire['n_omega']})" + r""" & to the end of the record & given the record end \\
(this corpus) & & & & as a substituted reference \\[3pt]
C-MAPSS & engine & """ + f"{cm['ratio_H_over_omega']:.4f} ({cm['n_H']}/{cm['n_omega']})" + r""" & none: the record ends & none exist \\
(train) & & & at the event & \\[3pt]
PhysioNet/CinC & ICU stay & """ + f"{physio['ratio_H_over_omega']:.4f} ({physio['n_H']}/{physio['n_omega']})" + r""" & at most """ + f"{st['rows_after_label_onset']['max'] - 6}" + r"""~h past onset, & scored on a separate \\
2019 (set A) & & (1.0 within the & """ + f"{st['rows_after_label_onset']['mode_share']:.3f}" + r""" of affected units & false-alarm branch \\
 & & affected cohort) & at that maximum & \\
\bottomrule
\end{tabular}}

\vspace{2pt}
\footnotesize
Unaffected stays in the clinical benchmark run to """ + f"{st['nonsepsis_max_stay_h']}" + r"""~h. Its official
scoring function bounds the penalty for a late prediction at a constant
(""" + f"{ob['late_penalty_bounded_at']}" + r"""), independent of the time that remained.
\end{table}
"""

# ---------------------------------------------------------------- Table 2
KEYS = ["L_fT_rel", "L_fT_fix", "L_sc_rel", "L_sc_fix",
        "A_fT_rel", "A_fT_fix", "A_sc_rel", "A_sc_fix"]
LAB = {"L": "normalised", "A": "absolute", "fT": "fraction", "sc": "elapsed",
       "rel": "37 fractions", "fix": "60 s clock"}
ESTS = ["E1", "E2", "E3", "E4"]

body = []
for k in KEYS:
    r, f, g = k.split("_")
    om = hr["cells"][k]["omega"]
    hh = hr["cells"][k]["H"]
    cells = " & ".join(f"{om[e]['delta']:.1f}" for e in ESTS)
    cellsH = " & ".join(f"{hh[e]['delta']:.1f}" for e in ESTS)
    body.append(f"{LAB[r]} & {LAB[f]} & {LAB[g]} & {cells} & {cellsH} \\\\")

so, sh = hr["summary_omega"], hr["summary_H"]
t2 = r"""\begin{table}[!htbp]
\centering
\caption{The full factorial. Each row is one configuration of the three protocol
choices; each of the eight right-hand columns is a reported difference in
seconds between the temporal and the static representation, positive where the
temporal one is reported as earlier. The left block averages over all 160
events, the right block over the 74 that reach the tenability threshold. Alert
times are identical throughout; only the summary and the set it is taken over
change.}
\label{tab:factorial}
\footnotesize
\setlength{\tabcolsep}{4.5pt}
\resizebox{\textwidth}{!}{%
\begin{tabular}{@{}lll rrrr rrrr@{}}
\toprule
\multicolumn{3}{c}{Configuration} &
\multicolumn{4}{c}{All events ($n$ = 160)} &
\multicolumn{4}{c}{Events in $H$ ($n$ = 74)} \\
\cmidrule(lr){1-3}\cmidrule(lr){4-7}\cmidrule(lr){8-11}
C1 grid & C2 axis & C3 schedule &
$E_1$ & $E_2$ & $E_3$ & $E_4$ & $E_1$ & $E_2$ & $E_3$ & $E_4$ \\
\midrule
""" + "\n".join(body) + r"""
\midrule
\multicolumn{3}{@{}l}{Span of the 32 values} &
\multicolumn{4}{c}{""" + f"{so['span']:.1f}" + r"""~s} &
\multicolumn{4}{c}{""" + f"{sh['span']:.1f}" + r"""~s} \\
\multicolumn{3}{@{}l}{Estimator channel, $E_1 - E_2$} &
\multicolumn{4}{c}{""" + f"{so['estimator_channel_E1_minus_E2']:.1f}" + r"""~s} &
\multicolumn{4}{c}{""" + f"{sh['estimator_channel_E1_minus_E2']:.1f}" + r"""~s} \\
\multicolumn{3}{@{}l}{Cells favouring the temporal representation} &
\multicolumn{4}{c}{""" + f"{so['cells_favouring_temporal']}" + r""" of 32} &
\multicolumn{4}{c}{""" + f"{sh['cells_favouring_temporal']}" + r""" of 32} \\
\bottomrule
\end{tabular}}
\end{table}
"""

(OUT / "tab_benchmarks.tex").write_text(t1)
(OUT / "tab_factorial.tex").write_text(t2)
vals = {
    "table1": {"fire": fire["ratio_H_over_omega"], "cmapss": cm["ratio_H_over_omega"],
               "physionet": physio["ratio_H_over_omega"],
               "physio_max_h_past_onset": st["rows_after_label_onset"]["max"] - 6,
               "physio_mode_share": st["rows_after_label_onset"]["mode_share"],
               "nonsepsis_max_stay_h": st["nonsepsis_max_stay_h"],
               "late_penalty_bound": ob["late_penalty_bounded_at"]},
    "table2": {"span_omega": so["span"], "span_H": sh["span"],
               "channel_omega": so["estimator_channel_E1_minus_E2"],
               "channel_H": sh["estimator_channel_E1_minus_E2"],
               "favour_omega": so["cells_favouring_temporal"],
               "favour_H": sh["cells_favouring_temporal"]},
}
json.dump(vals, open(ROOT / "table_ress" / "table_values.json", "w"), indent=2)
print("wrote", OUT / "tab_benchmarks.tex")
print("wrote", OUT / "tab_factorial.tex")
print(f"  Table 1 reach ratios: fire {fire['ratio_H_over_omega']}, "
      f"C-MAPSS {cm['ratio_H_over_omega']}, PhysioNet {physio['ratio_H_over_omega']}")
print(f"  Table 2 span: Omega {so['span']} s, H {sh['span']} s; "
      f"channel {so['estimator_channel_E1_minus_E2']} / {sh['estimator_channel_E1_minus_E2']} s")
