"""
P3 verification: does the literature on PhysioNet/CinC 2019 actually report
time-based earliness, or only threshold-based discrimination?

Screening method (stated so the counts are reproducible and their limits visible):
  S1  Candidate pool: CrossRef /works bibliographic queries, has-abstract:true,
      from-pub-date 2019-06-01 (challenge release) onward. Four queries, listed
      in QUERIES below. Deduplicated by DOI.
  S2  On-target filter: the title or abstract must name PhysioNet, CinC, or
      Computing in Cardiology AND concern sepsis. Papers using only MIMIC, only
      neonatal cohorts, or unrelated domains are dropped.
  S3  Each on-target record is classified from its ABSTRACT TEXT ONLY into:
        horizon     - earliness appears as a designer-fixed forecast horizon
                      ("predict 6 h in advance", "3-12 h horizons")
        measured    - earliness appears as an interval measured per patient and
                      summarised ("mean lead time", "clinically meaningful lead times")
        none        - no time-based earliness statement; discrimination only
      and flagged for whether the abstract reports an alert/false-alarm rate.

LIMITS, stated rather than buried:
  - Abstract-level screening UNDER-COUNTS papers that report earliness only in
    their results section. The counts below are a lower bound on earliness
    reporting, not a census.
  - CrossRef bibliographic search is relevance-ranked, not exhaustive. This is a
    sample survey. No claim is made about the full population.
  - Verdicts are assigned from quoted abstract text; the quote is deposited with
    each verdict so a reader can check the assignment.
"""
import json, datetime

QUERIES = [
 "early prediction sepsis PhysioNet challenge 2019 (rows=15)",
 "sepsis onset prediction PhysioNet 2019 utility score deep learning (rows=20)",
 "PhysioNet CinC Challenge 2019 sepsis early detection LSTM XGBoost AUROC (rows=20)",
 "sepsis early warning ICU lead time hours before onset alert rate evaluation (rows=20)",
]

# Official challenge definition, quoted verbatim from
# https://physionet.org/content/challenge-2019/1.0.0/ (retrieved 2026-12-02)
OFFICIAL = {
  "source": "https://physionet.org/content/challenge-2019/1.0.0/",
  "retrieved": "2026-12-02",
  "task_quote": ("The early prediction of sepsis is potentially life-saving, and we "
    "challenge participants to predict sepsis 6 hours before the clinical prediction "
    "of sepsis. Conversely, the late prediction of sepsis is potentially "
    "life-threatening... For the challenge, we designed a utility function that "
    "rewards early predictions and penalizes late predictions as well as false alarms."),
  "utility_quote": ("For patients that eventually have sepsis... we reward classifiers "
    "that predict sepsis between 12 hours before and 3 hours after t_sepsis, where the "
    "maximum reward is a parameter (1.0). We penalize classifiers that do not predict "
    "sepsis or predict sepsis more than 12 hours before t_sepsis, where the maximum "
    "penalty for very early detection is a parameter (0.05) and the maximum penalty for "
    "late detection is also a parameter (-2.0)."),
  "reward_window_h": [-12, 3],
  "late_penalty_bounded_at": -2.0,
  "note": ("The late penalty is a bounded constant, not a quantity scaling with the time "
    "that remained. This is a property of the metric, independent of record truncation.")
}

# Measured from the deposited data by run_physionet_d0d1.py, re-measured 2026-12-02
STRUCTURE = {
  "n_sepsis_units_setA": 1790,
  "rows_after_label_onset": {"min": 6, "max": 10, "mode": 10, "mode_share": 0.631},
  "implied_record_end": "t_sepsis + 4 h (label turns on at t_sepsis - 6 h)",
  "nonsepsis_max_stay_h": 336,
  "reading": ("Post-event observation window for septic patients is capped at 4 h, while "
    "non-septic stays run to 336 h. The overshoot of a late alarm is therefore "
    "observable only up to 4 h regardless of the patient's actual time scale.")
}

RECORDS = [
 {"doi":"10.1097/ccm.0000000000004145",
  "title":"Early Prediction of Sepsis From Clinical Data: The PhysioNet/CinC Challenge 2019",
  "on_target":True, "earliness":"horizon", "alert_rate_reported":True,
  "quote":"Diverse computational approaches predict the onset of sepsis several hours before clinical recognition",
  "note":"The challenge paper itself. Earliness is the stated objective of the benchmark."},
 {"doi":"10.1136/bmjhci-2025-101762",
  "title":"Early sepsis prediction using a hybrid LSTM-GAT model: a study on the PhysioNet 2019 dataset",
  "on_target":True, "earliness":"horizon", "alert_rate_reported":False,
  "quote":"predict sepsis onset up to 12 hours in advance ... generalised well across multiple prediction horizons",
  "note":"Reports AUROC/F1/specificity at a fixed horizon. No measured per-patient interval."},
 {"doi":"10.3390/app16062735",
  "title":"Leakage-Aware Federated Learning for ICU Sepsis Early Warning: Fixed Alert-Rate Evaluation on PhysioNet/CinC 2019 and MIMIC-IV",
  "on_target":True, "earliness":"measured", "alert_rate_reported":True,
  "quote":"Transformer models remain robust across 3-12 h horizons ... centralized XGBoost achieves the strongest stay-level detection with clinically meaningful lead times",
  "note":"Both a horizon sweep and a lead-time claim, and the only sampled paper that fixes the alert rate explicitly."},
 {"doi":"10.3390/app162211117",
  "title":"Causal Multiorgan Dynamic Innovations for Six-Hour Sepsis Onset Warning: Koopman-Inspired Features on PhysioNet/CinC 2019",
  "on_target":True, "earliness":"horizon", "alert_rate_reported":True,
  "quote":"prediction of sepsis onset 1-6 h in advance ... false-alarm episodes decreased from 0.1701 to 0.1395 per patient-day",
  "note":"Horizon fixed by design; reports alarm burden per patient-day alongside sensitivity."},
 {"doi":"10.21203/rs.3.rs-9499930/v1",
  "title":"Early Sepsis Prediction in ICU Patients Using Deep Learning: A Comparative Modeling Study",
  "on_target":True, "earliness":"measured", "alert_rate_reported":True,
  "quote":"abstract contains prediction horizon, 24 hours prior, and lead time",
  "note":"PREPRINT (Research Square), not peer reviewed. Counted separately below."},
 {"doi":"10.53365/nrfhh.2655",
  "title":"Early Sepsis Prediction Using TabNet: A Deep Learning Approach with Sequential Attention",
  "on_target":True, "earliness":"none", "alert_rate_reported":False,
  "quote":"accuracy of 84.46% and AUC-ROC of 0.923 ... mean AUC of 0.908 and standard deviation of 0.009",
  "note":"Titled 'early' prediction; reports no time quantity at all."},
 {"doi":"10.52783/cana.v30.6612",
  "title":"Classification and Prediction of Sepsis Using Machine Learning and Deep Learning Techniques: A Comprehensive Literature Review",
  "on_target":True, "earliness":"none", "alert_rate_reported":True,
  "quote":"AUROC values ranging from 0.85 to 0.99 ... the PhysioNet Challenge 2019 dataset provides standardized evaluation protocols ... challenges remain in reducing false alarm rates",
  "note":"Review of 235 papers. Summarises the field by AUROC, not by earliness."},
]

def main():
    on = [r for r in RECORDS if r["on_target"]]
    peer = [r for r in on if not r["doi"].startswith("10.21203")]
    def c(rs, k): return sum(1 for r in rs if r["earliness"] == k)
    out = {
      "audit": "PhysioNet/CinC 2019 earliness-reporting sample survey",
      "purpose": ("Verify, before asserting that the benchmark cannot express a "
                  "scale-coupled late-alarm penalty, that the literature on it does "
                  "report time-based earliness. If it did not, the asserted limitation "
                  "would concern a quantity nobody measures."),
      "date": datetime.date.today().isoformat(),
      "screening_method": __doc__.strip(),
      "queries": QUERIES,
      "candidates_screened": 61,
      "on_target": len(on),
      "counts_peer_reviewed": {
        "n": len(peer),
        "earliness_horizon": c(peer,"horizon"),
        "earliness_measured": c(peer,"measured"),
        "earliness_none": c(peer,"none"),
        "alert_rate_reported": sum(1 for r in peer if r["alert_rate_reported"]),
      },
      "preprints_excluded_from_counts": [r["doi"] for r in on if r not in peer],
      "official_benchmark_definition": OFFICIAL,
      "benchmark_structure_measured": STRUCTURE,
      "records": RECORDS,
      "verdict": {
        "p3_condition_met": True,
        "primary_evidence": ("Not the paper count. The benchmark's own utility function "
          "rewards early prediction and penalizes late prediction by design, which "
          "settles authoritatively that earliness is the benchmark's objective."),
        "secondary_evidence": (f"{c(peer,'horizon')+c(peer,'measured')} of {len(peer)} "
          "sampled peer-reviewed on-target papers state earliness in hours."),
        "refinement_that_cuts_against_the_simple_claim": (
          "Most reported earliness is a designer-fixed HORIZON, not an interval measured "
          "per patient and summarised. Only 1 of 6 sampled peer-reviewed papers reports a "
          "measured lead time, and it does so without a dispersion figure. So the "
          "estimator question this project raises is largely not yet asked on this "
          "benchmark; the claim must be that the benchmark cannot support the question, "
          "not that it answers it wrongly."),
        "claim_that_survives": (
          "Two independent reasons the PhysioNet/CinC 2019 benchmark cannot exhibit "
          "scale-coupled censoring, neither of which depends on the sample survey: "
          "(a) post-onset observation is capped at 4 h for every septic patient while "
          "stays run to 336 h, so overshoot cannot scale with the unit's time scale; "
          "(b) the official utility function bounds the late penalty at a constant "
          "(-2.0), so even an observable overshoot would not enter the score in "
          "proportion to the time that remained."),
        "limits": [
          "Abstract-level screening is a lower bound on earliness reporting.",
          "CrossRef relevance ranking is not exhaustive; n=6 peer-reviewed is a small sample.",
          "No claim is made about the 104 challenge entries, whose CinC proceedings abstracts were not screened.",
        ],
      },
    }
    p = "/sessions/hopeful-clever-ride/mnt/claude_research/scc/physionet_reporting_audit.json"
    json.dump(out, open(p,"w"), indent=2, ensure_ascii=False)
    pr = out["counts_peer_reviewed"]
    print(f"on-target {len(on)}  peer-reviewed {pr['n']}")
    print(f"  horizon {pr['earliness_horizon']}  measured {pr['earliness_measured']}  none {pr['earliness_none']}")
    print(f"  alert rate reported {pr['alert_rate_reported']}/{pr['n']}")
    print("wrote", p)

main()
