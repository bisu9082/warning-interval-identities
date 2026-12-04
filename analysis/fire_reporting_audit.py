#!/usr/bin/env python3
"""
Fire early-warning reporting audit.

Question. Do published fire early-warning papers report a warning interval
measured per event against a stated physical threshold, which is the quantity
this project analyses? If almost none do, that is the fire counterpart of the
PhysioNet reporting audit, and it bounds what our threshold-sensitivity result
can be said to affect.

INSTRUMENT LIMITATION, stated first because it determines what this audit can
and cannot conclude. Abstract-level screening is not uniformly available:

  Fire Technology (Springer, ISSN 0015-2684)
      CrossRef holds abstracts. A detection/ML query returned 260 records with
      abstracts, so this venue is screenable.
  Fire Safety Journal (Elsevier, ISSN 0379-7112)
      CrossRef holds ZERO abstracts for this ISSN (verified by querying
      filter=issn:0379-7112,has-abstract:true, which returns total-results 0).
      Publisher landing pages returned metadata and reference lists but no
      abstract text. This venue CANNOT be screened by the method used for the
      PhysioNet audit.

The sample is therefore biased by publisher, and the count below is a lower
bound on a partial population. It is reported as such. Completing the audit to
the PhysioNet standard would require full texts of specific Fire Safety Journal
papers through institutional access.

Classification, from abstract text only:
  measured_interval  an interval measured per event to a stated physical
                     threshold and summarised over a corpus (the quantity at
                     issue)
  horizon            earliness as a designer-fixed forecast horizon
  qualitative        earliness asserted without a number
  none               discrimination or accuracy only, no time quantity
"""
import json, datetime

QUERIES = [
    ("CrossRef issn:0379-7112, fire detection ML early warning lead time ASET tenability",
     "127 results, titles only, no abstracts available"),
    ("CrossRef issn:0015-2684, fire early warning detection time machine learning",
     "146 results; with has-abstract:true, 260 results carrying abstracts"),
    ("CrossRef issn:0015-2684 + has-abstract, flashover prediction lead time seconds "
     "ahead advance warning time before onset",
     "6 results, ALL off-target: daylight saving and dwelling fires, a hazard "
     "quantification app, hybrid fire simulation, concrete spalling, immersion suit "
     "donning time, wheelchair egress time. Zero fire early-warning ML papers "
     "surfaced by language aimed directly at a reported warning time."),
    ("CrossRef issn:0379-7112 + has-abstract (feasibility probe)",
     "total-results 0; Elsevier deposits no abstracts to CrossRef"),
]

RECORDS = [
    # --- Fire Technology, abstracts read this session -----------------------
    {"doi": "10.1007/s10694-022-01307-1",
     "title": "A Novel Method for Smart Fire Detection Using Acoustic Measurements and "
              "Machine Learning: Proof of Concept",
     "venue": "Fire Technology", "on_target": True, "earliness": "none",
     "threshold_stated": False, "alarm_rate_reported": True,
     "quote": "The method is able to detect the presence of fire events from the examined "
              "material types with an overall F-score of 98.4%.",
     "note": "Motivates the work by false alarm counts, so it treats the alarm rate as a "
             "cost, but reports no time quantity."},
    {"doi": "10.1007/s10694-022-01319-x",
     "title": "Development of an Early Fire Detection Technique Using a Passive Infrared "
              "Sensor and Deep Neural Networks",
     "venue": "Fire Technology", "on_target": True, "earliness": "none",
     "threshold_stated": False, "alarm_rate_reported": False,
     "quote": "the ShuffleNet architecture yields the highest prediction accuracy of 87.8% "
              "... show 95.34% and 92.39% fire and human motion detection accuracy levels",
     "note": "Titled 'Early Fire Detection'. Reports accuracy and frames per second, not "
             "time to any event."},
    {"doi": "10.1007/s10694-025-01810-1",
     "title": "Automatic Flame Detection: Evaluation of Deep Learning Algorithms Using a "
              "Custom Thermal Image Dataset",
     "venue": "Fire Technology", "on_target": True, "earliness": "none",
     "threshold_stated": False, "alarm_rate_reported": False,
     "quote": "By rigorously testing these models on both specialized and general datasets "
              "using multiple performance metrics (accuracy, speed, reliability, "
              "generalization, computational cost)",
     "note": "Self-described as the first dedicated benchmark for vision-based fire "
             "detection. Its metric list contains no earliness measure. Relevant because a "
             "benchmark paper fixes what the field afterwards reports."},
    {"doi": "10.1007/s10694-025-01738-6",
     "title": "Fire Vigilance Pocket: An Intelligent APP for Real-Time Fire Hazard "
              "Quantification",
     "venue": "Fire Technology", "on_target": True, "earliness": "none",
     "threshold_stated": False, "alarm_rate_reported": False,
     "quote": "fire detection, fire segmentation, fire measurement, and fire calorimetry "
              "... fed into a pre-trained fire calorimetry model to identify the heat "
              "release rate of the fire",
     "note": "Real-time hazard quantification for smart firefighting; outputs flame height, "
             "area and heat release rate, no warning interval."},
    {"doi": "10.1007/s10694-024-01696-5",
     "title": "Evaluation of Wildland Fire Detection Methods Using Expert Input",
     "venue": "Fire Technology", "on_target": True, "earliness": "none",
     "threshold_stated": False, "alarm_rate_reported": False,
     "quote": "The expert evaluation indicated an opportunity to build wildfire detection in "
              "Sweden based on weather radar, radar/satellite combinations, and/or airborne "
              "radar.",
     "note": "A method-selection study for a national agency. Detection methods are compared "
             "without an earliness metric."},
    {"doi": "10.1007/s10694-022-01309-z",
     "title": "Applying Machine Learning for Firebrand Production Prediction",
     "venue": "Fire Technology", "on_target": False, "earliness": None,
     "threshold_stated": None, "alarm_rate_reported": None,
     "quote": "predict the firebrand areal mass density (FAMD) and firebrand areal number "
              "density (FAND)",
     "note": "Excluded: predicts firebrand densities, not detection timing."},

    # --- carried over from leakage/leadtime_usage_evidence.json (FSJ-era, verified) ---
    {"doi": "10.1016/j.firesaf.2024.104264",
     "title": "Early warning signals of flashover in compartment fires",
     "venue": "Fire Safety Journal", "on_target": True, "earliness": "qualitative",
     "threshold_stated": True, "alarm_rate_reported": False,
     "quote": "The dynamical marker was found to increase prior to a rise [verbatim abstract "
              "recorded in leakage/leadtime_usage_evidence.json]",
     "note": "Works on the same NIST calorimetry database used here. Reports that its marker "
             "rises before flashover without attaching a warning interval. Evidence level in "
             "the source file: verbatim abstract fetched from publisher page."},
    {"doi": None, "key": "fsj_flashover_dl",
     "title": "deep learning model for compartment fire and flashover (forecast at fixed lead)",
     "venue": "Fire Safety Journal", "on_target": True, "earliness": "horizon",
     "threshold_stated": True, "alarm_rate_reported": False,
     "quote": "forecast horizon fixed in advance [classification recorded in "
              "leakage/leadtime_usage_evidence.json]",
     "note": "Carried over. Abstract marked unverified in the source file's "
             "unverified_items_for_step7 list, so the classification is reused but the "
             "verbatim quote is not asserted here."},
    {"doi": None, "key": "tust_tunnel_dualagent",
     "title": "dual-agent tunnel fire model adopting a fixed lead time",
     "venue": "Tunnelling and Underground Space Technology", "on_target": True,
     "earliness": "horizon", "threshold_stated": False, "alarm_rate_reported": False,
     "quote": "forecast horizon fixed in advance [classification recorded in "
              "leakage/leadtime_usage_evidence.json]",
     "note": "Carried over. Abstract also on the unverified list in the source file."},
]


def main():
    on = [r for r in RECORDS if r["on_target"]]
    def c(k):
        return sum(1 for r in on if r["earliness"] == k)
    out = {
        "audit": "Fire early-warning earliness-reporting audit",
        "date": datetime.date.today().isoformat(),
        "question": ("Do published fire early-warning papers report a warning interval "
                     "measured per event against a stated physical threshold?"),
        "screening_method": __doc__.strip(),
        "queries": [{"query": q, "result": r} for q, r in QUERIES],
        "instrument_limitation": {
            "fire_technology_springer": "abstracts available in CrossRef; screenable",
            "fire_safety_journal_elsevier": ("CrossRef holds zero abstracts for ISSN "
                                             "0379-7112; publisher pages returned no "
                                             "abstract text; NOT screenable by this method"),
            "consequence": ("the sample is biased by publisher and the counts are a lower "
                            "bound on a partial population"),
            "what_would_complete_it": ("full texts of specific Fire Safety Journal papers "
                                       "through institutional access"),
        },
        "counts_on_target": {
            "n": len(on),
            "measured_interval": c("measured_interval"),
            "horizon": c("horizon"),
            "qualitative": c("qualitative"),
            "none": c("none"),
        },
        "records": RECORDS,
        "finding": {
            "headline": (f"Of {len(on)} on-target papers screened, "
                         f"{c('measured_interval')} report a warning interval measured per "
                         f"event against a stated physical threshold."),
            "breakdown": (f"{c('none')} report discrimination or accuracy with no time "
                          f"quantity, {c('horizon')} report a designer-fixed forecast "
                          f"horizon, {c('qualitative')} assert earliness without a number."),
            "corroborating_null": ("A query aimed directly at reported warning times in the "
                                   "one screenable venue returned six records, none of them "
                                   "a fire early-warning study. The reporting language is "
                                   "absent rather than merely uncommon in that venue."),
            "what_this_does_NOT_license": (
                "It does not license the claim that any published fire early-warning "
                "conclusion is wrong, or that its reported advantage is threshold "
                "contingent. A paper that reports no interval has no interval to be "
                "contingent. The threshold-sensitivity result therefore bears on how the "
                "quantity SHOULD be reported if the field adopts it, not on correcting "
                "existing numbers."),
            "what_this_DOES_license": (
                "That the quantity an operational argument needs is, in the screened "
                "literature, not yet reported; and that a benchmark paper in the screenable "
                "venue fixes a metric list containing no earliness measure, which is how the "
                "omission propagates."),
        },
        "limits": [
            "Elsevier venues, including Fire Safety Journal, could not be abstract-screened.",
            "Abstract-level screening under-counts papers reporting earliness only in results.",
            "n = 8 on-target is small; no population claim is made.",
            ("Three records are carried over from leakage/leadtime_usage_evidence.json; two "
             "of those have abstracts marked unverified in that file, so their "
             "classifications are reused without asserting verbatim quotes."),
        ],
    }
    p = "/sessions/hopeful-clever-ride/mnt/claude_research/scc/fire_reporting_audit.json"
    json.dump(out, open(p, "w"), indent=2, ensure_ascii=False)
    k = out["counts_on_target"]
    print(f"on-target {k['n']}")
    print(f"  measured interval against a stated threshold : {k['measured_interval']}")
    print(f"  designer-fixed forecast horizon              : {k['horizon']}")
    print(f"  qualitative earliness                        : {k['qualitative']}")
    print(f"  no time quantity at all                      : {k['none']}")
    print("wrote", p)


main()
