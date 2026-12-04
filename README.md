# Two identities govern a reported warning interval

Code, deposited results and derived arrays for the manuscript *Two identities
govern a reported warning interval: the estimator and the set it is averaged
over*, submitted to Reliability Engineering & System Safety.

Every number in the paper is produced by a script in this repository and
recorded in a result file here. A quantity dictionary maps each reported value
to its definition, the set it is averaged over, its seed convention, its
pipeline, and the file and key it is read from. A checking script re-reads every
value from its source and fails on any disagreement.

## Quick check

```bash
pip install -r requirements.txt
python dictionary/check_dictionary.py     # 37 checks against the deposited data
```

## Layout

| Directory | Contents |
|---|---|
| `analysis/` | every script that produces a number in the paper |
| `arrays/` | derived arrays the analysis consumes (see Data, below) |
| `results/` | deposited result files, one per analysis step |
| `figures/` | figure generators, shared style, and the figures themselves |
| `tables/` | table generator |
| `dictionary/` | quantity dictionary and its checking script |
| `docs/` | reference verification record, scope and venue decision records |
| `manuscript/` | LaTeX sources and bibliography |

## Two pipelines, kept separate

The paper reports values from two pipelines and never pools them. The
**composite** pipeline is the one that produced the advantage being audited: 20
temporal descriptors, 80 trees, dose accumulated on the duration-normalised
grid. The **factorial** pipeline re-analyses the same corpus under controlled
variation: 23 descriptors, 200 trees, dose accumulated on native sampling. Both
classify exactly the same 74 of 160 events as reaching the threshold; their
crossing times differ by a median of 2.9 s. `dictionary/QUANTITY_DICTIONARY.md`
records which result file belongs to which pipeline, and
`dictionary/check_dictionary.py` asserts that the composite value is not
reproducible by any factorial cell, so mixing the two fails the check rather
than passing silently.

## Data

Raw third-party data is **not** redistributed here. The derived arrays the
analysis actually consumes are included instead, so the pipeline runs end to end
from this repository without them.

| Source | Used for | Obtain from |
|---|---|---|
| NIST Fire Calorimetry Database | the 160-event corpus | NIST, DOI 10.6028/NIST.TN.2077 |
| PhysioNet/CinC Challenge 2019 | clinical benchmark characterisation | PhysioNet (credentialed access) |
| C-MAPSS turbofan degradation | prognostics benchmark characterisation | NASA Prognostics Data Repository |

`analysis/run_physionet_d0d1.py` and `analysis/run_cmapss_d1.py` read those
sources directly and take the data path as an argument; their outputs are
deposited in `results/` so the characterisation can be checked without
re-downloading.

## Reproducing

Scripts that re-fit models (`run_cells.py`, `seed_sweep.py`,
`wholerecord23.py`) need the fire corpus. Everything else runs from
`arrays/` and `results/`, including the two re-aggregations that carry a
reproduction gate:

- `analysis/h_restricted.py` reproduces all 32 factorial values over all events
  before reporting the restricted ones, and refuses to report if it cannot.
- `analysis/fed_threshold_sweep.py` recomputes the reference time at the primary
  threshold and checks it against the deposited values to zero difference before
  interpreting the sweep.

## Licence

Code and documentation: MIT (see `LICENSE`). Derived arrays: CC BY 4.0. Neither
covers the third-party sources listed above, which remain under their
providers' terms.
