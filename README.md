# Log-based identification of candidate coal intervals

Code and derived results for *Log-Based Identification of Candidate Coal Intervals and Associated Caliper Response in the Pedirka and Western Eromanga Basins*.

The study uses wireline density and caliper logs to screen candidate coal intervals, evaluate sensitivity to screening thresholds, and compare candidate intervals with adjacent roof and floor windows. The Blamore 1 comparison checks depth overlap with a completion report and a published appraisal.

## Reproduce the manuscript summaries

Install the tested dependencies. Download the source logs listed in [well_manifest.csv](well_manifest.csv), then supply the directory containing the 23 original LAS files.

```console
python -m pip install -r requirements-tested.txt
python reproduce_summaries.py --las-dir las --output-dir outputs --verify
```

See [Reproduction](REPRODUCTION.md) for data sources and run instructions and [Verification](VERIFICATION.md) for the checks performed.

## Repository contents

| File | Purpose |
| --- | --- |
| [reproduce_summaries.py](reproduce_summaries.py) | Run the LAS-based screening, paired caliper tests, and Blamore 1 comparison. |
| [study_settings.json](study_settings.json) | Baseline criteria, the sensitivity grid, and coverage thresholds. |
| [source_provenance.json](source_provenance.json) | Source records for the wireline data and Blamore reference intervals. |
| [reproduction_summary.json](reproduction_summary.json) | Headline results from the verified run. |
| [study_history.ipynb](study_history.ipynb) | Historical exploratory workflow and figure code. |
| [REPOSITORY_FILE_MAP.json](REPOSITORY_FILE_MAP.json) | Complete file inventory. |

The derived tables record candidate intervals. Independent lithological evidence is needed to confirm coal identity.
