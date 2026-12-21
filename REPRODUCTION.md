# Reproduction

## Required input

Download the [Geoscience Australia dataset, eCat 149208](https://doi.org/10.26186/149208). Extract one LAS file per study well into `las/` or another directory. Keep the original filenames listed in [well_manifest.csv](well_manifest.csv). The script searches subdirectories and checks that the input set contains exactly those 23 files.

The Blamore 1 references are stored as transcribed depth intervals in [blamore_1_reference_intervals.csv](blamore_1_reference_intervals.csv). The original sources are the [completion report, Table 8](https://geoscience.nt.gov.au/web/handle/1/82772) and the [published appraisal, Appendix 2](https://www.asx.com.au/asxpdf/20110627/pdf/41zfdcm25zf8n2.pdf).

## Run the manuscript summaries

Create and activate a Python virtual environment from the repository root. The reference outputs were produced using Python 3.12.16 and the NumPy version pinned in `requirements-tested.txt`.

```console
python -m pip install -r requirements-tested.txt
python reproduce_summaries.py --las-dir las --output-dir outputs --verify
```

The command writes baseline candidate intervals, the density and thickness sensitivity grid, paired caliper tests, Blamore 1 overlaps, and a JSON summary. With `--verify`, it compares the regenerated files to the corresponding reference files in the repository root.

## Historical notebook

[study_history.ipynb](study_history.ipynb) contains the longer exploratory analysis and figures. It uses JupyterLab, NumPy, pandas, Matplotlib, seaborn, Plotly, SciPy, lasio, and openpyxl. These are separate from the command-line workflow's NumPy dependency.

Set `CBM_PACKAGE_ROOT` to the local folder immediately above `01_data_and_code/` before starting Jupyter. It defaults to `data/`. Preserve the original package layout.

```text
data/
  01_data_and_code/
    03_seam_picks_and_gaps/
      verified_seam_picks.csv
      SEAM_PICKS_NOTES.md
    A_logs_LAS/
      pedirka_w_eromanga/
      pedirka_eromanga_GA149208/extracted/
        las_summary.csv
        Well Header/Well Header Information.xlsx
      qld_qped/extracted/QLD_QPED_Boreholes_csv_v01/
        BH_gsqstrat.csv
    catalog/
      las_quality.csv
```

The historical notebook uses study-specific input tables from the original research package. The repository distributes the code and derived results. The original LAS files and other source-package inputs must be obtained separately.
