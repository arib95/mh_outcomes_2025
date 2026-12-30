# Distinguishing Dimension Content From Clinical Relevance: An Item-Level Analysis of Two Transdiagnostic Cohorts

Analysis code for Ribeiro and Novais (2026).

## Data and archived outputs

- **Primary datasets (OpenNeuro):**
  - UCLA Consortium for Neuropsychiatric Phenomics LA5c cohort: [`ds000030` (version 1.0.0)](https://openneuro.org/datasets/ds000030/versions/1.0.0)
  - Transdiagnostic Connectome Project (TCP): [`ds005237` (version 1.1.3)](https://openneuro.org/datasets/ds005237/versions/1.1.3)
- **Derived three-component outputs and fitted GAM checkpoints (Zenodo):** [`10.5281/zenodo.25699726`](https://doi.org/10.5281/zenodo.25699726) (`LA5c_archive_18-12-2026.zip` and `TCP_archive_23-12-2026.zip`)
- **Analysis code archive (Zenodo):** [`10.5281/zenodo.18002563`](https://doi.org/10.5281/zenodo.18002563) (concept DOI resolving to the latest release)
- **Curated cohort input archives from the earlier project phase (Zenodo):** [`10.5281/zenodo.21269864`](https://doi.org/10.5281/zenodo.21269864)

## Reproducing manuscript tables and Figure 1

Extract `LA5c_archive_18-12-2026.zip` and `TCP_archive_23-12-2026.zip` from [`10.5281/zenodo.25699726`](https://doi.org/10.5281/zenodo.25699726), then run:

```bash
Rscript Scripts/tools/export_tables_figures.R \
  --ds000030 /path/to/ds000030 \
  --ds005237 /path/to/ds005237 \
  --la5c-results /path/to/LA5c \
  --tcp-results /path/to/TCP \
  --output-dir figures_tables
```

This generates `JPCS_Main_Tables.docx` (Tables 1–3), `JPCS_Supplementary_Tables.docx` (Supplementary Tables S1–S7), and `Figure1_Diagnostic_Probability_Fields.{pdf,png}` directly from the official OpenNeuro phenotype files and archived component outputs.

## Re-running the three-component analyses from source

1. **Zero-imputation complete submatrix selection for TCP (`245 x 719` to `175 x 581`):**

```bash
python3 Scripts/tools/prepare_tcp_submatrix.py extract \
  --ds005237 /path/to/ds005237 \
  --work-dir /path/to/tcp_work

Rscript Scripts/tools/complete_submatrix.R \
  /path/to/tcp_work/submatrix/tcp_245x719_sentinel_cleaned.csv \
  /path/to/tcp_work/submatrix/tcp_245x719_optimal

python3 Scripts/tools/prepare_tcp_submatrix.py finalize \
  --work-dir /path/to/tcp_work \
  --wide-diagnoses /path/to/tcp_wide_diagnoses.csv
```

2. **Component fitting, paired two- versus three-component GAM comparisons, and plane models:**

```bash
Rscript Scripts/tools/component_planes.R LA5c /path/to/la5c_data /path/to/la5c_results
Rscript Scripts/tools/component_planes.R TCP /path/to/tcp_work/data /path/to/tcp_results --complete-cases
```

## Licence

This repository is distributed under the GNU Affero General Public License (`AGPL-3.0-or-later`). Third-party dependencies remain subject to their respective licences.

This program is distributed without any warranty. See [`Legal/LICENSE.txt`](Legal/LICENSE.txt) for details.
