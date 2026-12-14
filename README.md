# Item-level psychometric data map continuous diagnostic and symptom fields across two transdiagnostic cohorts

Analysis code for Ribeiro and Novais (2026).

## [14 December 2026](https://github.com/arib95/mh_outcomes_2025/releases/tag/14-12-2026)

Code archive [10.5281/zenodo.25186355](https://doi.org/10.5281/zenodo.25186355) ([all versions](https://doi.org/10.5281/zenodo.18002563)).

Tables and figures [10.5281/zenodo.25190735](https://doi.org/10.5281/zenodo.25190735).

The analyses compare uniform weighting of all items with TwoNN selection and weighting. Generalised additive models use two or three robust principal components of the ordinal responses.

| Cohort | Configuration | Tables and figures |
| --- | --- | --- |
| LA5c | [0_setup.R](Scripts/0_setup.R) | [Tables](https://github.com/arib95/mh_outcomes_2025/releases/download/14-12-2026/LA5c_tables_14-12-2026.zip), figures for [b1 × b2](https://github.com/arib95/mh_outcomes_2025/releases/download/14-12-2026/LA5c_b1b2_14-12-2026.zip), [b1 × b3](https://github.com/arib95/mh_outcomes_2025/releases/download/14-12-2026/LA5c_b1b3_14-12-2026.zip) and [b2 × b3](https://github.com/arib95/mh_outcomes_2025/releases/download/14-12-2026/LA5c_b2b3_14-12-2026.zip) |
| TCP | [0_setup_TCP.R](Scripts/0_setup_TCP.R) | [Tables and figures for all three planes](https://github.com/arib95/mh_outcomes_2025/releases/download/14-12-2026/TCP_14-12-2026.zip) |

Extract the LA5c archives into the same directory. In both cohorts, `component_discrimination.csv` compares the first two components with all three.

## July 2026

[Archived cohort projects](https://doi.org/10.5281/zenodo.21269864) and [restoration instructions](Artefacts/README.md).

## Licence

This repository is distributed under the GNU Affero General Public License (AGPL-3.0-or-later). Third-party dependencies remain subject to their respective licences.

This program is distributed without any warranty. See [`Legal/LICENSE.txt`](Legal/LICENSE.txt) for details.
