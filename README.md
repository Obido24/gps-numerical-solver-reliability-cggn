# GPS numerical solver reliability — CGGN

**Published reproducibility package, version1.0.0.** Repository: https://github.com/Obido24/gps-numerical-solver-reliability-cggn. [Version-specific DOI](https://doi.org/10.5281/zenodo.25193658) · [Zenodo record](https://zenodo.org/records/25193658) · [GitHub release](https://github.com/Obido24/gps-numerical-solver-reliability-cggn/releases/tag/v1.0.0).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25193658.svg)](https://doi.org/10.5281/zenodo.25193658)

**Numerical Solver Reliability for Single Station GPS Code Positioning: Conditioning and Stopping Diagnostics at CGGN, Nigeria**

Authors, in approved order: **Labija Obed Ojodomo; Ahmed Musa; Faruna O. Solomon**. All authors: Department of Surveying and Geoinformatics, School of Environmental Technology, Federal University of Technology, Minna, Niger State, Nigeria. Corresponding author: Labija Obed Ojodomo. No email, ORCID, funding declaration or journal-publication detail is invented. Full confirmed names are preserved literally in citation metadata; affiliation is authoritative here and in AUTHORS.md/Zenodo metadata.

## Research scope and contents

The study covers **8640 observation epochs** from **1–3February2016 (GPS time)** at CGGN, Toro, Nigeria. Householder QR, SVD, PCG, LSQR and Gauss–Seidel were compared under common PolicyA processing, retaining all failures. The package supplies MATLAB implementations, Python high-precision scripts, original derived numerical systems, tables/figures, settings, input inventories and acquisition/reproduction instructions. The original43,200-attempt results are preserved, not rerun by this release.

Observed-data comparisons are separate from deliberately altered numerical stress tests and frozen-linear-system visibility/tolerance experiments. Independent high-precision verification of selected saved systems is numerical WLS verification, not external geodetic truth or complete arbitrary-precision observation-model validation. Purposively selected verification subsets do not estimate population failure probabilities.

## Reproduction instructions

1. Verify files against `SHA256_MANIFEST.csv`; `RELEASE_FILE_INVENTORY.csv` records size/hash/licence scope. Historical manifests under `provenance/` and `matlab_source_snapshot/` preserve their original producer scope and must not be mistaken for current packaging authorisation.
2. Use Python3.14.3/NumPy2.5.4 for the locally checked environment; other historical helpers use SciPy1.18.1, matplotlib3.11.2, h5py3.16.0 and sometimes Windowsmsvcrt. See `python/requirements.txt` and `ENVIRONMENT_AND_SCOPE.md`.
3. Run the contained fixture check into a **new external writable output directory**: `python python/pcg3707_example.py --output /new/writable/output`. It verifies original binary64 inputs and recorded MATLAB solution against independent Decimal normal equations and rectangular Householder QR at80/120digits, and runs an actual NumPy PCG port.
4. The recorded historical PCG3707 MATLAB solution differs from the specified physical WLS target by approximately0.114886695057m XYZ. **The fresh NumPy port did not reproduce the18-iteration MATLAB trajectory:** its locally saved outcome reached500iterations and was rejected, with about7.209953m XYZ discrepancy in this extreme artificial system. Both results, signed vectors and iteration evidence remain unchanged. No algorithm/tolerance was tuned to hide the difference.
5. `public_processing_adapter.py` verifies the package and exports all8640 frozen physical systems/directions to an explicitly supplied writable layout. See `REPRODUCTION_ADAPTER.md`. Array equality was checked; recreated pickle bytes are not historical producer bytes. Never load untrusted pickle files.
6. MATLAB target isR2017a9.2.0.538062 PCWIN64. `run_pcg3707_example(researchDate)` is the prepared standalone wrapper; `jgst_public_context` is an explicit input/hash-bound context adapter. **The standalone MATLAB packaging check is unexecuted. Complete clean-machine reproduction is also unexecuted.** No new MATLAB execution is requested or claimed by publication.
7. Full raw-observation reproduction requires lawful acquisition of original RINEX/SP3/30secondCLK and model dependencies listed in the input inventories. Restricted third-party GPT2w implementation/grid are not bundled. Some historical drivers retain producer paths/version/manifest gates; do not bypass them or overwrite original outputs. Full public-controller adaptation and MATLAB validation remain limitations. See `FULL_REPRODUCTION_READINESS.md`.

`derived_inputs/observed_linear_day1.npz` through day3 contain all8640 frozen terminal linear systems, IDs, relative weights, projectors and actual satellite directions; they are not a substitute for the nonlinear raw-data pipeline. Additional fixtures and rounded intermediates retain original-versus-reconstructed provenance. Supporting tables include unsuccessful attempts and observation anomalies.

## Scientific limitations

- **Observation screening has not been independently validated for exclusion.** Accepted Phase2C results are qualified flag-only QC:76338 observations retained, no statistically authorised exclusions or active masks. A screened full comparison is not claimed.
- **External positioning accuracy is not validated.** Reference coordinates/velocities/covariance have been acquired separately, but frame, antenna and effective code-observation point compatibility remain unresolved. Solver agreement, residual fit and conditional covariance are not external receiver-position or clock accuracy.
- Native termination, estimated common acceptance, independently verified linear correction accuracy and full nonlinear convergence are different outcomes. Formal Up–clock parameter correlation is not empirical true-error correlation.
- The standalone MATLAB packaging check and complete independent clean-machine reproduction remain unexecuted. The isolated Python check used installed dependencies and is not third-party end-to-end replication.
- No solver timing ranking, universal condition-number threshold, operational failure rate or universal method superiority is claimed.

## Licensing and archival status

Author/institution/IP and publication approvals have been confirmed by the researcher. **MIT** applies to original software/documentation; **CC BY4.0** applies separately to original releasable datasets and derived results. Third-party notices/restrictions remain effective. See `LICENSE`, `LICENSES/CC-BY-4.0.txt`, `LICENSING.md` and the file inventory. Raw provider products, restricted GPT2w files, credentials, private reviewer reports/correspondence and the manuscript are excluded.

The verified **v1.0.0** archive corresponds to commit `4d8b34b91fae8fd58c98c9b7435adffac1ead7b3`. Version-specific DOI: **10.5281/zenodo.25193658**; concept DOI: **10.5281/zenodo.25193657**. Use the version-specific DOI when citing these results. All383 archived payload files match the release inventory; the deposited ZIP is64,600,869bytes. This DOI/badge update is on main **after archival verification**; the archived release tag is not moved or replaced. `.zenodo.json` fixes author order, affiliation, title, version, licence scope and limitations. No journal-publication identifier is invented.


## Citation and data/code availability

Labija Obed Ojodomo, Ahmed Musa and Faruna O. Solomon (2026) *Numerical Solver Reliability for Single Station GPS Code Positioning: Conditioning and Stopping Diagnostics at CGGN, Nigeria*. Version1.0.0. Research reproducibility package. Zenodo. https://doi.org/10.5281/zenodo.25193658

Code and original releasable derived numerical evidence are archived at https://doi.org/10.5281/zenodo.25193658 . Original software is MIT licensed; original datasets and derived results are CC BY4.0, subject to the documented third-party restrictions. The standalone MATLAB packaging check and complete independent clean-machine reproduction remain unexecuted. Observation exclusions and external positioning accuracy are not independently validated. Raw provider data are obtained using the recorded acquisition instructions.
