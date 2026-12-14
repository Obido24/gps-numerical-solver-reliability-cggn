# GPS numerical solver reliability — CGGN

**Private review candidate v1.0.0-rc1.** Repository: https://github.com/Obido24/gps-numerical-solver-reliability-cggn. No GitHub release or Zenodo DOI has been published. Keep this repository private until coauthor, institutional/IP-owner, licensing and redistribution approvals are confirmed.

Numerical Solver Reliability for Single Station GPS Code Positioning: Conditioning and Stopping Diagnostics at CGGN, Nigeria.

Authors, in confirmed order: Labija Obed Ojodomo; Ahmed Musa; Faruna O. Solomon. All authors: Department of Surveying and Geoinformatics, School of Environmental Technology, Federal University of Technology, Minna, Niger State, Nigeria. Corresponding author: Labija Obed Ojodomo; email not yet confirmed. No ORCID or repository/DOI identifier is invented.

## What is reproducible now

The portable `examples/pcg3707/` fixture contains original physical binary64 A, b and w, exact exported stored MATLAB-replay intermediates, historical computed solution/trace/configuration, provenance and independent reference vectors. Intermediates reconstructed in Phase 1B are labelled reconstructed; they are not relabelled as originally saved historical arrays.

Run the contained Python companion from any working directory:

```text
python python/pcg3707_example.py --output /a/new/writable/output
```

This checks input array identities, solves the original physical WLS problem with independent Decimal normal equations and rectangular Householder QR at 80/120 digits, verifies the recorded historical MATLAB solution discrepancy, and executes an actual new NumPy PCG iteration port. **The NumPy port did not reproduce the MATLAB 18-iteration trajectory:** it reached 500 iterations and was rejected in the local export check. This difference is retained, not tuned away. The recorded historical MATLAB vector independently differs from the physical WLS target by approximately 0.114886695057 m XYZ. None of these quantities is external CGGN position accuracy.

The portable MATLAB R2017a wrapper calls the byte-preserved historical solver and original fixture:

```matlab
report = run_pcg3707_example('2026-12-14');
```

It verifies fixture/source hashes, preserves a new log/MAT/JSON output directory, and compares solution bits, iterations and acceptance. It runs one artificial four-unknown PCG fixture only, not observations or the full experiment. **This new wrapper awaits researcher execution.** The original Phase 1B MATLAB replay previously reproduced the historical result; that is separate from validation of this packaging wrapper. Expected duration is seconds; budget less than 10 MB. A reproduction difference must be reported, never hidden by changing tolerances.

`derived_inputs/observed_linear_day1.npz` through day 3 contain all 8,640 frozen observed systems, projectors, identities, weights and actual directions in lossless numeric/string arrays without pickle loading. These support the visibility census, subject to redistribution approval. The NPZ export is a packaging transformation, not a new observation run.

## What remains unverified or dependent

`matlab_source_snapshot/` preserves numerical/model/controller source, configurations and historical identity manifests. `historical_layout/` adds the actual saved-evidence scientific extraction/QC drivers. Original historical manifests are provenance, **not** a claim that this public subset passes private historical full-controller gates. Some original runners expect `.git/HEAD`, withheld preparation files, older historical inputs and particular relative layouts. Full clean-machine observation processing remains unverified and requires a separately reviewed public packaging/path/version adapter, lawful input acquisition and actual MATLAB execution. Do not bypass manifests or use this candidate to launch a full run.

External `gpt2_5w.m` explicitly contains a TU Wien permission/ESTEC-contract restriction; it is not bundled or relicensed as MIT. Other model routines/grids and raw products retain provider terms. See `FULL_REPRODUCTION_READINESS.md` and the original input inventory. Windows-specific `msvcrt` and `h5py` are dependencies of particular historical extraction helpers; the standalone example needs NumPy and the Python standard library only.

Publication tables, figures, original scientific results and full-precision targets are supplied. Observed Policy A findings, qualified flag-only QC, retained-direction restrictions and artificial numerical stress tests stay separate. All failed/rejected/insufficient cases are retained. No screened full comparison, external coordinate accuracy, third-party independent complete-package replication or public DOI is claimed.

## Rights and publication

MIT is proposed only for original software and CC BY 4.0 only for original releasable data/results. Neither is an effective blanket licence before ownership/coauthor/institutional approval. Third-party terms always remain separate. `LICENSE` records this pending state; no permission is invented. Public release must be explicitly approved after reviewing `SHA256_MANIFEST.csv`, the exact file inventory, licence scopes and reproducibility limitations. Keep local validation outputs and credentials outside the public release.


## Scientific and reproduction status at private upload

The standalone MATLAB packaging check and complete clean-machine reproduction are **unexecuted**. No additional MATLAB analysis, statistical experiments or scientific data acquisition was performed for this upload. The existing NumPy PCG reproduction difference, complete signed reference vectors and historical MATLAB evidence remain included unchanged.

Independent observation screening has **not** been validated for exclusion: the accepted Phase2C work is qualified flag-only QC, with no statistically authorised exclusions or active masks. External geodetic positioning accuracy has **not** been validated. Solver agreement and independently verified saved linear increments are not external receiver-position or receiver-clock truth.

The reviewed path/version adapters are now included at repository root; see `REPRODUCTION_ADAPTER.md`. The Python saved-system layout check was previously executed on all8640 systems; the MATLAB context adapter remains prepared/static-inspected only. Historical manifests under `provenance/` and `matlab_source_snapshot/` describe their original scopes. The current `SHA256_MANIFEST.csv` verifies this private upload; it does not activate a full scientific controller or replace original producer authorisation.

No release tag, public GitHub release, Zenodo record or DOI has been created. `ZENODO_RELEASE_CHECKLIST.md` and `zenodo/metadata.proposed.json` prepare a later approved integration. MIT/CCBY4 remain proposed scopes, not confirmed grants. Raw RINEX/SP3/CLK/ANTEX/SINEX products, restricted GPT2w routines/grids, private reviewer reports and credentials are excluded.

Author names are retained in confirmed order without inventing a surname/given-name split. Corresponding email, funding and conflict declarations remain unconfirmed. Confirm structured personal-name fields before final archival metadata approval. This does not change the manuscript author order.
