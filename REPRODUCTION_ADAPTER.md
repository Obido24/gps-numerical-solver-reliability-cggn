> Private-upload status: the real repository is https://github.com/Obido24/gps-numerical-solver-reliability-cggn. No public release or DOI exists. Earlier preparation-stage statements below are retained as historical context; current guards and limitations remain in README.md.

# Unpublished processing adapter overlay

The reviewed release candidate and its manifest remain unchanged. This overlay is separately versioned, with its own SHA256 manifest. It is not a public release or full scientific controller authorisation.

## Python: validated packaging path

Run from any working directory, with NumPy installed:

```text
python -I public_processing_adapter.py --package /path/to/reviewed/package --output /new/writable/output --export-legacy-layout
```

Actual local result:351 candidate payload hashes verified;8640 systems reconstructed; all arrays passed exact logical round-trip comparison. The newly serialised pickle bytes differ from the original historical files and are not relabelled as original producer payloads. No scientific solver or screening was executed. Never read an untrusted pickle file. Original NPZ inputs use allow_pickle=False.

This removes current-directory/private-project assumptions for frozen-system loading and reconstructs the layout expected by historical visibility/QC drivers. A driver must be explicitly pointed at the new writable export/output directories. Do not execute manuscript-writing or full research main functions just to test paths. No535680-configuration census was repeated.

## MATLAB: prepared, not yet executed

`jgst_public_context(configFile,dayIndex)` takes explicit relative/absolute paths and an approved public-manifest SHA256 rather than requiring .git/HEAD. It verifies every listed public payload by size and SHA256, every supplied input/routine hash, GPS time and30second sampling. It calls unchanged source parsers, orbit/clock merger and meteorological functions, using the explicit calendar date. It prepares context only; it does not run epochs, fit a stochastic model, apply screening, change tolerances or activate an old full controller.

The local `PUBLIC_NEW_FIT_INPUT_CONFIGURATION.json` supplied outside the release overlay binds only4–10 February observations and all16 bounding product days. The11–17 February observations are intentionally absent from that fit configuration. Do not load validation residuals before freezing a fitted stochastic model and decision thresholds. External GPT2w routine/grid access must be lawful and remains outside MIT licensing scope.

This overlay also restores the original root src dependencies expected by the legacy `tests/test_numerical_core.m` and precise-clock test. These legacy core tests are distinct from principal numerical reliability findings. Their presence does not claim new MATLAB validation.

Full public nonlinear controller admission/authorisation adaptation and clean-machine MATLAB execution remain unresolved. Historical private manifests are not replaced or bypassed. The30GB admission guard and2GB runtime reserve remain unchanged. Preserve all rejected/failed attempts and qualifications. The contrary NumPy PCG3707 result remains unchanged.

No upload, public repository, Zenodo record or DOI is created. Coauthor/institution/IP rights approval is still required before merging or publishing this overlay.
