# Cross-exposure numerical evidence — ASTRO-TRUST

This release contains the numerical and processing records underlying the three additional F115W exposures (programs 7583, 7763 and 9258) in the manuscript under preparation for PASP. The fourth F200W candidate failed the frozen science-intent gate and was not replaced. These are stored-output tests, not independent physical calibration or a new Detector1 execution. The 324 dependent contexts comprise 19 certified non-exceedances, 89 opposing-completion cases and 216 insufficient-control HOLD cases. No complete reference was available.

## Replay
Unzip the evidence archive into a new directory. Python 3.10+ for the scalar checker:

```
python transfer/verify_ledger.py
```

Expected: 324 contexts, 216 endpoint checks, 197 witnesses, with the per-exposure results recorded in `transfer/SCALAR_LEDGER_QA.json`. The separate RATE-level checker requires Python 3.11+, NumPy and the exact nine derived RATE arrays, renamed as in `RATE_PROVENANCE.json`. When those arrays are available, run:

```
python verify_rate_inputs.py /path/to/nine_rate_files new_output_directory
```

The wrapper validates file size and SHA-256, copies each ledger to a new scratch directory, invokes the original verifier and compares its result with the archived report. It does not perform a new Detector1 processing run. `--hash-only` checks bytes only. The frozen processing drivers and version records are included for traceability; full independent calibration reference-byte retrieval is not established.

The nine large RATE FITS files are excluded from GitHub and are intended for a controlled-access Zenodo draft. No Zenodo DOI, public deposit or reviewer link is asserted here. `MAST_OBSERVATIONS.csv` identifies eight exposure roots supporting the current paper. Use the official archive https://archive.stsci.edu/ and https://archive.stsci.edu/publishing/doi for the original data and a dataset citation. No MAST DOI has been minted by this package. The four source URLs in the manifest are archived, not new live checks. Preserve NASA/ESA/CSA JWST and STScI/MAST attribution (https://archive.stsci.edu/publishing/mission-acknowledgements and https://archive.stsci.edu/publishing/data-use).

The earlier public evidence and interactive tools remain unchanged. This public evidence release does not grant a new blanket license or redistribute third-party papers, private correspondence, unpublished manuscript PDFs, raw or derived FITS arrays. Author-approved reuse licensing remains separate.
