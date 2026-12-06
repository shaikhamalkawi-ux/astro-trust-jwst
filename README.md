# ASTRO-TRUST — browser research prototype v0.1

A client-side tool for evidence-conditioned JWST/NIRCam measurement review, using previously admitted scalar contrasts and finite control intervals. Open `index.html` in a modern browser. No installation, account, Python runtime or network request is required for evaluation.

## Use
1. Load the synthetic example, or enter an already admitted source/control context.
2. Supply the source contrast and 30–2,000 control scalars or finite intervals, all in the same units.
3. Confirm the admission declaration and evaluate the context.
4. Export the JSON evidence for independent verification.

The confirmation is a user declaration, not an automated provenance audit. No input is sent to a server.

## Scientific scope
The statistic is G = |s − median(d)| − Q95(|d − median(d)|), with Type-7 quantiles. The implementation uses exact rational arithmetic on represented binary64 inputs and conservative finite-interval coverage, with epsilon 1e-12 and a strict arithmetic guard of 1e-10. Uniform labels require complete verified coverage. Resource limits or uncertified cells return HOLD. HOLD is not a certified negative finding.

This bounded scalar module does not retrieve MAST data, process FITS files, calibrate JWST exposures, construct local donor masks, establish pixel realizability or absolute flux accuracy, or rank processing quality. Synthetic examples and software tests are not independent astronomical validation.

## Reproducibility
- `node test.js` exercises the embedded browser arithmetic on 106 synthetic contexts and four invalid inputs and creates `synthetic_test_results.json`.
- `python verify.py synthetic_test_results.json` independently checks exact complete-data values, cell bounds, and certificate coverage using standard-library Fraction.
- `python verify.py astro-trust-context.json` checks an exported report.

The public application is separate from the complete scientific manuscript, original observational data and protected research archive. The authors have not yet specified a software reuse license; no additional reuse license is granted by this README.
