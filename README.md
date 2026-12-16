# Ghassan_Malkawi / ASTRO-TRUST — public scientific evidence workspace

**[Ghassan_Malkawi — versioned research resources](Ghassan_Malkawi.md)**

**[Open the web application](https://shaikhamalkawi-ux.github.io/astro-trust-jwst/)**

A client-side tool for evidence-conditioned JWST/NIRCam measurement review using previously admitted scalar contrasts and finite control intervals. Open `index.html` in a modern browser; the deployed copy is `docs/index.html`. No Python runtime, account, network request for evaluation, or external JavaScript library is required.

## Quick start

1. The application opens with a synthetic ABOVE example and its evaluated result. Choose the NOT_ABOVE or HOLD example to explore other outcomes.
2. For your own context, enter a source contrast and 30–2,000 control scalars or finite intervals in the same units. Paste values or import a CSV/JSON context. The CSV template illustrates the accepted format. Confirm the admission declaration and evaluate.
3. Review the reporting margin for exact inputs, the certified one-sided bound (if available), the covered median-centre range and proof attempts. The charts show original control bounds and certified cell bounds, not inferred missing data.
4. Export exact JSON evidence, summary/controls CSV, or a print-ready report. Add up to 30 contexts to a session-only comparison table; export the comparison before closing. This table does not rank methods.

Imported JSON is treated as input only: previous labels and certificates are not trusted. All numerical evaluation remains local. The admission checkbox is a user declaration, not a provenance verification. Editing a context invalidates the previous result and declaration.

## Scientific scope and numerical contract

G = |s − median(d)| − Q95(|d − median(d)|), with Type-7 quantiles. The v0.2 interface preserves the v0.1 exact rational engine byte-for-byte, including binary64 input semantics, epsilon 1e-12, strict arithmetic guard 1e-10 and resource limits. The engine and evidence schema remain `ASTRO-TRUST-scalar-v0.1`; the application interface is v0.2. A uniform label requires complete verified median-centre coverage. The displayed certified global one-sided bound is the minimum of certified lower cell bounds (ABOVE), or maximum of certified upper cell bounds (NOT_ABOVE). It is sufficient for the decision, not necessarily the sharp attainable extremum. HOLD is not a certified negative finding. Nondegenerate control intervals do not receive point estimates of G. Rounded chart/card values are for presentation only; exact fractions remain in JSON.

This scalar module does not retrieve MAST data, process FITS, calibrate JWST observations, construct local donor masks, establish pixel realizability or absolute flux accuracy, or rank processing quality. Synthetic software tests do not constitute independent astronomical validation. Scientific manuscript results are unchanged.

## Reproducibility

- `node test.js` evaluates 106 synthetic contexts and rejects four invalid inputs; creates `synthetic_test_results.json`.
- `python verify.py synthetic_test_results.json` independently checks exact complete-input values, cell bounds, and certificate coverage using standard-library Fraction.
- `python verify.py astro-trust-context.json` checks an exported report; the verifier also accepts an array of reports. A HOLD record is not a proof certificate.
- `RELEASE_QA.json` records exact v0.1/v0.2 numerical parity and local browser testing. The test environment uses Chromium document injection because direct browser navigation is blocked there.

## Availability and reuse

The public application is separate from the complete manuscript, original observational data and protected research archive. The authors have not yet specified a software reuse license; no additional reuse license is granted by this README.

## Exact companion v0.3 preview

Open [exact-companion.html](docs/exact-companion.html) directly or download it as a standalone HTML file. It includes a separate exact-decimal Q95 upper margin calculator, asymmetric scalar error-radius sensitivity, a conditional symmetric pixel-error bridge, an Excel-compatible synthetic control CSV template, and an exhaustive small shared-position example. It returns only a strict negative certificate or NOT_CERTIFIED. The v0.2 numerical engine is preserved unchanged. This preview does not reproduce manuscript-scale results, prove physical realizability, or change reuse licensing. See `COMPANION_QA.json` for the executed synthetic and local Chromium checks. Live Pages availability is a separate deployment check. The full manuscript-scale verifier and evidence archive remain subject to release and rights review.

Run `node companion_test.js` for synthetic smoke and 80-grid replay. Run `python companion_verify.py exported.json` for exact rational scalar checks or exhaustive independent smaller-subset exclusion on a small shared-support export. Do not use the v0.2 verifier on the new schemas. Each packet entry must represent one distinct control packet within its context.

## Manuscript ledger replay (source only)

See [`replay/README.md`](replay/README.md) for the original P4 and J16–J19 scientific scripts, source lock, one-command replay driver and executed QA. All 13 archived Python source files are byte-identical. The replay reproduced 13/13 numerical JSON outputs and verified the exact P4 support budget with five corruption rejections. Authorized, hash-pinned original J20 evidence is required; it is not included in the public repository. No new observations or FITS processing were performed. This source companion is distinct from the browser demonstrations and does not grant a new reuse license.

## Public numerical evidence (J20)

The [public evidence release](public_evidence/README.md) now supplies the exact numerical inputs required for the P4 and J16–J19 ledger-level replay without the private archive. Download the repository and run `python public_evidence/run_public_replay.py new_output`. All five stages were individually replayed with these reduced public inputs; 13/13 original result hashes matched. No FITS products or private archives are redistributed. Full observation-to-result reproduction and physical calibration remain outside this release.

## Browser companion v0.3.1 — public evidence linked

The [exact companion](https://shaikhamalkawi-ux.github.io/astro-trust-jwst/exact-companion.html) now includes a loadable archived PANORAMIC source-8 example (125 controls), an Excel-compatible control CSV, the public numerical evidence ZIP and links to the replay instructions and QA. Decimal endpoints are outward-rounded to 18 places, conservatively enclosing the archived rational inputs; the archived and browser bounds are distinguished. Both numerical cores are unchanged. The updated local browser checks passed 35/35 and the exported archived-example result passed the independent Fraction verifier. `PUBLIC_APP_QA.json` records the scope. The full manuscript ledger replay remains a separate Python workflow, not a browser FITS or calibration pipeline.

## Research papers and references

The [searchable reference library](https://shaikhamalkawi-ux.github.io/astro-trust-jwst/references.html) is linked from both browser applications. It covers all 38 J20 cited records and the historical P01–P16 collection (four overlaps; 50 distinct records, 54 listings). The [CSV and JSON registers](references/) provide source and identified full-text routes. Third-party PDFs are not mirrored, external full-text availability is not guaranteed, and historical references are distinguished from the cited bibliography. The numerical code and input data remain unchanged.

## Additional F115W cross-exposure evidence

See the [cross-exposure verification archive](public_evidence/transfer/README.md) for the three additional exposures, their exact numerical ledgers, source identities and replay instructions. The frozen test includes 19 certified non-exceedances, 89 opposing-completion cases and 216 insufficient-control cases among 324 dependent contexts. Full RATE FITS arrays are intended for a separate controlled-access data deposit; no new DOI or physical-calibration claim is made.

## Exact outer-region and matched-reveal resources (J27)

Open the [exact-region and reveal companion](https://shaikhamalkawi-ux.github.io/astro-trust-jwst/exact-regions.html). The [J27 public source and aggregate evidence](j27/README.md) includes exact vertex optimization, independent proof checks, the historical matched-order replay source, a standalone Python entry point and synthetic CSV/JSON examples. Numerical parity was tested on 477 archived finite boxes and 130 synthetic boxes; the archived inputs are not released here. The recorded disclosure gain is limited to six of 1,767 dependent paths. See the 24-product RATE inventory and access boundary in the J27 documentation. The earlier tools and public ledgers remain unchanged. No private input archives, FITS binaries, unpublished manuscript, new software licence or Zenodo DOI are included.
