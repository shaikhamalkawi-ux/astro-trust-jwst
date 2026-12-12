# ASTRO-TRUST — archived ledger replay companion

> **Updated public access:** The original archive-only replay documented below is retained for provenance. A separate [public evidence bundle and replay driver](../public_evidence/README.md) now permit P4 and J16–J19 numerical replay without obtaining the private J20 package. See the public release for its scope and fresh QA.

This **source-only** companion accompanies the exact bounds and shared-information budget methods. It contains 13 byte-identical archived Python scripts (P4, J16, J17, J18, J19), a new replay driver, a SHA-256 source lock, and a limited replay audit. The original browser companion is separate.

## What is included

| Directory | Purpose |
|---|---|
| `p4/` | Exact shared-support optimizer, solver-free rational verifier, five corruption tests |
| `j16/` | Matched-input comparator and independent absolute-position/interval verifier; plot generator |
| `j17/` | Bounded contrast-error sensitivity, verifier and plotting |
| `j18/` | Exact upper-tail and scalar error frontier, verifier and plotting |
| `j19/` | Conditional pixel-to-scalar error bridge audit |

## Running the numerical replay

Use Python 3.10+ (standard library for the replay; tested with the recorded Python version in `REPLAY_QA.json`). Obtain the exact **authorized** original J20 evidence archive from the project custodians; it is not distributed in this public source tree. `SOURCE_LOCK.json` pins the archive and original code. No credentials, private storage link or observational payload is supplied here. The driver fails closed on archive, manifest or source mismatches. It creates only a new output directory and executes the archived scripts against a temporary working copy. Do not use `python -O`.

```bash
python replay/run_replay.py /path/to/authorized_J20.zip new_output
```

The complete command can take longer than some hosted runtimes allow. Each stage may be run separately, with a distinct new output directory:

```bash
python replay/run_replay.py /path/to/authorized_J20.zip check_p4 --stage p4
python replay/run_replay.py /path/to/authorized_J20.zip check_j16 --stage j16
python replay/run_replay.py /path/to/authorized_J20.zip check_j17 --stage j17
python replay/run_replay.py /path/to/authorized_J20.zip check_j18 --stage j18
python replay/run_replay.py /path/to/authorized_J20.zip check_j19 --stage j19
```

The driver runs the solver-free P4 verification rather than rerunning the optimizer; optional original `joint_support.py` requires NumPy and SciPy. The optional plot scripts require Matplotlib and suitable input JSON. Figures are not part of this numerical replay. A PASS of one stage is not a PASS of every stage; inspect `REPLAY_REPORT.json`. Reproduction depends on obtaining the pinned evidence archive. Do not replace it with fabricated or synthetic evidence.

## Boundaries

This is a ledger-level computational reproduction, not a new FITS extraction, independent exposure, new calibration, physical realization of a completion, uncertainty measurement, or verification of telescope-time savings. The scalar conclusions remain conditional on the admitted interval model and support geometry. No claim of universal savings or linear error growth across arbitrary interval panels is made. Full public empirical reproduction remains dependent on the release and rights decisions for the original data/evidence. The original source files are retained exactly; no new reuse license is granted by this companion, and third-party rights are not altered.
