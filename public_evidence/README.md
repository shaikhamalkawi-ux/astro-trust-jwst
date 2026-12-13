# ASTRO-TRUST — public numerical evidence for J20

This release contains the author-authorized, **byte-identical numerical input ledgers** needed to replay the P4 and J16–J19 methods in the J20 manuscript. It removes the dependence on private project archives. It does not redistribute raw or derived FITS binaries, private links, correspondence, source logs, or unpublished manuscript packages.

## Start here

Clone or download the repository. Python 3.10+ standard library is sufficient for the numerical replay. From the repository root:

```bash
python public_evidence/run_public_replay.py new_output
```

For resource-constrained systems, use separate output directories and `--stage p4`, `--stage j16`, `--stage j17`, `--stage j18`, or `--stage j19`. Do not use `python -O`. Existing output directories are never overwritten. The archived original scripts remain under `replay/`; the driver checks their SHA-256 hashes and replaces only the archive-hash constants in temporary copies to bind to the reduced ZIP containers. The scientific code and input leaf content are otherwise unchanged. It checks the 13 output hashes against the originals.

## Contents

- `ASTRO_TRUST_J20_Public_Ledgers.zip`: 13 exact original numerical/plan leaves in six reduced nested containers. Includes 5,468 packet records, 44 support contexts, 132 reporting contexts, 219 opposing/negative witness vectors, the P4 optimality certificate, endpoint maxima, prior error-radius and frontier ledgers, and source admission coordinates. See `PUBLIC_LOCK.json` for leaf hashes, container hash mappings and expected output hashes.
- `PROVENANCE.json`: public JWST exposure identity and recorded source URL/hash; derived RATE identities by filename, byte count and SHA-256 only. Original receipt inherited; the raw exposure was not re-downloaded in this release.
- `PUBLIC_REPLAY_QA.json`: fresh execution with the reduced public inputs, five individually executed stages, 13/13 original JSON output hashes matched, P4 exact optimum 412, five corrupted P4 certificates rejected.
- `run_public_replay.py`: public archive verifier and replay driver.

SHA-256 of data ZIP: `7b409aa2630fc0fb5807fb19b3f63ebc8f1944e13b2a6049052a72ff32026113` (816,734 bytes). Historical plan fields may name original private archive hashes; `PUBLIC_LOCK.json` explicitly maps the old containers to the new ones. No original leaf values were changed.

## Scope and rights

This enables public ledger-level numerical reproduction of the specified five stages. It does not reproduce all original FITS preprocessing, other historical observational experiments, pipeline calibration, or independent physical validation; the original source/derived FITS and other protected research artifacts remain outside this release. All conclusions are conditional on the declared scalar/stencil model. No new scientific results or new reuse license are asserted. Third-party rights remain unchanged.

## Post-result percentile and completeness diagnostic

See [`qk/README.md`](qk/README.md) for the independently rechecked exact sensitivity calculation on the frozen public ledger. The primary Q95 and 30-control definition is unchanged. No new exposures or physical validation are claimed.

## Additional F115W cross-exposure evidence

See the [cross-exposure verification archive](transfer/README.md) for the three additional exposures, their exact numerical ledgers, source identities and replay instructions. The frozen test includes 19 certified non-exceedances, 89 opposing-completion cases and 216 insufficient-control cases among 324 dependent contexts. Full RATE FITS arrays are intended for a separate controlled-access data deposit; no new DOI or physical-calibration claim is made.
