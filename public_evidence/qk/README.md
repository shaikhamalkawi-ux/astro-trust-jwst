# Post-result percentile and completeness sensitivity

This secondary diagnostic uses the same frozen PANORAMIC public input bundle and keeps the primary Type-7 Q95, 30-complete-control specification unchanged. It evaluates the exact upper margin at three percentiles (92.5, 95, 97.5) and tabulates negative certificates relative to six complete-reference gates (15, 20, 25, 30, 35, 40). Changing the completeness threshold does not change the all-control interval statistic. Failure of a negative certificate does not establish opposing completions for an alternative percentile. These are dependent contexts from one exposure, not independent new observations.

Run from the repository root with Python 3.10+ (standard library only):

```bash
python public_evidence/qk/sensitivity_q_k.py public_evidence/ASTRO_TRUST_J20_Public_Ledgers.zip new_qk_output
```

The original public input ZIP is hash-locked. A second run reproduced all three output files byte-for-byte. 132/132 primary margins match the archived exact ledger; 792/792 constructive endpoint checks pass. No FITS or physical validation was performed. No new license is granted.
