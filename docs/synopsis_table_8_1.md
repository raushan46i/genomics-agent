# Synopsis Table 8.1

## Table 8.1

| Metric | Project-I result (baseline) | Project-II target |
| --- | --- | --- |
| Variants receiving >= 1 score | 99 of 8,755 (1.13%) | >= 98% of the set |
| Variant classes scored | 1 of 9 | 9 of 9 |
| Best single-tool accuracy | 79.71% (FATHMM, n = 69) | reported per class with CIs |
| Best MCC | 0.304 (FATHMM) | > 0.60 (fused ensemble) |
| Best ROC-AUC | 0.737 (MVP, n = 74) | > 0.85 (fused ensemble) |
| Non-coding variants scored | 0 | > 8,400 |
| Confidence intervals reported | No | 95% on every estimate |
| Coverage-accuracy curve | Not produced | Produced, with AURC |
| Uncertain-significance calls | Majority of the set | Reduced via calibrated evidence |
| Explainable per-variant report | Score tables only | Cited natural-language report |

## Status rules

Use only `met`, `partly met`, and `not met`. Always print the measured value
next to the status.

- Rows 1, 2, 4, 5, and 6 are met only when the measured value satisfies the
  target on the stated definition. Mark partly met when the target is satisfied
  only on another definition or a subset, and state which one.
- Rows 3, 7, and 8 are met when the specified report item exists: per-class
  accuracy with CIs; 95% CIs on every estimate; and a coverage-accuracy curve
  with AURC, respectively.
- Row 9 is met when the VUS share is below 50% on both all records and the
  test split; partly met when only one share is below 50%; otherwise not met.
  Print both shares.
- Row 10 is partly met while per-variant sentences are deterministic templates.
  It is met only if the agent layer produces cited natural-language text.
