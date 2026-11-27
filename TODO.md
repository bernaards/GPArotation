# GPArotation: known issues and open items

## Known issues (not fixed)

- **Th one step beyond Table when maxit is reached** (GPForth, GPFoblq;
  found 2026-11-27). When a run stops because `maxit` is reached, the
  loop still takes the step at `iter = maxit`, so the returned `Th`,
  `loadings` and `Gq` are one step beyond the last row of `Table`: the
  criterion value of the returned loadings is not `Table[nrow(Table), "f"]`.
  Only non-converged runs are affected. `.reconstruct_trajectory()`
  allows for it. Possible fix: break before the step when `iter == maxit`.
