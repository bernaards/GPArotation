# GPArotation: known issues and open items

## Known issues (not fixed)

- **Th one step beyond Table when maxit is reached** (GPForth, GPFoblq;
  found 2026-11-27). When a run stops because `maxit` is reached, the
  loop still takes the step at `iter = maxit`, so the returned `Th`,
  `loadings` and `Gq` are one step beyond the last row of `Table`: the
  criterion value of the returned loadings is not `Table[nrow(Table), "f"]`.
  Only non-converged runs are affected. `.reconstruct_trajectory()`
  allows for it. Possible fix: break before the step when `iter == maxit`.

## Planned for a later version (around 2027.6)

- **One function for the simple-structure indices** (discussed
  2026-12-08). `calc_AUC`, `calc_FSI`, `calc_simplicity` and
  `calc_hyperplane` are in one file (`fitStatsFactor.R`) but are still
  four functions. A single `calc_indices(x)` returning all of them would
  need changes to `print.GPArotation`, `summary.GPArotation`,
  `tests/diagnosticsTests.R`, `simple_structure.Rd` and the examples in
  `CCAI.Rd` and `GriffithMulaik.Rd`. Keep `calc_fitstats` separate (it
  needs R and n.obs). Check that print and summary output is unchanged.
- **Pointer to lavaan's C++ rotation** (decided 2026-12-09: no C version
  of GPArotation; GPArotation stays pure R). Once lavaan has its C++
  version (Yves Rosseel), add example code to the manual or a vignette
  (new or existing) for users who need the speed, including how to
  compare the GPArotation and C++ results.
- **Plot code**: further clean-up. Consider moving `plot_trajectory` and
  `plot_gpa_diagnostics` from `trajectoryPlot.R` to `plots.R`, where they
  are used.
- **Diagnosing failed rotations**: a function that digs into why a
  rotation did not converge or gave an error (factor collapse, failed line
  search, singular T). No extra helper functions.
- **Fit statistics**: clean up the GoF calculations (`calc_fitstats`) and
  their functionality; together with the indices item above.
- **References**: update the reference list.
