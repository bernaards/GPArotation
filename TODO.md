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
- **BB options in `control`** (discussed 2026-12-14): the clamp on the
  Barzilai-Borwein step size (now fixed at [1e-10, 20]) and the choice of
  formula, standard ||dT||^2 / |<dT, dG>| or the alternative
  |<dT, dG>| / ||dG||^2 (commented out in `GPF.R`). Defaults stay as now;
  checks go in `.GPA_control`, no new helper functions.
- **Criterion plot for 2 factors** (idea 2026-12-14): show how a criterion
  is computed, for orthogonal rotation with 2 factors. Three panels: the
  items in the factor plane with contours of the criterion, f(theta) as the
  sum of the item contributions, and the pull of each item (d f_i / d theta)
  at the start and at the solution. For oblique rotation (2 factors, two
  axis angles) the landscape becomes a map over the two angles, with the
  algorithm's path, the factor-collapse band and the swapped-factor twin
  minimum; the pull is shown per axis. Prototypes on Harman8:
  `tools/criterion_plot_prototype.R` (quartimax),
  `tools/criterion_plot_prototype_varimax.R`,
  `tools/criterion_plot_prototype_oblimin.R`. Possibly one
  `type = "criterion"`; for a maintenance release, once it is clearer what
  works.
  Notes from the prototypes (2026-12-14):
  - Form: possibly a vignette ("How rotation criteria work") instead of a
    new plot type: no new functions in the package, and room to explain.
  - Two views of the landscape: by item (rows) and by factor (columns),
    where the criterion allows it (varimax, quartimax, entropy); oblimin
    only by item.
  - Use the angle of the returned solution, as plot2fOrthComparison does
    (e.g. 322 degrees for quartimax on Harman8, not the equivalent 52), and
    agree on units (degrees or radians) across the package.
  - Colours: one palette in all panels, item numbers on the stacked bands.
