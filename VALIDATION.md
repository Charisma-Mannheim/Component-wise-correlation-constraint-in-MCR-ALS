# Validation report

## How the code was validated

* **MATLAB execution:** this step has **not been completed yet**. No licensed
  MATLAB was available when the repository was prepared. Run
  `tests/test_ALS_modified.m` to complete it.
* **Independent re-implementation:** a line-by-line NumPy port of both
  functions was run on `Test data/matlab.mat`. The port uses the MATLAB `pinv`
  tolerance and follows the same order of operations. The results below come
  from this port.
* **Documentation-only refactoring:** the executable lines of the documented
  `.m` files are **byte-identical** to the original code: 201 lines in
  `ALS_modified.m` and 107 in `Component_Wise_Corrconst.m`. This was checked by
  stripping comments while preserving string literals, then comparing line by
  line. Only comments and blank lines changed, so the MATLAB results are
  numerically identical by construction. Step 5 of the test script checks this
  numerically (relative tolerance 1e-12) when `original_source/` is present.

## Results on the supplied data (default options, maxIter = 30, tol = 1e-4)

| Quantity | Value |
|---|---|
| Best iteration / LOF / R² | 6 / 9.2550 % / 99.14 % |
| Sizes | C 77166×4, S 4×1381, C·S = size(D) |
| NaN / Inf / negative values in C, S | none |
| cond(Cinitial) / cond(Cest) | 12.3 / 10.6 |
| SSE(6) vs ‖D − C·S‖² of the returned pair | identical |
| Components 1–2 in blank runs 1–3 | exactly 0 |
| Per-run LOF | 6.6 – 13.8 % |
| Quadratic fit, component 1 | p1 = [−70.41, 3.777e4, 1.220e4], R² = 0.963 |
| Quadratic fit, component 2 | p2 = [−202.3, 6.269e4, 7.057e5], R² = 0.917 |
| ratio1 (levels 1–9) | 1.00 0.77 1.47 0.81 1.09 1.17 0.90 0.97 1.02 |
| ratio2 (levels 1–9) | 1.00 0.76 1.07 0.79 0.98 1.15 1.02 1.04 0.96 |

**Reproducibility:** two runs with identical inputs gave bit-identical C, S
and SSE.

**Sensitivity to initialisation:** `Cinitial` was multiplied by
(1 + 0.05·N(0,1)) for three random seeds. In every case the best iteration was
still 6 and the LOF was 9.236 %. The integrated run areas of components 1 and 2
changed by at most 3.4 %. The quadratic coefficients and R² were stable
(R²₁ = 0.963, R²₂ = 0.916).

## Findings (independently reviewed and adversarially verified)

| # | Severity | Finding |
|---|---|---|
| 1 | **Major** (data/usage) | `nconc`, `nrep` and `exp_conc` are `uint8` in the `.mat` file. Passed directly, `nr` saturates to 255 (instead of 2858) without triggering the divisibility check, and `polyfit` then errors. **Always pass `double()` values**, as the example and test scripts do. The functions do not cast their inputs, and changing that would be a functional change. |
| 2 | Minor | S rows are normalised after the LS step without rescaling C, and SSE/LOF are then computed from C·S. In iteration 1 (scale not yet set) this gives LOF ≈ 100 %, which is a meaningless value that never affects the selected solution. From iteration 2 on the effect is 0.002–0.05 LOF points. |
| 3 | Minor | There is no convergence stop. The LOF is lowest at iteration 6 and then rises slowly (9.74 % at iteration 30), while `ratio1` at level 35 drifts from 1.47 to 4.2. The best-iteration selection returns iteration 6. It is worth monitoring if `maxIter` is changed. |
| 4 | Minor | Before documentation, the help text called `C1/C2_best_pre` "pre-constraint". They are taken after non-negativity and before the correction. The documentation has been corrected. |
| 5 | Minor | `ispnew` is not checked for size [nruns × p]. A wrong size gives a generic index error. |
| 6 | Minor | If a column of C becomes entirely zero, that component stays zero in all later iterations, and no warning is given. |
| 7 | Recommendation | The total fit (`pT`, `R2_T`, `ratioT`) is diagnostic only and is not applied. This is now stated in the documentation. |
| 8 | Recommendation | `tol` is in LOF percentage points and only controls best-solution selection. This is now stated in the documentation. |
| 9 | Recommendation | Peak memory is about 3 GB on this data set (`Dhat` and its temporaries). |

No finding is a Critical error in the algorithm. None of the code changes
proposed for findings 1–6 have been applied, because the algorithm was to
remain unchanged.
