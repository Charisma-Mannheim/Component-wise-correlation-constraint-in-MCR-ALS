# Validation report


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


