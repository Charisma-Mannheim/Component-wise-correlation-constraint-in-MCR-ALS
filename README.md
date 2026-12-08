# Component-wise Correlation Constraint in MCR-ALS

MATLAB implementation of a modified Multivariate Curve Resolution–Alternating Least Squares (MCR-ALS) algorithm incorporating component-wise quadratic calibration relationships.

## Overview

This repository provides a MATLAB implementation of a component-wise correlation-constrained MCR-ALS approach developed to address concentration-dependent nonlinear responses in analytical measurements.

The method incorporates component-specific quadratic calibration relationships into the iterative MCR-ALS optimization. It is designed to improve the resolution of overlapping contributions when the analytical response exhibits concentration-dependent behavior.

The implementation was developed and evaluated for the quantitative analysis of methanol using drift-tube ion mobility spectrometry (DTIMS).

## Methodology

The algorithm decomposes an augmented experimental data matrix according to the bilinear model:

\[
D = CS + E
\]

where:

- \(D\) is the augmented experimental data matrix.
- \(C\) contains the resolved concentration profiles.
- \(S\) contains the resolved spectral profiles.
- \(E\) represents the residual matrix.

During the alternating least-squares optimization, the algorithm applies non-negativity constraints and optional species-presence constraints.

In addition, a component-wise quadratic calibration procedure is incorporated into each iteration for the first two resolved components.

The procedure involves:

1. Integration of the resolved concentration profiles for each experimental run.
2. Calculation of mean integrated responses at each calibration concentration level.
3. Fitting of second-degree polynomial calibration relationships for the individual components and their combined response.
4. Calculation of scaling ratios from the fitted calibration relationships.
5. Correction of the corresponding concentration profiles.

This approach introduces component-specific calibration information into the MCR-ALS optimization and helps reduce rotational ambiguity.

## Repository Contents

| File | Description |
|---|---|
| `ALS_modified.m` | Main MCR-ALS algorithm incorporating component-wise quadratic calibration and optional species-presence constraints. |
| `Component_Wise_Corrconst.m` | Function responsible for component-wise quadratic calibration and correction of the first two concentration profiles. |
| `LICENSE` | BSD 3-Clause License. |

## Requirements

- MATLAB
- No external MCR-ALS toolbox is required for calculating the lack of fit (LOF), as this calculation is implemented internally.

## Data Preparation

The algorithm operates on an augmented experimental data matrix containing measurements from multiple calibration concentration levels and replicate experiments.

The data matrix \(D\) must have the dimensions:

\[
D \in \mathbb{R}^{(nconc \times nrep \times nr)\times nVariables}
\]

where:

- `nconc`: Number of calibration concentration levels.
- `nrep`: Number of replicate experiments per concentration level.
- `nr`: Number of data points belonging to each experimental run.
- `nVariables`: Number of measured variables.

The experimental runs must be arranged consecutively, with replicates belonging to the same calibration concentration level grouped together.

The ordering must follow the same sequence as the concentration vector `exp_conc`.

## Number of Components

The number of components, `p`, must be selected before running the modified algorithm.

It should be determined based on the experimental noise level and the convergence behavior of conventional bilinear MCR-ALS, as described in the associated research methodology.

The modified algorithm requires at least two components because the component-wise quadratic calibration procedure is applied to the first two components.

## Installation

Clone the repository:

```bash
git clone https://github.com/Charisma-Mannheim/Component-wise-correlation-constraint-in-MCR-ALS.git
```

Add the repository folder to the MATLAB path:

```matlab
addpath(genpath('path_to_repository'))
```

## Usage

The main function is:

```matlab
[Cest, Sest, SSE, C1_best_pre, C2_best_pre] = ...
    ALS_modified(D, Initial, p, nconc, nrep, exp_conc);
```

An optional species-presence constraint matrix can also be supplied:

```matlab
[Cest, Sest, SSE, C1_best_pre, C2_best_pre] = ...
    ALS_modified(D, Initial, p, nconc, nrep, exp_conc, ispnew);
```

Additional algorithm and display settings can be specified through an options structure:

```matlab
options.maxIter   = 30;
options.tol       = 1e-4;
options.showPlots = true;
options.verbose   = true;

[Cest, Sest, SSE, C1_best_pre, C2_best_pre] = ...
    ALS_modified(D, Initial, p, nconc, nrep, exp_conc, ispnew, options);
```

### Input Parameters

| Parameter | Description |
|---|---|
| `D` | Augmented experimental data matrix. |
| `Initial` | Initial estimate of either the concentration matrix \(C\) or spectral matrix \(S\). |
| `p` | Number of components. Must be at least 2. |
| `nconc` | Number of calibration concentration levels. |
| `nrep` | Number of replicates per concentration level. |
| `exp_conc` | Vector containing the known calibration concentrations. |
| `ispnew` | Optional species-presence constraint matrix with dimensions `(nconc*nrep) × p`. |
| `options` | Optional structure controlling the maximum number of iterations, LOF improvement tolerance, plotting, and command-window output. |

### Initial Matrix

The `Initial` input can be provided in either of the following forms:

- Initial concentration matrix: dimensions `(nconc*nrep*nr) × p`.
- Initial spectral matrix: dimensions `p × nVariables`.

The algorithm determines the initial matrix type from its dimensions.

### Species-Presence Constraints

The optional `ispnew` matrix specifies whether individual components are present in each experimental run.

- `0`: Forces the corresponding component profile to zero.
- `NaN` or a non-zero value: Leaves the component unconstrained.

Each row corresponds to one experimental run, and each column corresponds to one component.

### Algorithm Options

| Option | Default | Description |
|---|---:|---|
| `maxIter` | 30 | Maximum number of ALS iterations. |
| `tol` | 1e-4 | Minimum LOF improvement required to retain an updated best solution. |
| `showPlots` | `true` | Enables iterative and final diagnostic plots. |
| `verbose` | `true` | Displays iteration progress and optimization information. |

Note: `tol` controls the selection of the best-performing iteration based on LOF improvement. It is not an ALS convergence stopping criterion.

### Output Parameters

| Output | Description |
|---|---|
| `Cest` | Resolved concentration profiles from the best-performing iteration. |
| `Sest` | Resolved spectral profiles from the best-performing iteration. |
| `SSE` | Sum of squared reconstruction errors calculated across iterations. |
| `C1_best_pre` | First concentration profile before component-wise correction at the best iteration. |
| `C2_best_pre` | Second concentration profile before component-wise correction at the best iteration. |

## Component-wise Calibration Function

The component-wise calibration procedure can also be called independently:

```matlab
[C1new, C2new, CTnew, fitresult] = ...
    Component_Wise_Corrconst(C1, C2, nconc, nrep, exp_conc);
```

An optional species-presence constraint matrix can be supplied:

```matlab
[C1new, C2new, CTnew, fitresult] = ...
    Component_Wise_Corrconst(C1, C2, nconc, nrep, exp_conc, ispnew);
```

The function returns the corrected profiles of the first two components, their combined profile, and a structure containing calibration coefficients, coefficients of determination, and scaling ratios.

## Citation

If you use this implementation in your research, please cite the software.

**Software citation:**

[To be completed after the first archived software release and DOI assignment.]

An associated research article describing the method will be added here once it becomes publicly available.

## License

This project is distributed under the BSD 3-Clause License.

Copyright (c) 2026, Competency Center for Chemometrics Mannheim.

You are free to use, modify, and redistribute this software under the terms and conditions specified in the [LICENSE](LICENSE) file.
