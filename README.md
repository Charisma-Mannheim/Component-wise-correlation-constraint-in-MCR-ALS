# Component-wise Correlation Constraint in MCR-ALS

## Overview

This repository provides a MATLAB implementation of a modified Multivariate Curve Resolution–Alternating Least Squares (MCR-ALS) algorithm incorporating component-wise concentration–response relationships.

The method was developed to decompose augmented two-dimensional analytical datasets in which the contributions of individual chemical components exhibit concentration-dependent nonlinear responses.

By incorporating component-specific calibration relationships directly into the iterative MCR-ALS optimization, the approach aims to improve the resolution of concentration and signal profiles while reducing rotational ambiguity.

The method was developed and evaluated for the analysis of methanol using drift-tube ion mobility spectrometry (DTIMS), where concentration-dependent changes in ionization chemistry lead to multiple methanol-related signal contributions.

## Scientific Background and Motivation

MCR-ALS is a multivariate decomposition method that resolves an experimental data matrix into concentration and signal profiles.

However, in analytical systems involving concentration-dependent chemical or ionization processes, individual component responses may deviate from conventional linear calibration behavior.

In the DTIMS analysis of methanol, changes in the relative contributions of different methanol-related ionic species can produce concentration-dependent nonlinear responses. Although the combined experimental response exhibits complex behavior, the individual contributions can be investigated through the decomposition of the two-dimensional data structure.

The proposed approach incorporates component-wise calibration relationships into MCR-ALS to account for these concentration-dependent responses during matrix decomposition.

## Methodology

### 1. Two-dimensional Data Decomposition

The algorithm decomposes an augmented experimental data matrix according to the bilinear model:

\[
D = CS + E
\]

where:

- \(D\) represents the augmented experimental data matrix.
- \(C\) contains the resolved concentration profiles.
- \(S\) contains the resolved signal profiles.
- \(E\) represents the residual matrix.

The decomposition is performed using an alternating least-squares optimization procedure.

### 2. Component-wise Concentration–Response Relationships

The proposed method incorporates component-wise quadratic calibration relationships into the MCR-ALS optimization.

For the first two resolved components, the procedure consists of:

1. Integration of the resolved concentration profiles for each experimental run.
2. Calculation of mean integrated responses at each calibration concentration level.
3. Fitting of second-degree polynomial relationships between the known calibration concentrations and the corresponding mean integrated responses.
4. Calculation of scaling ratios from the fitted calibration relationships.
5. Correction of the individual concentration profiles using the corresponding scaling ratios.

The component-wise correction is performed during each ALS iteration, allowing the calibration relationships to influence the resolved concentration profiles throughout the optimization.

### 3. Iterative Optimization

The modified MCR-ALS algorithm incorporates the following operations:

- Updating concentration profiles through least-squares optimization.
- Applying non-negativity constraints.
- Applying optional species-presence constraints.
- Performing component-wise quadratic calibration correction.
- Updating signal profiles through least-squares optimization.
- Evaluating the reconstruction error and lack of fit.
- Retaining the best-performing solution based on LOF improvement.

The algorithm returns the concentration and signal profiles corresponding to the best-performing iteration.

## Repository Contents

| File | Description |
|---|---|
| `ALS_modified.m` | Main MCR-ALS implementation incorporating component-wise quadratic calibration correction. |
| `Component_Wise_Corrconst.m` | Function responsible for calculating component-wise calibration relationships and correcting concentration profiles. |
| `LICENSE` | BSD 3-Clause License. |

## Requirements

- MATLAB.

The implementation includes its own calculation of the lack of fit (LOF) and does not require an external MCR-ALS toolbox for this calculation.

## Data Preparation

The algorithm operates on an augmented two-dimensional experimental data matrix containing measurements from multiple calibration concentration levels and replicate experiments.

The dimensions of the input matrix are:

\[
D \in \mathbb{R}^{(nconc \times nrep \times nr)\times nVariables}
\]

where:

- `nconc`: Number of calibration concentration levels.
- `nrep`: Number of replicate experiments per concentration level.
- `nr`: Number of data points belonging to each experimental run.
- `nVariables`: Number of measured variables.

The experimental runs must be arranged consecutively, with replicates belonging to the same calibration concentration level grouped together.

The ordering must correspond to the sequence of calibration concentrations provided in `exp_conc`.

## Selection of the Number of Components

The number of components, `p`, must be selected before applying the modified algorithm.

The selection should be based on the experimental noise level and the convergence behavior of conventional bilinear MCR-ALS, as described in the associated research methodology.

At least two components are required because the component-wise quadratic calibration correction is applied to the first two components.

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

Optional species-presence constraints can be supplied:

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
| `Initial` | Initial estimate of either the concentration matrix \(C\) or signal matrix \(S\). |
| `p` | Number of components (at least 2). |
| `nconc` | Number of calibration concentration levels. |
| `nrep` | Number of replicate experiments per concentration level. |
| `exp_conc` | Vector containing the known calibration concentrations. |
| `ispnew` | Optional species-presence constraint matrix with dimensions `(nconc*nrep) × p`. |
| `options` | Optional structure controlling algorithm and display settings. |

### Initial Matrix

The initial estimate can be provided in either of the following forms:

- Initial concentration matrix: `(nconc*nrep*nr) × p`.
- Initial signal matrix: `p × nVariables`.

The algorithm determines the initial matrix type from its dimensions.

### Species-Presence Constraints

The optional `ispnew` matrix specifies the presence or absence of individual components in each experimental run.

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

**Note:** `tol` controls the selection of the best-performing iteration based on LOF improvement. It is not an ALS convergence stopping criterion.

### Output Parameters

| Output | Description |
|---|---|
| `Cest` | Resolved concentration profiles from the best-performing iteration. |
| `Sest` | Resolved signal profiles from the best-performing iteration. |
| `SSE` | Sum of squared reconstruction errors calculated across iterations. |
| `C1_best_pre` | First concentration profile before component-wise correction at the best iteration. |
| `C2_best_pre` | Second concentration profile before component-wise correction at the best iteration. |

## Component-wise Calibration Function

The component-wise correction procedure can also be used independently:

```matlab
[C1new, C2new, CTnew, fitresult] = ...
    Component_Wise_Corrconst(C1, C2, nconc, nrep, exp_conc);
```

An optional species-presence constraint matrix can be supplied:

```matlab
[C1new, C2new, CTnew, fitresult] = ...
    Component_Wise_Corrconst(C1, C2, nconc, nrep, exp_conc, ispnew);
```

The function returns the corrected concentration profiles of the first two components, their combined profile, and a structure containing polynomial coefficients, coefficients of determination, and scaling ratios.

## Citation

If you use this implementation in your research, please cite the software.

**Software citation:**

To be added following the first archived software release and DOI assignment.

An associated research article describing the method will be referenced here once publicly available.

## License

This project is distributed under the BSD 3-Clause License.

Copyright (c) 2026, Competency Center for Chemometrics Mannheim.

You are free to use, modify, and redistribute this software under the terms and conditions specified in the [LICENSE](LICENSE) file.
