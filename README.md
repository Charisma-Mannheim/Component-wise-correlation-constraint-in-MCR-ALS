# Component-wise Correlation Constraint in MCR-ALS

## Overview

This repository provides a MATLAB implementation of a modified Multivariate Curve Resolution–Alternating Least Squares (MCR-ALS) algorithm incorporating component-wise concentration–response relationships.

The method was developed to decompose augmented two-dimensional analytical datasets in which the contributions of individual chemical components exhibit concentration-dependent nonlinear responses.

By incorporating component-specific calibration relationships directly into the iterative MCR-ALS optimization, the approach aims to improve the resolution of concentration and signal profiles while reducing rotational ambiguity.

The method was developed and evaluated for the analysis of methanol using drift-tube ion mobility spectrometry (DTIMS), where concentration-dependent changes in ionization chemistry lead to multiple methanol-related signal contributions.

## Scientific Background and Motivation

MCR-ALS is a multivariate decomposition method that resolves an experimental data matrix into concentration and signal profiles.

However, in analytical systems involving concentration-dependent chemical or ionization processes, individual component responses may deviate from conventional linear calibration behavior.

In drift-tube ion mobility spectrometry (DTIMS), methanol gives rise to two distinguishable methanol-related responses. Their relative contributions change with methanol concentration due to concentration-dependent ionization chemistry. Importantly, although the individual responses exhibit different concentration-dependent behaviors, their combined response is related to the total methanol concentration.

These characteristics introduce challenges for conventional bilinear MCR-ALS, as the relative contributions of the two responses are not constant across the calibration range. The proposed approach addresses this issue by incorporating component-wise concentration–response relationships directly into the MCR-ALS optimization, enabling the simultaneous resolution of the two concentration profiles and their corresponding signal profiles.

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

- MATLAB (tested with MATLAB R2022b or later).

The implementation is self-contained, apart from the dependency between ALS_modified.m and Component_Wise_Corrconst.m. Both files must be available in the MATLAB path. The code includes its own calculation of the lack of fit (LOF).

## Data Preparation

### Input Data Matrix

The algorithm operates on an augmented two-dimensional experimental data matrix containing measurements from multiple calibration concentration levels and replicate experiments.

Each experimental run contributes nr rows to the augmented matrix. Therefore, the dimensions (number of rows × number of columns) of the input matrix are:

**D: (nconc × nrep × nr) × nVariables**

where:

- `nconc`: Number of calibration concentration levels.
- `nrep`: Number of replicate experiments per concentration level.
- `nr`: Number of rows (data points) corresponding to each experimental run.
- `nVariables`: Number of measured variables (columns) in the data matrix.

**Notation:** `D` (nAnalyses × nVariables) is made of `nruns = nconc·nrep` runs stacked vertically, each with `nr = nAnalyses / nruns` rows. The runs are
ordered by calibration level, with the replicates of a level next to each other.

**Data organization is important** The experimental runs must be arranged consecutively, with all replicates belonging to the same calibration concentration level grouped together. The concentration levels must follow the same order as the values provided in `exp_conc`.

This ordering is required for the component-wise correction procedure to correctly associate each experimental run with its corresponding calibration concentration.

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

**Note:** `tol` controls the selection of the best-performing iteration based on LOF improvement. It is not an ALS convergence stopping criterion. The iteration is kept as the best solution if its LOF is lower than the best so far by more than `tol` (LOF percentage points).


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

## Test data 

| Variable | Size / value | Content |
|---|---|---|
| `Daug` | 77166 × 1381 double | 27 runs × 2858 rows, 1381 variables |
| `Cinitial` | 77166 × 4 double | initial concentration estimates (p = 4) |
| `ispnew` | 27 × 4 double | runs 1–3 (concentration 0): components 1 and 2 absent (0); all else NaN |
| `exp_conc` | 1 × 9 | 0 20 35 50 75 100 125 150 200 |
| `nconc`, `nrep` | 9 levels × 3 replicates |


## Validation

See [`VALIDATION.md`](VALIDATION.md). On the supplied data, the default
settings return iteration 6 with LOF = 9.255 % (R² = 99.14 %), and the
blank runs stay exactly zero for components 1 and 2.
Run `tests/test_ALS_modified.m` to repeat the checks.


## Citation

If you use this implementation in your research, please cite the software.

**Software citation:**

To be added following the first archived software release and DOI assignment.

An associated research article describing the method will be referenced here once publicly available.

## License

This project is distributed under the BSD 3-Clause License.

Copyright (c) 2026, Competency Center for Chemometrics Mannheim.

You are free to use, modify, and redistribute this software under the terms and conditions specified in the [LICENSE](LICENSE) file.
