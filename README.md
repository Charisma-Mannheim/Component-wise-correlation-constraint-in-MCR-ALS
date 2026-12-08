# Component-wise Correlation Constraint in MCR-ALS

## Overview

This repository contains a MATLAB implementation of a modified Multivariate Curve Resolution–Alternating Least Squares (MCR-ALS) algorithm incorporating a component-wise correlation constraint.

The approach was developed to address concentration-dependent nonlinear responses in analytical measurements, particularly when changes in the underlying physicochemical processes lead to multiple analyte-related contributions.

Unlike conventional correlation-constrained approaches that consider the overall analytical response, the proposed implementation allows individual resolved concentration profiles to be corrected using component-specific calibration relationships. This enables the simultaneous calibration of multiple concentration-dependent responses within the MCR-ALS framework.

The methodology was investigated in the context of methanol quantification using drift-tube ion mobility spectrometry (DTIMS).

## Scientific Background

Ion mobility spectrometry (IMS) is a promising analytical technique for rapid gas-phase analysis and real-time process monitoring. However, concentration-dependent changes in ionization chemistry can result in nonlinear analytical responses, particularly at elevated analyte concentrations.

In the case of methanol, different methanol-related ionic contributions may become increasingly important as the analyte concentration changes. Consequently, the overall analytical response may deviate from the conventional bilinear model assumed in MCR-ALS.

The component-wise correlation constraint was developed to address this challenge by incorporating individual calibration relationships into the resolution procedure.

The proposed strategy exploits the second-order structure of analytical data while accounting for the concentration-dependent behaviour of individual resolved components.

## Methodology

The conventional MCR-ALS model describes an experimental data matrix as:

\[
\mathbf{D} = \mathbf{C}\mathbf{S}^{T} + \mathbf{E}
\]

where:

- \(\mathbf{D}\) represents the experimental data matrix.
- \(\mathbf{C}\) contains the concentration profiles.
- \(\mathbf{S}\) contains the corresponding spectral profiles.
- \(\mathbf{E}\) represents the residual matrix.

The proposed implementation incorporates a component-wise correlation constraint into the MCR-ALS procedure.

The correction procedure uses calibration information to adjust the resolved concentration profiles of individual components. This enables component-specific calibration relationships to be incorporated into the iterative resolution process.

The approach was investigated and compared with conventional bilinear and trilinearity-constrained MCR-ALS strategies for the analysis of concentration-dependent DTIMS responses.

For further details regarding the mathematical formulation, experimental design, and performance evaluation, please refer to the associated scientific publication.

## Repository Contents

| File | Description |
|---|---|
| `ALS_modified.m` | Main MATLAB implementation of the modified MCR-ALS algorithm. |
| `Component_Wise_Corrconst.m` | Function implementing the component-wise correlation constraint. |

## Requirements

- MATLAB.
- Experimental data matrix and appropriate initial estimates.
- Calibration information corresponding to the experimental design.

## Installation

1. Download or clone this repository.
2. Add the repository directory to the MATLAB search path.

```matlab
addpath(genpath('path_to_repository'))
```

## Usage

The main algorithm can be called using the following syntax:

```matlab
[Cest, Sest, SSE, C1_best_pre, C2_best_pre] = ...
    ALS_modified(D, Initial, p, nconc, nrep, exp_conc, ispnew);
```

A detailed description of the input and output parameters, together with a reproducible MATLAB example, will be provided in the `examples` directory.

## Citation

If you use this implementation in your research, please cite the associated publication:

**[Publication reference and DOI to be added.]**

## License

This project is distributed under the MIT License. See the `LICENSE` file for details.
