function [C1new, C2new, CTnew, fitresult] = Component_Wise_Corrconst(C1, C2, nconc, nrep, exp_conc, ispnew)
% COMPONENT_WISE_CORRCONST Apply component-wise quadratic calibration
% constraints to MCR-ALS concentration profiles with optional zero-presence
% enforcement.
%
% DESCRIPTION:
%   Constrains the integrated areas of components 1 and 2 so that their
%   mean responses across calibration concentration levels follow a degree-2
%   polynomial calibration curve, reducing rotational ambiguity during
%   MCR-ALS optimization.
%
% SYNTAX:
%   [C1new, C2new, CTnew, fitresult] = Component_Wise_Corrconst(C1, C2, nconc, nrep, exp_conc)
%   [C1new, C2new, CTnew, fitresult] = Component_Wise_Corrconst(C1, C2, nconc, nrep, exp_conc, ispnew)
%
% INPUTS:
%   C1       : Concentration profile of component 1 (nAnalyses x 1).
%   C2       : Concentration profile of component 2 (nAnalyses x 1).
%   nconc    : Number of calibration concentration levels (>= 3 recommended).
%   nrep     : Number of replicate experiments per concentration level.
%   exp_conc : Vector of known calibration concentrations (1 x nconc or nconc x 1).
%   ispnew   : (Optional) Species-presence constraint matrix (nruns x p),
%              where nruns = nconc * nrep. Entries equal to 0 force the
%              corresponding replicate profile to zero and exclude it from
%              mean area calculations. Default: NaN(nruns, 2).
%
% OUTPUTS:
%   C1new     : Constrained concentration profile of component 1.
%   C2new     : Constrained concentration profile of component 2.
%   CTnew     : Constrained total concentration profile (C1new + C2new).
%   fitresult : Struct containing quadratic polynomial coefficients (p1, p2, pT),
%               coefficients of determination (R2_1, R2_2, R2_T), and
%               scaling ratios (ratio1, ratio2, ratioT).
%
% LICENSE:
%   MIT License (see LICENSE file in the repository root).

% =========================================================================
% 1. INPUT VALIDATION
% =========================================================================
nexp     = nconc * nrep;      % Total number of replicate runs
nr       = length(C1) / nexp; % Number of data points per run
exp_conc = exp_conc(:)';      % Force row vector to prevent orientation mismatches

if length(C1) ~= length(C2) || nr ~= floor(nr)
    error('Component_Wise_Corrconst:InvalidDimensions', ...
        'C1 and C2 must have equal lengths divisible by nconc * nrep.');
end
if length(exp_conc) ~= nconc
    error('Component_Wise_Corrconst:InvalidExpConc', ...
        'exp_conc must contain exactly nconc (%d) concentration levels.', nconc);
end
if nconc < 3
    warning('Component_Wise_Corrconst:UnderdeterminedFit', ...
        'At least 3 concentration levels are recommended for a degree-2 polynomial fit.');
end

% Default to unconstrained species presence if ispnew is omitted
if nargin < 6 || isempty(ispnew)
    ispnew = NaN(nexp, 2);
end

hasCol2 = size(ispnew, 2) >= 2;

% =========================================================================
% 2. ENFORCE ZERO-PRESENCE CONSTRAINTS
% =========================================================================
% Zero out absent species before area integration so they do not contribute
% spurious signal to the calibration fit.
for i = 1:nexp
    start_idx = (i - 1) * nr + 1;
    end_idx   = i * nr;
    if ~isnan(ispnew(i, 1)) && ispnew(i, 1) == 0
        C1(start_idx:end_idx) = 0;
    end
    if hasCol2 && ~isnan(ispnew(i, 2)) && ispnew(i, 2) == 0
        C2(start_idx:end_idx) = 0;
    end
end

% =========================================================================
% 3. INTEGRATE AREAS PER EXPERIMENT
% =========================================================================
% Sum profile points within each run to obtain integrated areas per replicate
A1 = zeros(1, nexp);
A2 = zeros(1, nexp);
for i = 1:nexp
    start_idx = (i - 1) * nr + 1;
    end_idx   = i * nr;
    A1(i) = sum(C1(start_idx:end_idx));
    A2(i) = sum(C2(start_idx:end_idx));
end

% =========================================================================
% 4. MEAN AREAS PER CONCENTRATION LEVEL (EXCLUDING FORCED ZEROS)
% =========================================================================
% Group replicates by concentration level and average only valid (non-zeroed)
% replicates so intentionally absent runs do not skew the calibration mean.
A1_mean = zeros(1, nconc);
A2_mean = zeros(1, nconc);

for c = 1:nconc
    idx = (c - 1) * nrep + 1 : c * nrep;

    valid1 = isnan(ispnew(idx, 1)) | ispnew(idx, 1) ~= 0;
    if any(valid1)
        A1_mean(c) = mean(A1(idx(valid1)));
    end

    if hasCol2
        valid2 = isnan(ispnew(idx, 2)) | ispnew(idx, 2) ~= 0;
        if any(valid2)
            A2_mean(c) = mean(A2(idx(valid2)));
        end
    else
        A2_mean(c) = mean(A2(idx));
    end
end
AT_mean = A1_mean + A2_mean;

% =========================================================================
% 5. QUADRATIC CALIBRATION FIT & SCALING RATIOS
% =========================================================================
% Fit degree-2 polynomials to mean areas vs. known calibration concentrations
p1 = polyfit(exp_conc, A1_mean, 2);
p2 = polyfit(exp_conc, A2_mean, 2);
pT = polyfit(exp_conc, AT_mean, 2);

% Evaluate fitted areas at each calibration level
A1_fit = polyval(p1, exp_conc);
A2_fit = polyval(p2, exp_conc);
AT_fit = polyval(pT, exp_conc);

% Compute goodness-of-fit (R^2) safely
R2_1 = safe_r2(A1_mean, A1_fit);
R2_2 = safe_r2(A2_mean, A2_fit);
R2_T = safe_r2(AT_mean, AT_fit);

% Compute scaling ratios (A_fit / A_mean), guarding against division by zero
ratio1 = ones(1, nconc);
ratio2 = ones(1, nconc);
ratioT = ones(1, nconc);

ratio1(A1_mean ~= 0) = A1_fit(A1_mean ~= 0) ./ A1_mean(A1_mean ~= 0);
ratio2(A2_mean ~= 0) = A2_fit(A2_mean ~= 0) ./ A2_mean(A2_mean ~= 0);
ratioT(AT_mean ~= 0) = AT_fit(AT_mean ~= 0) ./ AT_mean(AT_mean ~= 0);

% Package calibration diagnostics into output struct
fitresult.p1     = p1;
fitresult.p2     = p2;
fitresult.pT     = pT;
fitresult.R2_1   = R2_1;
fitresult.R2_2   = R2_2;
fitresult.R2_T   = R2_T;
fitresult.ratio1 = ratio1;
fitresult.ratio2 = ratio2;
fitresult.ratioT = ratioT;

% =========================================================================
% 6. APPLY SCALING RATIOS TO CONCENTRATION PROFILES
% =========================================================================
% Scale each replicate profile by its concentration level's ratio while
% keeping zero-constrained runs strictly at zero.
C1new = C1;
C2new = C2;

for i = 1:nexp
    c_idx     = ceil(i / nrep);
    start_idx = (i - 1) * nr + 1;
    end_idx   = i * nr;

    if ~isnan(ispnew(i, 1)) && ispnew(i, 1) == 0
        C1new(start_idx:end_idx) = 0;
    else
        C1new(start_idx:end_idx) = C1(start_idx:end_idx) * ratio1(c_idx);
    end

    if hasCol2 && ~isnan(ispnew(i, 2)) && ispnew(i, 2) == 0
        C2new(start_idx:end_idx) = 0;
    else
        C2new(start_idx:end_idx) = C2(start_idx:end_idx) * ratio2(c_idx);
    end
end

CTnew = C1new + C2new;

end

% =========================================================================
% LOCAL HELPER: SAFE COEFFICIENT OF DETERMINATION (R^2)
% =========================================================================
% Returns NaN instead of Inf/error if all observed mean areas are identical.
function r2 = safe_r2(y_obs, y_fit)
    ss_tot = sum((y_obs - mean(y_obs)).^2);
    if ss_tot == 0
        r2 = NaN;
    else
        r2 = 1 - sum((y_obs - y_fit).^2) / ss_tot;
    end
end