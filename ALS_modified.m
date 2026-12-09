function [Cest, Sest, SSE, C1_best_pre, C2_best_pre] = ALS_modified(D, Initial, p, nconc, nrep, exp_conc, ispnew, options)
% ALS_MODIFIED Multivariate Curve Resolution-Alternating Least Squares
% (MCR-ALS) with component-wise quadratic calibration constraints and
% optional species-presence (zero) constraints.
%
% DESCRIPTION:
%   Decomposes an augmented experimental data matrix D into concentration
%   profiles C and pure spectral profiles S (D ≈ C * S) via Alternating
%   Least Squares. In each iteration, non-negativity, species-presence
%   (zero) constraints, and a component-wise quadratic calibration
%   constraint (Component_Wise_Corrconst) are applied to the first two
%   components to reduce rotational ambiguity.
%
% SYNTAX:
%   [Cest, Sest, SSE, C1_best_pre, C2_best_pre] = ALS_modified(D, Initial, p, nconc, nrep, exp_conc)
%   [...] = ALS_modified(D, Initial, p, nconc, nrep, exp_conc, ispnew)
%   [...] = ALS_modified(D, Initial, p, nconc, nrep, exp_conc, ispnew, options)
%
% INPUTS:
%   D         : Data matrix of size (nAnalyses x nVariables), where
%               nAnalyses = nconc * nrep * nr.
%   Initial   : Initial estimate of either C (nAnalyses x p) or S (p x nVariables).
%   p         : Number of components (must be >= 2).
%   nconc     : Number of calibration concentration levels.
%   nrep      : Number of replicate experiments per concentration level.
%   exp_conc  : Vector of known calibration concentrations (1 x nconc).
%   ispnew    : (Optional) Species-presence constraint matrix of size
%               (nruns x p), where nruns = nconc * nrep. Entries equal to 0
%               force the corresponding component profile to zero; NaN or
%               non-zero entries leave it unconstrained. Default: NaN(nruns, p).
%   options   : (Optional) Struct with fields:
%                 .maxIter   - Maximum ALS iterations (default: 30)
%                 .tol       - Minimum LOF improvement tolerance (default: 1e-4)
%                 .showPlots - Enable live and final plotting (default: true)
%                 .verbose   - Print iteration progress (default: true)
%
% OUTPUTS:
%   Cest        : Resolved concentration profiles from the best iteration (nAnalyses x p).
%   Sest        : Resolved spectral profiles from the best iteration (p x nVariables).
%   SSE         : Sum of squared errors for each iteration (1 x maxIter).
%   C1_best_pre : Pre-constraint profile of component 1 at the best iteration.
%   C2_best_pre : Pre-constraint profile of component 2 at the best iteration.
%
% DEPENDENCIES:
%   Component_Wise_Corrconst.m
%
% LICENSE:
%   MIT License (see LICENSE file in the repository root).

% =========================================================================
% 1. INPUT VALIDATION & DEFAULTS
% =========================================================================
% Verify that at least 2 components are modeled (required by Component_Wise_Corrconst)
if p < 2
    error('ALS_modified:InvalidComponents', ...
        'Number of components p must be at least 2.');
end

% Verify that the row dimension of D is evenly divisible by total runs
nruns = nconc * nrep;
[nrows, ~] = size(D);
nr = nrows / nruns;

if nr ~= floor(nr)
    error('ALS_modified:InvalidDimensions', ...
        'Number of rows in D (%d) must be divisible by nconc * nrep (%d).', ...
        nrows, nruns);
end

% Default to unconstrained species presence (all NaN) if ispnew is omitted
if nargin < 7 || isempty(ispnew)
    ispnew = NaN(nruns, p);
end

% Set default algorithm and display options (supports headless batch runs)
opts.maxIter   = 30;
opts.tol       = 1e-4;
opts.showPlots = true;
opts.verbose   = true;

if nargin >= 8 && isstruct(options)
    fields = fieldnames(options);
    for f = 1:numel(fields)
        if isfield(opts, fields{f})
            opts.(fields{f}) = options.(fields{f});
        end
    end
end

% =========================================================================
% 2. INITIALIZATION
% =========================================================================
% Explicitly check dimensions of Initial to determine whether C or S was
% provided, then compute the complementary matrix via Moore-Penrose pinv.
if size(Initial, 1) == nrows && size(Initial, 2) == p
    % Initial estimate is the concentration matrix C -> solve S = C^+ * D
    Cest = Initial;
    Sest = pinv(Cest) * D;
elseif size(Initial, 1) == p && size(Initial, 2) == size(D, 2)
    % Initial estimate is the spectral matrix S -> solve C = D * S^+
    Sest = Initial;
    Cest = D * pinv(Sest);
else
    error('ALS_modified:InvalidInitial', ...
        'Initial must have size (%d x %d) for C or (%d x %d) for S.', ...
        nrows, p, p, size(D, 2));
end

% =========================================================================
% 3. ALS SETTINGS & PREALLOCATION
% =========================================================================
maxIter  = opts.maxIter;
tol      = opts.tol;
bestLOF  = Inf;
bestIter = 1;

% Preallocate convergence tracking arrays
SSE_all = zeros(1, maxIter);
r2new   = zeros(1, maxIter);
lofnew  = zeros(1, maxIter);

% Track best-performing matrices and pre-constraint profiles
Cbest       = Cest;
Sbest       = Sest;
C1_best_pre = Cest(:, 1);
C2_best_pre = Cest(:, 2);

% Create dedicated figure handles so existing user figures are not overwritten
if opts.showPlots
    figALS  = figure('Name', 'MCR-ALS Profiles', 'NumberTitle', 'off');
    figCorr = figure('Name', 'Calibration Constraint Diagnostics', 'NumberTitle', 'off');
end

% =========================================================================
% 4. ALS LOOP
% =========================================================================
for i = 1:maxIter
    % ---------------------------------------------------------------------
    % Step A: Update Concentration Profiles (C)
    % ---------------------------------------------------------------------
    % Least-squares update of C followed by non-negativity constraint
    Cest = D * pinv(Sest);
    Cest(Cest < 0) = 0;

    % Store unconstrained profiles of components 1 and 2 for diagnostics
    C1_pre = Cest(:, 1);
    C2_pre = Cest(:, 2);

    % Apply component-wise quadratic calibration constraint
    [C1new, C2new] = Component_Wise_Corrconst(C1_pre, C2_pre, nconc, nrep, exp_conc, ispnew);
    Cest(:, 1) = C1new;
    Cest(:, 2) = C2new;

    % Enforce species-presence (zero) constraints across all runs and components
    for l = 1:nruns
        idxStart = (l - 1) * nr + 1;
        idxEnd   = l * nr;
        for m = 1:p
            if ~isnan(ispnew(l, m)) && ispnew(l, m) == 0
                Cest(idxStart:idxEnd, m) = 0;
            end
        end
    end

    % ---------------------------------------------------------------------
    % Step B: Update Spectral Profiles (S)
    % ---------------------------------------------------------------------
    % Least-squares update of S
    Sest = pinv(Cest) * D;

    % Flip spectral sign if a component is predominantly negative
    for k = 1:p
        if abs(min(Sest(k, :))) > max(Sest(k, :))
            Sest(k, :) = -Sest(k, :);
        end
    end

    % Enforce non-negativity on spectra
    Sest(Sest < 0) = 0;

    % Normalize each spectrum to unit L2 norm to eliminate scale ambiguity
    for k = 1:p
        rowNorm = norm(Sest(k, :), 2);
        if rowNorm > 0
            Sest(k, :) = Sest(k, :) / rowNorm;
        end
    end

    % ---------------------------------------------------------------------
    % Step C: Calculate Reconstruction Error (SSE, LOF, R2)
    % ---------------------------------------------------------------------
    Dhat = Cest * Sest;
    SSE_all(i) = sum((D(:) - Dhat(:)).^2);
    [r2new(i), lofnew(i)] = compute_lof(D, Dhat);

    % ---------------------------------------------------------------------
    % Step D: Save Best Solution
    % ---------------------------------------------------------------------
    % Update best solution only when LOF improves by more than tol to avoid
    % noise-driven overfitting in later iterations.
    if isfinite(lofnew(i)) && lofnew(i) < (bestLOF - tol)
        bestLOF     = lofnew(i);
        bestIter    = i;
        Cbest       = Cest;
        Sbest       = Sest;
        C1_best_pre = C1_pre;
        C2_best_pre = C2_pre;

        if opts.verbose
            fprintf('Iteration %02d | LOF = %.6f%% | R2 = %.4f%% --> LOF improved\n', ...
                i, lofnew(i), r2new(i));
        end
    elseif opts.verbose
        fprintf('Iteration %02d | LOF = %.6f%% | R2 = %.4f%% --> No meaningful improvement\n', ...
            i, lofnew(i), r2new(i));
    end

    % ---------------------------------------------------------------------
    % Step E: Live Diagnostic Plotting
    % ---------------------------------------------------------------------
    if opts.showPlots
        % Figure 1: Resolved C and S profiles
        figure(figALS);
        subplot(2, 1, 1);
        plot(Cest);
        title(sprintf('Iteration = %d', i));
        xlabel('Analysis');
        ylabel('Concentration');

        subplot(2, 1, 2);
        plot(Sest');
        title(sprintf('SSE = %.4g', SSE_all(i)));
        xlabel('Variable');
        ylabel('Spectral intensity');

        % Figure 2: Pre- vs. post-calibration constraint comparison
        CT_pre = C1_pre + C2_pre;
        CTnew  = C1new + C2new;

        figure(figCorr);
        subplot(3, 1, 1);
        plot(C1_pre, 'b-', 'LineWidth', 1.2); hold on;
        plot(C1new, 'r--', 'LineWidth', 1.2); hold off;
        ylabel('Concentration');
        title(sprintf('Iteration = %d - Component 1', i));
        grid on;

        subplot(3, 1, 2);
        plot(C2_pre, 'b-', 'LineWidth', 1.2); hold on;
        plot(C2new, 'r--', 'LineWidth', 1.2); hold off;
        ylabel('Concentration');
        title(sprintf('Iteration = %d - Component 2', i));
        grid on;

        subplot(3, 1, 3);
        plot(CT_pre, 'b-', 'LineWidth', 1.2); hold on;
        plot(CTnew, 'r--', 'LineWidth', 1.2); hold off;
        xlabel('Data point');
        ylabel('Concentration');
        title(sprintf('Iteration = %d - Total Concentration Profile', i));
        grid on;

        drawnow;
        pause(0.05);
    end
end

% =========================================================================
% 5. RETURN BEST SOLUTION & SUMMARY REPORT
% =========================================================================
% Return the iteration with the lowest LOF rather than the final iteration
Cest = Cbest;
Sest = Sbest;
SSE  = SSE_all;

if opts.verbose
    fprintf('\n======================================\n');
    fprintf('            ALS FINISHED              \n');
    fprintf('======================================\n');
    fprintf('Best iteration : %d\n', bestIter);
    fprintf('Best LOF       : %.6f%%\n', bestLOF);
end

% =========================================================================
% 6. FINAL PLOTS FOR BEST SOLUTION
% =========================================================================
if opts.showPlots
    figure(figALS);
    subplot(2, 1, 1);
    plot(Cest);
    title(sprintf('Best solution (iteration = %d)', bestIter));
    xlabel('Analysis');
    ylabel('Concentration');

    subplot(2, 1, 2);
    plot(Sest');
    title(sprintf('Best LOF = %.6f%%', bestLOF));
    xlabel('Variable');
    ylabel('Spectral intensity');

    % Re-run Component_Wise_Corrconst once on the best pre-correction profiles
    [C1_best_new, C2_best_new, CT_best_new, ~] = Component_Wise_Corrconst( ...
        C1_best_pre, C2_best_pre, nconc, nrep, exp_conc, ispnew);
    CT_best_pre = C1_best_pre + C2_best_pre;

    figure(figCorr);
    subplot(3, 1, 1);
    plot(C1_best_pre, 'b-', 'LineWidth', 1.2); hold on;
    plot(C1_best_new, 'r--', 'LineWidth', 1.2); hold off;
    ylabel('Concentration');
    title(sprintf('BEST Iteration (%d) - Component 1', bestIter));
    legend('Pre-correction C1', 'Constrained C1', 'Location', 'northwest');
    grid on;

    subplot(3, 1, 2);
    plot(C2_best_pre, 'b-', 'LineWidth', 1.2); hold on;
    plot(C2_best_new, 'r--', 'LineWidth', 1.2); hold off;
    ylabel('Concentration');
    title(sprintf('BEST Iteration (%d) - Component 2', bestIter));
    legend('Pre-correction C2', 'Constrained C2', 'Location', 'northwest');
    grid on;

    subplot(3, 1, 3);
    plot(CT_best_pre, 'b-', 'LineWidth', 1.2); hold on;
    plot(CT_best_new, 'r--', 'LineWidth', 1.2); hold off;
    xlabel('Data point');
    ylabel('Concentration');
    title(sprintf('BEST Iteration (%d) - Total Concentration Profile', bestIter));
    legend('Pre-correction CT', 'Constrained CT', 'Location', 'northwest');
    grid on;
end

end

% =========================================================================
% LOCAL HELPER: LACK OF FIT (LOF) & EXPLAINED VARIANCE (R2)
% =========================================================================
% Self-contained replacement for external MCR-ALS toolbox lof() function:
%   LOF(%) = 100 * sqrt( sum((D - Dhat)^2) / sum(D^2) )
%   R2(%)  = 100 * ( 1 - sum((D - Dhat)^2) / sum(D^2) )
function [r2, lof_pct] = compute_lof(D, Dhat)
    ss_res = sum((D(:) - Dhat(:)).^2);
    ss_tot = sum(D(:).^2);
    if ss_tot == 0
        lof_pct = NaN;
        r2      = NaN;
    else
        lof_pct = 100 * sqrt(ss_res / ss_tot);
        r2      = 100 * (1 - ss_res / ss_tot);
    end
end