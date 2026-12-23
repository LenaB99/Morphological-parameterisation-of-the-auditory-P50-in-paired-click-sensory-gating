% Code used for statistical analysis.
% Paper : Bogdanowicz et al., Morphological parameterisation of the auditory 
%         P50 in paired-click sensory gating: an exploratory study in 
%         anorexia nervosa
%
% P50 sensory gating, HC vs AN: all analyses and figures.
%
%   HOW TO RUN
%     Put this .m file and revData_36.xlsx in one folder, make it MATLAB's
%     current folder.
%     Everything (analyses, tables, figures) is in this single file; no
%     other .m files are needed. Requires MATLAB R2016b or newer and the
%     Statistics and Machine Learning Toolbox.
%
%   INPUT  revData_36.xlsx, one row per participant:
%     column 1  Subject
%     column 2  Group ('HC' for controls; 'AN' or 'AP' for patients)
%     then, for each of 9 P50 parameters, four columns in this order
%       EP1_P50_<name>, EP2_P50_<name>, P50_<name>_difference (EP1 - EP2),
%       P50_<name>_ratio (EP2/EP1). Differences and ratios are READ from the
%       file, never recalculated (they are only checked for consistency).
%     OPTIONAL: a column named 'Age' (years) anywhere after column 2. If it
%       is present, age is compared between the groups and the four
%       nominally significant measures are adjusted for it. If it is absent,
%       the groups are compared from the summary statistics of Table 1
%       (settings ageSummaryAN / ageSummaryHC below).
%
%   OUTPUT (written to the current folder)
%     P50_between_results.xlsx         HC vs AN, one row per measure (36 rows)
%     P50_within_results.xlsx          EP1 vs EP2, one row per parameter and group
%     P50_classification_results.xlsx  nested cross-validation (selection-adjusted)
%     figures_between\B1..B4.fig and figures_within\W1..W3.fig
%     All 7 figures stay open for manual polishing. Workspace variables:
%     S (between-group results), C (classification), W (within-group
%     results), MDE (minimum detectable effects), AGE (age analysis),
%     figB, figW (figure handles).
%
%
%   ANALYSES
%     Between groups (36 measures): Wilcoxon rank-sum p; Benjamini-Hochberg,
%       Holm, Bonferroni and Westfall-Young maxT (permutation) corrections;
%       Cliff's delta with 95% CI (Feng & Cliff 2004).
%     Classification: nested leave-one-out CV (selection of measure and
%       direction inside each fold), AUC with 95% CI, sensitivity and
%       specificity with exact CIs, permutation p of the whole nested
%       procedure; nested repeated stratified 5-fold CV as a check.
%     Power: smallest population Cliff's delta detectable with 80% power
%       for the actual group sizes, at alpha = 0.05 and at 0.05/36.
%     Within groups (9 parameters x 2 groups = 18 tests): Wilcoxon
%       signed-rank p on the stored difference EP1 - EP2; the same four
%       corrections (maxT with sign-flip permutations); matched-pairs
%       rank-biserial r with 95% BCa bootstrap CI.
%
%   REPRODUCIBILITY
%     The random-number generator is reset to SEED before each analysis,
%     so every run gives identical results. Only maxT p, permutation p,
%     5-fold AUC, power simulations and bootstrap CIs depend on random
%     draws at all.

clear; close all; clc;                      % start from a clean workspace

%% ======================================================================
%  1. SETTINGS
%  ======================================================================
dataFile     = 'revData_36.xlsx';           % input data (see header)
labelHC      = 'HC';                        % group label of controls
labelAN      = {'AN', 'AP'};                % accepted labels of patients (positive class)
alpha        = 0.05;                        % FDR level / significance level
nPerm        = 1e5;                         % permutations for maxT corrections
nPermCV      = 1000;                        % permutations for the nested-CV p-value
kFold        = 5;                           % folds for the repeated k-fold CV
kRepeats     = 200;                         % repeats of the k-fold CV
nBoot        = 5000;                        % bootstrap resamples for CI of r
nSimPower    = 5000;                        % simulated data sets per effect size (power)
targetPower  = 0.80;                        % power for the minimum detectable effect
SEED         = 1;                           % random seed (fixed = reproducible)
nTop         = 4;                           % measures shown in Fig. B4 and adjusted for age
ageSummaryAN = [20.85 5.71];                % Table 1: mean, SD of age in AN (used if no Age column)
ageSummaryHC = [25.63 4.47];                % Table 1: mean, SD of age in HC
saveFormats  = {'fig'};                     % {} = do not save; add 'pdf'/'png' if wanted
outBetween   = 'P50_between_results.xlsx';  % results table, HC vs AN
outWithin    = 'P50_within_results.xlsx';   % results table, EP1 vs EP2
outClass     = 'P50_classification_results.xlsx';   % nested cross-validation

%% ======================================================================
%  2. READ AND CHECK THE DATA
%  ======================================================================
try                                                         % keep original column names
    T = readtable(dataFile, 'VariableNamingRule', 'preserve');   % R2020b and newer
catch
    T = readtable(dataFile, 'PreserveVariableNames', true);      % older releases
end
vn    = T.Properties.VariableNames;          % all column names
grp   = strtrim(upper(string(T{:, 2})));     % column 2 = group labels (upper case)
isAN  = ismember(grp, labelAN);              % logical: true for patients
if any(~isAN & grp ~= labelHC)               % refuse unknown labels
    error('Column 2 must contain only "%s" or one of: %s.', labelHC, strjoin(labelAN, ', '));
end
iAge  = find(strcmpi(vn, 'Age'));            % optional age column
age   = [];                                  % stays empty if there is no age column
if ~isempty(iAge)
    age = T{:, iAge(1)};                     % age in years
    fprintf('Age column found: age will be analysed per participant.\n');
end
mCols = setdiff(3:numel(vn), iAge, 'stable');% measure columns = all after column 2 except Age
names = vn(mCols);                           % the measure names
X     = T{:, mCols};                         % numeric data, participants x measures
[N, M] = size(X);                            % N participants, M measures
P     = M / 4;                               % number of parameters (4 columns each)
if mod(M, 4) ~= 0
    error('Expected 4 columns per parameter, found %d measure columns.', M);
end

% Check the expected order EP1, EP2, difference, ratio for every parameter
params = cell(1, P);                         % parameter names, e.g. 'latency'
for j = 1:P
    c = 4 * (j - 1);                         % offset of this parameter's columns
    ok = startsWith(names{c + 1}, 'EP1_') && startsWith(names{c + 2}, 'EP2_') && ...
         endsWith(names{c + 3}, '_difference') && endsWith(names{c + 4}, '_ratio');
    if ~ok
        error('Columns %d-%d are not EP1, EP2, difference, ratio: %s', ...
              c + 3, c + 6, strjoin(names(c + 1:c + 4), ', '));
    end
    params{j} = names{c + 1}(9:end);         % strip 'EP1_P50_'
end

E1 = X(:, 1:4:end);                          % EP1 values, participants x parameters
E2 = X(:, 2:4:end);                          % EP2 values
D  = X(:, 3:4:end);                          % stored difference EP1 - EP2
R  = X(:, 4:4:end);                          % stored ratio EP2 / EP1

% Consistency check only: stored values are what the analysis uses
for j = 1:P
    sc = median(abs(E1(~isnan(E1(:, j)), j)));                 % scale for the tolerance
    if max(abs(D(:, j) - (E1(:, j) - E2(:, j)))) > 1e-3 * sc
        warning('%s: stored difference is not EP1 - EP2.', params{j});
    end
    if max(abs(R(:, j) - E2(:, j) ./ E1(:, j))) > 1e-3
        warning('%s: stored ratio is not EP2 / EP1.', params{j});
    end
end
fprintf('Read %d participants (%d %s, %d %s), %d measures = %d parameters x 4\n', ...
        N, sum(~isAN), labelHC, sum(isAN), 'AN', M, P);

%% ======================================================================
%  3. BETWEEN GROUPS: HC vs AN, one test per measure
%  ======================================================================
rng(SEED);                                   % reproducible random draws
S = struct();                                % container for all results
S.names = names(:);                          % measure names
[S.nHC, S.nAN, S.medHC, S.medAN, S.p_raw, S.delta, S.delta_lo, S.delta_hi] = deal(nan(M, 1));
[S.q1HC, S.q3HC, S.q1AN, S.q3AN] = deal(nan(M, 1));
for c = 1:M
    x  = X(:, c);  ok = ~isnan(x);           % this measure, without missing values
    xa = x(ok & isAN);  xh = x(ok & ~isAN);  % patients and controls
    S.nAN(c) = numel(xa);  S.nHC(c) = numel(xh);
    S.medAN(c) = median(xa);  S.medHC(c) = median(xh);          % medians
    [S.q1AN(c), S.q3AN(c)] = hinges(xa);     % lower and upper quartile (Tukey hinges)
    [S.q1HC(c), S.q3HC(c)] = hinges(xh);
    S.p_raw(c) = ranksum(xa, xh);            % Wilcoxon rank-sum test
    [S.delta(c), S.delta_lo(c), S.delta_hi(c)] = cliff_delta_ci(xa, xh, alpha);   % effect size
end

% Multiplicity corrections across the M tests
S.q_BH   = bh_adjust(S.p_raw);               % Benjamini-Hochberg adjusted p (q-values)
S.p_Holm = holm_adjust(S.p_raw);             % Holm step-down
S.p_Bonf = min(S.p_raw * M, 1);              % Bonferroni
fprintf('Between groups: %d maxT permutations ...\n', nPerm);
S.p_maxT = maxT_between(X, isAN, nPerm);     % Westfall-Young permutation step-down

S.X = X;  S.isAN = isAN;  S.alpha = alpha;   % keep data for the figures

% Results table (no per-measure cross-validated AUC any more, see header)
TB = table(S.names, S.nHC, S.nAN, S.medHC, S.q1HC, S.q3HC, S.medAN, S.q1AN, S.q3AN, ...
    S.p_raw, S.q_BH, S.p_Holm, S.p_Bonf, S.p_maxT, S.delta, S.delta_lo, S.delta_hi, ...
    'VariableNames', {'Measure', 'n_HC', 'n_AN', 'Median_HC', 'Q1_HC', 'Q3_HC', ...
    'Median_AN', 'Q1_AN', 'Q3_AN', 'p_raw', 'q_BH', 'p_Holm', 'p_Bonf', 'p_maxT', ...
    'CliffDelta', 'Delta_CIlo', 'Delta_CIhi'});
writetable(TB, outBetween);                  % save to Excel
S.table = TB;

%% ======================================================================
%  3b. CLASSIFICATION: nested cross-validation over all 36 measures
%  ======================================================================
% In every fold the measure with the largest |Cliff's delta| among the
% TRAINING participants is chosen, together with its direction and its
% Youden cut-off; the left-out participant is then scored on that measure.
% Selecting the best of 36 thus happens inside the cross-validation, so
% the resulting AUC is not inflated by the selection.
rng(SEED);                                   % reproducible random draws
C = struct();                                % container for classification results
[C.score, C.pred, C.pick] = nested_loocv(X, isAN);           % out-of-fold scores
[C.AUC, C.AUC_lo, C.AUC_hi] = auc_ci(C.score, isAN, alpha);  % AUC with 95% CI
[C.sens, C.sens_lo, C.sens_hi] = prop_ci(sum(C.pred & isAN), sum(isAN), alpha);    % sensitivity
[C.spec, C.spec_lo, C.spec_hi] = prop_ci(sum(~C.pred & ~isAN), sum(~isAN), alpha); % specificity
fprintf('Nested cross-validation: %d label permutations ...\n', nPermCV);
a0 = zeros(nPermCV, 1);                      % null distribution of the nested-CV AUC
for b = 1:nPermCV
    yp = isAN(randperm(N));                  % shuffle the group labels
    a0(b) = auc_value(nested_loocv(X, yp), yp);   % repeat the WHOLE nested procedure
end
C.p_perm = (1 + sum(a0 >= C.AUC - 1e-12)) / (1 + nPermCV);  % permutation p
C.AUC_null_mean = mean(a0);                  % should be close to 0.5
C.AUC_kfold = nested_kfold_auc(X, isAN, kFold, kRepeats);    % repeated 5-fold check
[u, ~, iu] = unique(C.pick);                 % how often was each measure selected?
C.selected = names(u)';  C.timesSelected = accumarray(iu(:), 1);
TC = table({'nested LOOCV'; sprintf('nested %d-fold (x%d)', kFold, kRepeats)}, ...
    [C.AUC; C.AUC_kfold], [C.AUC_lo; NaN], [C.AUC_hi; NaN], [C.p_perm; NaN], ...
    [C.sens; NaN], [C.sens_lo; NaN], [C.sens_hi; NaN], [C.spec; NaN], [C.spec_lo; NaN], ...
    [C.spec_hi; NaN], 'VariableNames', {'Method', 'AUC', 'AUC_CIlo', 'AUC_CIhi', ...
    'p_perm', 'Sens', 'Sens_CIlo', 'Sens_CIhi', 'Spec', 'Spec_CIlo', 'Spec_CIhi'});
writetable(TC, outClass, 'Sheet', 'performance');            % save to Excel
writetable(table(C.selected, C.timesSelected, 'VariableNames', {'Measure', 'TimesSelected'}), ...
    outClass, 'Sheet', 'selected_measures');
C.table = TC;

%% ======================================================================
%  3c. MINIMUM DETECTABLE EFFECT (power of the rank-sum test)
%  ======================================================================
% Normal data with a location shift are simulated for the actual group
% sizes; the shift is increased until the Wilcoxon rank-sum test reaches
% the target power. The shift is reported as the population Cliff's delta
% it implies, delta = 2*Phi(shift/sqrt(2)) - 1.
rng(SEED);                                   % reproducible random draws
MDE = struct('nAN', sum(isAN), 'nHC', sum(~isAN), 'power', targetPower);
MDE.alphas = [alpha, alpha / M];             % uncorrected and Bonferroni level
MDE.delta  = zeros(size(MDE.alphas));        % minimum detectable |delta|
for a = 1:numel(MDE.alphas)
    MDE.delta(a) = min_detectable_delta(MDE.nAN, MDE.nHC, MDE.alphas(a), targetPower, nSimPower);
end
MDE.ciHalfWidth = median((S.delta_hi - S.delta_lo) / 2);    % typical half-width of the delta CI

%% ======================================================================
%  3d. AGE
%  ======================================================================
AGE = struct();
if isempty(age)
    % Only Table 1 summary statistics: Welch t-test from means and SDs
    [AGE.t, AGE.df, AGE.p] = welch_from_summary(ageSummaryAN, sum(isAN), ageSummaryHC, sum(~isAN));
    AGE.source = 'summary statistics (Table 1)';
else
    % Individual ages: rank-sum test, and age adjustment of the top measures
    AGE.source = 'individual ages';
    AGE.p = ranksum(age(isAN), age(~isAN));  % age difference between the groups
    [AGE.delta, AGE.delta_lo, AGE.delta_hi] = cliff_delta_ci(age(isAN), age(~isAN), alpha);
    [~, o] = sort(S.p_raw);  top = o(1:min(nTop, M));        % nominally strongest measures
    AGE.measure = names(top)';
    [AGE.rho, AGE.p_rho, AGE.p_group_adj, AGE.p_group_unadj] = deal(nan(numel(top), 1));
    for j = 1:numel(top)
        x = X(:, top(j));  ok = ~isnan(x) & ~isnan(age);    % complete cases
        [AGE.rho(j), AGE.p_rho(j)] = corr(x(ok), age(ok), 'Type', 'Spearman');   % age vs measure
        [AGE.p_group_adj(j), AGE.p_group_unadj(j)] = rank_ancova(x(ok), isAN(ok), age(ok));
    end
    writetable(table(AGE.measure, AGE.rho, AGE.p_rho, AGE.p_group_unadj, AGE.p_group_adj, ...
        'VariableNames', {'Measure', 'Spearman_rho_age', 'p_rho', 'p_group_unadjusted', ...
        'p_group_age_adjusted'}), outBetween, 'Sheet', 'age_adjustment');
end

%% ======================================================================
%  4. WITHIN GROUPS: EP1 vs EP2, per parameter and group
%  ======================================================================
rng(SEED);                                   % reproducible random draws
grpName = {labelHC, 'AN'};                   % group 1 = HC, group 2 = AN
grpMask = {~isAN, isAN};                     % row selectors for the two groups
K  = 2 * P;                                  % number of tests; test k = (g-1)*P + j
Wr = struct();                               % container for all results
Wr.params = params(:);  Wr.grpName = grpName;
[Wr.n, Wr.n_supp, Wr.medE1, Wr.medE2, Wr.medD, Wr.medR, Wr.p_raw, Wr.r, Wr.r_lo, Wr.r_hi] = deal(nan(K, 1));
Wr.g = zeros(K, 1);  Wr.j = zeros(K, 1);     % group and parameter index of each test
for g = 1:2
    for j = 1:P
        k = (g - 1) * P + j;  Wr.g(k) = g;  Wr.j(k) = j;
        d = D(grpMask{g}, j);  d = d(~isnan(d));                % stored EP1 - EP2
        Wr.n(k)      = numel(d);
        Wr.n_supp(k) = sum(d > 0);           % participants with EP2 < EP1
        Wr.medE1(k)  = nanmedian_(E1(grpMask{g}, j));
        Wr.medE2(k)  = nanmedian_(E2(grpMask{g}, j));
        Wr.medD(k)   = median(d);
        Wr.medR(k)   = nanmedian_(R(grpMask{g}, j));            % median gating ratio
        Wr.p_raw(k)  = signrank(d);          % Wilcoxon signed-rank test (exact for n <= 15)
        Wr.r(k)      = rank_biserial(d);     % matched-pairs rank-biserial r
        [Wr.r_lo(k), Wr.r_hi(k)] = bca_ci(d, nBoot, alpha);     % BCa bootstrap CI of r
    end
end
Wr.q_BH   = bh_adjust(Wr.p_raw);             % corrections across all K tests
Wr.p_Holm = holm_adjust(Wr.p_raw);
Wr.p_Bonf = min(Wr.p_raw * K, 1);
fprintf('Within groups: %d sign-flip permutations ...\n', nPerm);
Wr.p_maxT = maxT_within(D, grpMask, Wr.g, Wr.j, nPerm);
Wr.E1 = E1;  Wr.E2 = E2;  Wr.R = R;  Wr.isAN = isAN;  Wr.alpha = alpha;   % for the figures
W = Wr;  clear Wr

TW = table(W.params(W.j), grpName(W.g)', W.n, W.n_supp, W.medE1, W.medE2, W.medD, W.medR, ...
    W.p_raw, W.q_BH, W.p_Holm, W.p_Bonf, W.p_maxT, W.r, W.r_lo, W.r_hi, 'VariableNames', ...
    {'Parameter', 'Group', 'n', 'n_EP2_smaller', 'Median_EP1', 'Median_EP2', ...
    'Median_difference', 'Median_ratio', 'p_raw', 'q_BH', 'p_Holm', 'p_Bonf', 'p_maxT', ...
    'r_rb', 'r_CIlo', 'r_CIhi'});
writetable(TW, outWithin);                   % save to Excel
W.table = TW;

%% ======================================================================
%  5. SHORT REPORT IN THE COMMAND WINDOW
%  ======================================================================
fprintf('\nHC vs AN: %d of %d tests with p < %.2f; surviving BH %d, Holm %d, maxT %d\n', ...
    sum(S.p_raw < alpha), M, alpha, sum(S.q_BH <= alpha), sum(S.p_Holm <= alpha), sum(S.p_maxT <= alpha));
fprintf('EP1 vs EP2: %d of %d tests with p < %.2f; surviving BH %d, Holm %d, maxT %d\n', ...
    sum(W.p_raw < alpha), K, alpha, sum(W.q_BH <= alpha), sum(W.p_Holm <= alpha), sum(W.p_maxT <= alpha));
fprintf('Nested CV: AUC = %.2f [%.2f, %.2f], permutation p = %.4f (null mean %.2f); %d-fold AUC = %.2f\n', ...
    C.AUC, C.AUC_lo, C.AUC_hi, C.p_perm, C.AUC_null_mean, kFold, C.AUC_kfold);
fprintf('   sensitivity %.2f, specificity %.2f; selected: %s\n', C.sens, C.spec, ...
    strjoin(cellfun(@(n, k) sprintf('%s (%dx)', n, k), C.selected(:)', num2cell(C.timesSelected(:)'), ...
    'UniformOutput', false), ', '));
fprintf('Minimum detectable |delta| (power %.0f%%): %.2f at alpha = %.3f, %.2f at alpha = %.4f\n', ...
    100 * targetPower, MDE.delta(1), MDE.alphas(1), MDE.delta(2), MDE.alphas(2));
fprintf('Typical half-width of the 95%% CI of delta: %.2f\n', MDE.ciHalfWidth);
if isempty(age)
    fprintf('Age (from %s): Welch t(%.1f) = %.2f, p = %.3f\n', AGE.source, AGE.df, AGE.t, AGE.p);
else
    fprintf('Age (%s): p = %.3f, delta = %.2f\n', AGE.source, AGE.p, AGE.delta);
    for j = 1:numel(AGE.measure)
        fprintf('   %-22s rho(age) = %5.2f, group p unadjusted %.3f, age-adjusted %.3f\n', ...
            AGE.measure{j}, AGE.rho(j), AGE.p_group_unadj(j), AGE.p_group_adj(j));
    end
end
fprintf('Tables written: %s, %s, %s\n', outBetween, outWithin, outClass);

%% ======================================================================
%  6. FIGURES (LaTeX typesetting, all kept open)
%  ======================================================================
figB = figures_between(S, C, nTop, saveFormats);    % B1-B4
figW = figures_within(W, saveFormats);              % W1-W3
fprintf('Done: %d figures open.\n', numel(figB) + numel(figW));


%% ######################################################################
%  LOCAL FUNCTIONS
%  ######################################################################

% ----------------------------------------------------------------------
%  Statistics
% ----------------------------------------------------------------------
function [lo, hi] = hinges(x)
% Tukey hinges: medians of the lower and upper half of the sorted data.
x = sort(x(:));  n = numel(x);  h = ceil(n / 2);   % half size (median shared if n odd)
lo = median(x(1:h));  hi = median(x(n - h + 1:n));
end

function [d, lo, hi] = cliff_delta_ci(x, y, alpha)
% Cliff's delta = P(x > y) - P(x < y), x = AN, y = HC; CI after Feng & Cliff (2004).
m = numel(x);  n = numel(y);
Dm = sign(x(:) - y(:)');                     % dominance matrix (+1, 0, -1)
d  = mean(Dm(:));                            % Cliff's delta
di = mean(Dm, 2);  dj = mean(Dm, 1)';        % row and column means
s2 = (n^2 * sum((di - d).^2) + m^2 * sum((dj - d).^2) - sum((Dm(:) - d).^2)) ...
     / (m * n * (m - 1) * (n - 1));          % Cliff's consistent variance estimate
dv = d;  if abs(d) == 1, dv = sign(d) * (1 - 1 / (m * n)); end   % guard: complete separation
s2 = max(s2, (1 - dv^2) / (m * n - 1));      % lower bound of the variance
z  = sqrt(2) * erfinv(1 - alpha);            % normal quantile (1.96 for alpha = 0.05)
num = d - d^3;                               % asymmetric interval (Feng & Cliff)
rad = z * sqrt(s2) * sqrt((1 - d^2)^2 + z^2 * s2);
den = 1 - d^2 + z^2 * s2;
lo = max(-1, (num - rad) / den);  hi = min(1, (num + rad) / den);
end

function m = nanmedian_(x)
% Median ignoring missing values.
m = median(x(~isnan(x)));
end

function r = midrank(x)
% Ranks with ties replaced by their average rank.
[s, idx] = sort(x(:));  n = numel(s);  r = zeros(n, 1);  i = 1;
while i <= n
    j = i;
    while j < n && s(j + 1) == s(i), j = j + 1; end     % extent of the tie
    r(idx(i:j)) = (i + j) / 2;  i = j + 1;
end
end

function q = bh_adjust(p)
% Benjamini-Hochberg adjusted p-values (q-values).
q = nan(size(p));  ok = find(~isnan(p));  m = numel(ok);
[ps, o] = sort(p(ok));                       % ascending p
qs = ps .* m ./ (1:m)';                      % p * m / rank
for k = m - 1:-1:1, qs(k) = min(qs(k), qs(k + 1)); end   % enforce monotonicity
q(ok(o)) = min(qs, 1);
end

function a = holm_adjust(p)
% Holm step-down adjusted p-values.
a = nan(size(p));  ok = find(~isnan(p));  m = numel(ok);
[ps, o] = sort(p(ok));
a(ok(o)) = min(cummax((m - (1:m)' + 1) .* ps), 1);
end

function pAdj = maxT_between(X, isAN, B)
% Westfall-Young free step-down, statistic |Cliff's delta|; group labels are
% permuted jointly for all measures. Ranks do not change under permutation,
% so delta for every permutation follows from one matrix product.
[N, M] = size(X);  OK = ~isnan(X);  Rk = zeros(N, M);
for c = 1:M, Rk(OK(:, c), c) = midrank(X(OK(:, c), c)); end   % ranks per measure
nTot = sum(OK, 1);  n1 = sum(isAN);
Tobs = abs(delta_from_ranks(isAN(:)', Rk, OK, nTot));           % observed |delta|
[~, o] = sort(Tobs, 'descend');  To = Tobs(o);                   % ordered largest first
cnt = zeros(1, M);  done = 0;
while done < B                                                   % in chunks of 5000
    b = min(5000, B - done);  G = false(b, N);
    for k = 1:b, G(k, randperm(N, n1)) = true; end               % random relabelling
    Tb = abs(delta_from_ranks(G, Rk, OK, nTot));
    U  = fliplr(cummax(fliplr(Tb(:, o)), 2));                    % successive maxima
    cnt = cnt + sum(U >= To - 1e-12, 1);
    done = done + b;
end
ps = cummax((cnt + 1) / (B + 1));                                % monotone adjusted p
pAdj = nan(M, 1);  pAdj(o) = ps;
end

function d = delta_from_ranks(G, Rk, OK, nTot)
% Cliff's delta from rank sums for each row of the group indicator matrix G.
G  = double(G);
n1 = G * double(OK);  n2 = nTot - n1;        % group sizes per measure
U  = G * Rk - n1 .* (n1 + 1) / 2;            % Mann-Whitney U of the AN group
d  = 2 * U ./ (n1 .* n2) - 1;
end

function r = rank_biserial(d)
% Matched-pairs rank-biserial correlation of the differences d (zeros dropped).
d = d(d ~= 0 & ~isnan(d));
if isempty(d), r = 0; return, end
rk = midrank(abs(d));
r = sum(sign(d) .* rk) / sum(rk);            % (positive ranks - negative ranks) / total
end

function [lo, hi] = bca_ci(d, B, alpha)
% BCa bootstrap CI of the rank-biserial r (percentile CI if BCa is undefined).
d = d(~isnan(d));  n = numel(d);  th = rank_biserial(d);
bs = zeros(B, 1);
for b = 1:B, bs(b) = rank_biserial(d(randi(n, n, 1))); end      % resample participants
pl = mean(bs < th) + 0.5 * mean(bs == th);                       % bias-correction input
jk = zeros(n, 1);
for i = 1:n, jk(i) = rank_biserial(d([1:i - 1, i + 1:n])); end  % jackknife
u = mean(jk) - jk;  acc = sum(u.^3) / (6 * sum(u.^2)^1.5);       % acceleration
za = sqrt(2) * erfinv(2 * [alpha / 2, 1 - alpha / 2] - 1);       % normal quantiles
if pl <= 0 || pl >= 1 || ~isfinite(acc) || all(bs == th)
    a12 = [alpha / 2, 1 - alpha / 2];                            % percentile fallback
else
    z0 = sqrt(2) * erfinv(2 * pl - 1);
    a12 = 0.5 * erfc(-(z0 + (z0 + za) ./ (1 - acc * (z0 + za))) / sqrt(2));
end
s = sort(bs);  idx = min(max(round(a12 * B), 1), B);
lo = s(idx(1));  hi = s(idx(2));
end

function pAdj = maxT_within(D, grpMask, gi, pj, B)
% Westfall-Young step-down for the within-group tests, statistic |r|; each
% participant's sign flip is applied to all of his/her parameters at once.
K = numel(gi);  A = cell(1, 2);  Sr = zeros(1, K);  Tobs = zeros(1, K);
for g = 1:2
    Dg = D(grpMask{g}, :);  A{g} = zeros(size(Dg));
    for j = 1:size(Dg, 2)
        ok = ~isnan(Dg(:, j)) & Dg(:, j) ~= 0;
        A{g}(ok, j) = sign(Dg(ok, j)) .* midrank(abs(Dg(ok, j)));   % signed ranks
    end
end
for k = 1:K
    Sr(k)   = max(sum(abs(A{gi(k)}(:, pj(k)))), eps);            % total rank sum
    Tobs(k) = abs(sum(A{gi(k)}(:, pj(k)))) / Sr(k);              % observed |r|
end
[~, o] = sort(Tobs, 'descend');  To = Tobs(o);
cnt = zeros(1, K);  done = 0;
while done < B
    b  = min(5000, B - done);
    F  = {2 * (rand(b, size(A{1}, 1)) > 0.5) - 1, 2 * (rand(b, size(A{2}, 1)) > 0.5) - 1};  % random signs
    Tb = zeros(b, K);
    for k = 1:K, Tb(:, k) = abs(F{gi(k)} * A{gi(k)}(:, pj(k))) / Sr(k); end
    U   = fliplr(cummax(fliplr(Tb(:, o)), 2));                   % successive maxima
    cnt = cnt + sum(U >= To - 1e-12, 1);
    done = done + b;
end
ps = cummax((cnt + 1) / (B + 1));
pAdj = nan(K, 1);  pAdj(o) = ps;
end

% ----------------------------------------------------------------------
%  Cross-validation
% ----------------------------------------------------------------------
function [score, pred, pick] = nested_fold(X, y, test)
% One fold of the nested procedure. Using the training participants
% (~test) only: pick the measure with the largest |Cliff's delta|, its
% direction and its Youden cut-off. Score each test participant by the
% rank of his/her value among the training values (in [-1, 1]), which
% makes scores comparable between folds even if they pick different
% measures.
tr = ~test;  Xt = X(tr, :);  yt = y(tr);  M = size(X, 2);
dd = zeros(1, M);                            % training Cliff's delta of every measure
for c = 1:M
    if any(isnan(X(test, c))), continue, end % unusable for this test participant
    ok = ~isnan(Xt(:, c));                   % complete training cases
    a = Xt(ok & yt, c);  b = Xt(ok & ~yt, c);  % AN and HC training values
    dd(c) = mean(mean(sign(a - b')));        % Cliff's delta, AN vs HC
end
[~, pick] = max(abs(dd));                    % best measure (first one if tied)
s = sign(dd(pick));  if s == 0, s = 1; end   % +1: AN higher, -1: AN lower
xt = s * Xt(:, pick);  ok = ~isnan(xt);      % oriented training values
xt = xt(ok);  ytk = yt(ok);
xs = s * X(test, pick);                      % oriented test values
score = mean(sign(xs - xt'), 2);             % rank of each test value among training values
pred  = xs >= youden_cut(xt, ytk);           % predicted AN
end

function [score, pred, pick] = nested_loocv(X, y)
% Nested leave-one-out: measure, direction and cut-off chosen without the
% left-out participant, who is then scored by that rule.
n = size(X, 1);  score = nan(n, 1);  pred = false(n, 1);  pick = zeros(n, 1);
for i = 1:n
    test = false(n, 1);  test(i) = true;     % leave participant i out
    [score(i), pred(i), pick(i)] = nested_fold(X, y, test);
end
end

function a = nested_kfold_auc(X, y, k, Rep)
% Mean pooled out-of-fold AUC of the nested procedure over Rep repeats of
% stratified k-fold cross-validation.
n = numel(y);  a = zeros(Rep, 1);
for r = 1:Rep
    f = zeros(n, 1);
    for cls = [true false]                   % stratify: spread each group over folds
        idx = find(y == cls);  idx = idx(randperm(numel(idx)));
        f(idx) = mod(0:numel(idx) - 1, k) + 1;
    end
    sc = nan(n, 1);
    for j = 1:k, sc(f == j) = nested_fold(X, y, f == j); end   % score each fold
    a(r) = auc_value(sc, y);
end
a = mean(a);
end

% ----------------------------------------------------------------------
%  Power and age
% ----------------------------------------------------------------------
function d = min_detectable_delta(n1, n2, alpha, pw, nSim)
% Smallest population Cliff's delta detectable by the two-sided Wilcoxon
% rank-sum test with power pw (normal data, location shift, normal
% approximation with continuity correction). The same simulated noise is
% reused for every shift, so power increases smoothly with the shift.
Z1 = randn(nSim, n1);  Z2 = randn(nSim, n2); % noise of both groups
mu = n1 * (n1 + n2 + 1) / 2;                 % mean of the rank sum under H0
sd = sqrt(n1 * n2 * (n1 + n2 + 1) / 12);     % its standard deviation
lo = 0;  hi = 5;                             % bracket of the shift (in SD units)
for it = 1:30                                % bisection
    sh = (lo + hi) / 2;
    A = [Z1 + sh, Z2];                       % shifted group 1 next to group 2
    [~, ord] = sort(A, 2);  [~, rk] = sort(ord, 2);   % ranks within each data set
    W = sum(rk(:, 1:n1), 2);                 % rank sum of group 1
    z = (abs(W - mu) - 0.5) / sd;            % continuity-corrected z
    p = erfc(z / sqrt(2));                   % two-sided p-value
    if mean(p < alpha) >= pw, hi = sh; else, lo = sh; end
end
d = erf(hi / 2);                             % delta = 2*Phi(shift/sqrt(2)) - 1
end

function [t, df, p] = welch_from_summary(a, na, h, nh)
% Welch t-test from [mean SD] of two groups and their sizes.
va = a(2)^2 / na;  vh = h(2)^2 / nh;         % squared standard errors
t  = (a(1) - h(1)) / sqrt(va + vh);
df = (va + vh)^2 / (va^2 / (na - 1) + vh^2 / (nh - 1));      % Welch-Satterthwaite
p  = betainc(df / (df + t^2), df / 2, 0.5);  % two-sided p of the t distribution
end

function [pAdj, pUnadj] = rank_ancova(x, g, age)
% Group effect on the ranks of x, with and without the ranks of age as a
% covariate (rank analysis of covariance, Quade/Conover-Iman type).
rx = midrank(x);  ra = midrank(age);  g = double(g(:));
pUnadj = ols_p([ones(size(g)) g], rx, 2);    % group only
pAdj   = ols_p([ones(size(g)) g ra], rx, 2); % group adjusted for age
end

function p = ols_p(A, y, k)
% Two-sided p-value of coefficient k in the least-squares fit y ~ A.
b  = A \ y;  r = y - A * b;                  % coefficients and residuals
df = size(A, 1) - size(A, 2);                % residual degrees of freedom
se = sqrt(sum(r.^2) / df * diag(inv(A' * A)));   % standard errors
t  = b(k) / se(k);
p  = betainc(df / (df + t^2), df / 2, 0.5);
end

function thr = youden_cut(s, y)
% Cut-off maximising sensitivity + specificity - 1 (middle of tied optima).
u = unique(s);
c = [u(1) - 1; (u(1:end - 1) + u(2:end)) / 2; u(end) + 1];   % candidate cut-offs
J = mean(s(y) >= c', 1) + mean(s(~y) < c', 1) - 1;          % Youden index
best = find(J == max(J));
thr = c(best(ceil(numel(best) / 2)));
end

function a = auc_value(s, y)
% AUC = P(score of AN > score of HC), ties count one half.
a = (mean(mean(sign(s(y) - s(~y)'))) + 1) / 2;
end

function [a, lo, hi] = auc_ci(s, y, alpha)
% AUC with CI, using AUC = (delta + 1) / 2 and the Cliff/Feng CI of delta.
[d, dlo, dhi] = cliff_delta_ci(s(y), s(~y), alpha);
a = (d + 1) / 2;  lo = (dlo + 1) / 2;  hi = (dhi + 1) / 2;
end

function [p, lo, hi] = prop_ci(k, n, alpha)
% Proportion k/n with exact Clopper-Pearson CI.
p = k / n;
if k == 0, lo = 0; else, lo = betaincinv(alpha / 2, k, n - k + 1); end
if k == n, hi = 1; else, hi = betaincinv(1 - alpha / 2, k + 1, n - k); end
end

% ----------------------------------------------------------------------
%  Figures
% ----------------------------------------------------------------------
function figs = figures_between(S, C, nTop, formats)
% B1-B4 for the HC vs AN analysis (C: nested cross-validation results).
outDir = 'figures_between';
if ~isempty(formats) && ~exist(outDir, 'dir'), mkdir(outDir); end
cHC = [0.25 0.45 0.75];  cAN = [0.85 0.40 0.20];  cGr = [0.6 0.6 0.6];   % colours
lab = cellfun(@tex_label, S.names, 'UniformOutput', false);             % LaTeX labels
M = numel(S.p_raw);  q = S.alpha;
[ps, o] = sort(S.p_raw);                     % p-values in increasing order
y = M:-1:1;                                  % vertical positions, first measure on top
figs = gobjects(1, 4);

% B1: sorted p-values against the multiplicity limits
figs(1) = new_fig(16, 11, 'B1: p-values');
k = (1:M)';
h1 = semilogy(k, ps, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5); hold on
h2 = semilogy(k, k * q / M, '-', 'Color', cAN, 'LineWidth', 1.5);       % BH line
h3 = semilogy([1 M], [q q] / M, '--', 'Color', cHC, 'LineWidth', 1.2);  % Bonferroni
h4 = semilogy([1 M], [q q], ':', 'Color', cGr, 'LineWidth', 1.2);       % nominal
for j = 1:min(nTop, M)                       % label the smallest p-values
    text(j + 1.6, ps(j), lab{o(j)}, 'FontSize', 8, 'VerticalAlignment', 'middle');
end
xlabel('Rank of $p$-value');  ylabel('$p$ (log scale)');
legend([h1 h2 h3 h4], {'observed $p$', sprintf('BH limit $k \\cdot %.2f/%d$', q, M), ...
    sprintf('Bonferroni $%.2f/%d$', q, M), sprintf('nominal $%.2f$', q)}, ...
    'Location', 'southoutside', 'NumColumns', 4, 'Box', 'off', 'Interpreter', 'latex');
title('Between-group tests: observed $p$ vs multiplicity limits');
xlim([0 M + 1]);  box off
yl = ylim;  e = floor(log10(yl(1))):0;       % decades for the y ticks
set(gca, 'YTick', 10.^e, 'YTickLabel', arrayfun(@(v) sprintf('$10^{%d}$', v), e, 'UniformOutput', false));
set(gca, 'XTickLabel', tick_tex(get(gca, 'XTick')));
save_fig(figs(1), outDir, 'B1_pvalue_plot', formats);

% B2: Cliff's delta with 95% CI for every measure
figs(2) = new_fig(16, max(10, 0.45 * M + 3), 'B2: Cliff''s delta');
plot([0 0], [0 M + 1], '-', 'Color', cGr); hold on
for t = [-0.474 -0.33 -0.147 0.147 0.33 0.474]          % small / medium / large
    plot([t t], [0 M + 1], ':', 'Color', [0.85 0.85 0.85]);
end
for c = 1:M
    col = cGr;  fc = 'w';
    if S.p_raw(c) < q, col = 'k';  fc = 'k'; end         % filled if nominal p < alpha
    plot([S.delta_lo(c) S.delta_hi(c)], [y(c) y(c)], '-', 'Color', col, 'LineWidth', 1.2);
    plot(S.delta(c), y(c), 'o', 'Color', col, 'MarkerFaceColor', fc, 'MarkerSize', 5);
end
set(gca, 'YTick', fliplr(y), 'YTickLabel', fliplr(lab(:)'), 'FontSize', 8, 'TickLength', [0 0]);
xlim([-1 1]);  ylim([0 M + 1]);
set(gca, 'XTick', -1:0.5:1, 'XTickLabel', tick_tex(-1:0.5:1));
xlabel('Cliff''s $\delta$ ($\delta<0$: AN lower; $\delta>0$: AN higher)');
title({'Effect sizes, HC vs AN (95\% CI)', 'filled: $p<0.05$ uncorrected; dotted: small / medium / large'});
box off
save_fig(figs(2), outDir, 'B2_forest_cliff_delta', formats);

% B3: out-of-fold ROC curve of the nested cross-validation
figs(3) = new_fig(12, 12, 'B3: nested ROC');
plot([0 1], [0 1], ':', 'Color', cGr); hold on          % chance diagonal
s = C.score;  yy = S.isAN;                               % out-of-fold scores, true classes
th  = [inf; sort(unique(s), 'descend')];                 % all thresholds
tpr = arrayfun(@(t) mean(s(yy) >= t), th);               % sensitivity
fpr = arrayfun(@(t) mean(s(~yy) >= t), th);              % 1 - specificity
plot(fpr, tpr, '-', 'Color', cAN, 'LineWidth', 1.8);
plot(1 - C.spec, C.sens, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);   % Youden rule
axis square;  xlim([0 1]);  ylim([0 1]);
set(gca, 'XTick', 0:0.2:1, 'XTickLabel', tick_tex(0:0.2:1), 'YTick', 0:0.2:1, 'YTickLabel', tick_tex(0:0.2:1));
xlabel('$1-\mathrm{specificity}$');  ylabel('Sensitivity');
text(0.97, 0.06, {sprintf('$\\mathrm{AUC} = %.2f$ $[%.2f, %.2f]$', C.AUC, C.AUC_lo, C.AUC_hi), ...
    sprintf('permutation $p %s$', p_text(C.p_perm))}, 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', 'FontSize', 9);
title({'Nested leave-one-out cross-validation', 'measure and direction chosen inside each fold'});
save_fig(figs(3), outDir, 'B3_nested_roc', formats);

% B4: individual values of the nTop measures with the smallest p
top = o(1:min(nTop, M));
figs(4) = new_fig(4.5 * numel(top), 8.5, 'B4: data');
for j = 1:numel(top)
    c = top(j);  x = S.X(:, c);
    subplot(1, numel(top), j); hold on
    dot_box(1, x(~S.isAN), cHC);             % controls
    dot_box(2, x(S.isAN), cAN);              % patients
    set(gca, 'XTick', [1 2], 'XTickLabel', {'HC', 'AN'}, 'FontSize', 8);
    set(gca, 'YTickLabel', tick_tex(get(gca, 'YTick')));
    xlim([0.4 2.6]);
    title({lab{c}, sprintf('$p %s$, $\\delta = %.2f$', p_text(S.p_raw(c)), S.delta(c))}, ...
        'FontSize', 8, 'FontWeight', 'normal');
    box off
end
save_fig(figs(4), outDir, 'B4_data_top', formats);
end

function figs = figures_within(W, formats)
% W1-W3 for the EP1 vs EP2 analysis.
outDir = 'figures_within';
if ~isempty(formats) && ~exist(outDir, 'dir'), mkdir(outDir); end
cG   = {[0.25 0.45 0.75], [0.85 0.40 0.20]};             % HC blue, AN orange
P    = numel(W.params);
lab  = cellfun(@tex_label, W.params, 'UniformOutput', false);
mask = {~W.isAN, W.isAN};
nc = ceil(sqrt(P));  nr = ceil(P / nc);                  % subplot grid
y  = P:-1:1;  off = [0.15 -0.15];                        % positions, HC above AN
figs = gobjects(1, 3);

% W1: each participant's EP1 -> EP2, per parameter
figs(1) = new_fig(5.2 * nc, 5.2 * nr + 0.8, 'W1: paired EP1-EP2');
for j = 1:P
    subplot(nr, nc, j); hold on
    for g = 1:2
        x0 = 1 + 2.4 * (g - 1);                          % HC at 1-2, AN at 3.4-4.4
        a = W.E1(mask{g}, j);  b = W.E2(mask{g}, j);
        for i = 1:numel(a)                               % one line per participant
            plot(x0 + [0 1], [a(i) b(i)], '-', 'Color', cG{g} + 0.6 * (1 - cG{g}), 'LineWidth', 0.6);
        end
        plot(x0 + [0 1], [a b]', 'o', 'Color', cG{g}, 'MarkerSize', 3, 'MarkerFaceColor', cG{g});
        plot(x0 + [0 1], [nanmedian_(a) nanmedian_(b)], '-', 'Color', cG{g}, 'LineWidth', 2.5);
    end
    yl = ylim;  yr = yl(2) - yl(1);  ylim([yl(1), yl(2) + 0.35 * yr]);   % room for the numbers
    for g = 1:2
        k = (g - 1) * P + j;  x0 = 1 + 2.4 * (g - 1);
        text(x0 + 0.5, yl(2) + 0.33 * yr, {['$p ' p_text(W.p_raw(k)) '$'], sprintf('$r = %.2f$', W.r(k))}, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 7);
    end
    set(gca, 'XTick', [1 2 3.4 4.4], 'XTickLabel', {'EP1', 'EP2', 'EP1', 'EP2'}, 'FontSize', 7);
    set(gca, 'YTickLabel', tick_tex(get(gca, 'YTick')));
    xlim([0.5 4.9]);  title(lab{j}, 'FontSize', 8, 'FontWeight', 'normal');  box off
end
ax = axes('Parent', figs(1), 'Position', [0 0 1 0.04], 'Visible', 'off');   % footnote
text(ax, 0.5, 0.5, 'blue: HC (left pair), orange: AN (right pair); thick line: group median', ...
    'HorizontalAlignment', 'center', 'FontSize', 8);
save_fig(figs(1), outDir, 'W1_paired_EP1_EP2', formats);

% W2: rank-biserial r with 95% CI, HC and AN
figs(2) = new_fig(15, max(9, 0.8 * P + 3), 'W2: rank-biserial r');
plot([0 0], [0 P + 1], '-', 'Color', [0.6 0.6 0.6]); hold on
h = gobjects(1, 2);
for g = 1:2
    for j = 1:P
        k = (g - 1) * P + j;
        plot([W.r_lo(k) W.r_hi(k)], y(j) + off(g) * [1 1], '-', 'Color', cG{g}, 'LineWidth', 1.2);
        fc = 'w';  if W.q_BH(k) <= W.alpha, fc = cG{g}; end   % filled if BH-significant
        hh = plot(W.r(k), y(j) + off(g), 'o', 'Color', cG{g}, 'MarkerFaceColor', fc, 'MarkerSize', 5);
        if j == 1, h(g) = hh; end
    end
end
set(gca, 'YTick', fliplr(y), 'YTickLabel', fliplr(lab(:)'), 'FontSize', 8, 'TickLength', [0 0]);
xlim([-1.05 1.05]);  ylim([0 P + 1]);
set(gca, 'XTick', -1:0.5:1, 'XTickLabel', tick_tex(-1:0.5:1));
xlabel('Rank-biserial $r$ of $\mathrm{EP1}-\mathrm{EP2}$ ($r>0$: EP2 smaller)');
legend(h, W.grpName, 'Location', 'southwest', 'Box', 'off', 'Interpreter', 'latex');
title({'Within-subject change from EP1 to EP2 (95\% BCa CI)', 'filled: survives BH correction'});
box off
save_fig(figs(2), outDir, 'W2_forest_rank_biserial', formats);

% W3: stored gating ratio EP2/EP1 per participant
figs(3) = new_fig(15, max(9, 0.8 * P + 3), 'W3: gating ratio'); hold on
plot([1 1], [0 P + 1], '-', 'Color', [0.6 0.6 0.6]);     % ratio = 1: no change
hh = gobjects(1, 2);
for g = 1:2
    for j = 1:P
        rr = W.R(mask{g}, j);  rr = rr(isfinite(rr) & rr > 0);      % log axis: positive only
        jit = (mod((1:numel(rr))', 5) - 2) * 0.04;                  % small vertical jitter
        hh(g) = plot(rr, y(j) + off(g) + jit, 'o', 'Color', cG{g}, 'MarkerFaceColor', 'w', 'MarkerSize', 3);
        plot(median(rr) * [1 1], y(j) + off(g) + [-0.12 0.12], '-', 'Color', cG{g}, 'LineWidth', 2.5);
    end
end
set(gca, 'XScale', 'log', 'YTick', fliplr(y), 'YTickLabel', fliplr(lab(:)'), 'FontSize', 8, 'TickLength', [0 0]);
xt = [0.05 0.1 0.2 0.5 1 2 5];  xl = xlim;  xt = xt(xt >= xl(1) & xt <= xl(2));
set(gca, 'XTick', xt, 'XTickLabel', tick_tex(xt));
ylim([0 P + 1]);
xlabel('$\mathrm{EP2}/\mathrm{EP1}$ (log scale; ${<}\,1$: suppression)');
legend(hh, W.grpName, 'Location', 'northeastoutside', 'Box', 'off', 'Interpreter', 'latex');
title('Gating ratio per participant (bar: group median)');
box off
save_fig(figs(3), outDir, 'W3_gating_ratio', formats);
end

% ----------------------------------------------------------------------
%  Figure helpers
% ----------------------------------------------------------------------
function f = new_fig(wcm, hcm, name)
% New figure of given size (cm) with LaTeX as the default interpreter.
f = figure('Units', 'centimeters', 'Position', [2 2 wcm hcm], 'Color', 'w', ...
    'Name', name, 'NumberTitle', 'off', 'PaperUnits', 'centimeters', ...
    'PaperPosition', [0 0 wcm hcm], 'PaperSize', [wcm hcm]);
set(f, 'DefaultTextInterpreter', 'latex', 'DefaultAxesTickLabelInterpreter', 'latex');
try, set(f, 'DefaultLegendInterpreter', 'latex'); catch, end
end

function c = tick_tex(v)
% Tick labels in math mode, so negative numbers get a true minus sign.
c = arrayfun(@(x) ['$' strrep(sprintf('%g', x), 'e', '\mathrm{e}') '$'], v, 'UniformOutput', false);
end

function s = p_text(p)
% '< 0.001' or '= 0.023', for use inside $p ... $.
if p < 0.001, s = '< 0.001'; else, s = sprintf('= %.3f', p); end
end

function s = tex_label(name)
% Column name -> LaTeX label: 'EP1_P50_latency' -> 'EP1 latency',
% 'P50_latency_difference' -> 'latency, EP1-EP2' (true minus), etc.
s = char(name);
if strncmp(s, 'P50_', 4), s = s(5:end); end
if strncmp(s, 'EP1_P50_', 8) || strncmp(s, 'EP2_P50_', 8), s = [s(1:3) ' ' s(9:end)]; end
suffix = '';
if numel(s) > 11 && strcmp(s(end-10:end), '_difference')
    s = s(1:end-11);  suffix = ', $\mathrm{EP1}-\mathrm{EP2}$';
elseif numel(s) > 6 && strcmp(s(end-5:end), '_ratio')
    s = s(1:end-6);   suffix = ', $\mathrm{EP2}/\mathrm{EP1}$';
end
s = [strrep(strrep(s, '_', ' '), '-', ' ') suffix];
end

function dot_box(xc, v, col)
% Box (quartiles), median line and individual points at x position xc.
v = sort(v(~isnan(v)));  if isempty(v), return, end
[q1, q3] = hinges(v);  md = median(v);  w = 0.28;  n = numel(v);
patch(xc + [-w w w -w], [q1 q1 q3 q3], col + 0.85 * (1 - col), 'EdgeColor', col);
plot(xc + [-w w], [md md], '-', 'Color', col, 'LineWidth', 2);
jit = (mod((1:n)', 5) - 2) * 0.05;          % deterministic horizontal jitter
plot(xc + jit, v, 'o', 'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 4);
end

function save_fig(f, d, name, formats)
% Save figure f as .fig (and optionally .pdf/.png) in folder d.
for k = 1:numel(formats)
    fn = fullfile(d, name);
    switch lower(formats{k})
        case 'fig', savefig(f, [fn '.fig']);
        case 'pdf', exportgraphics(f, [fn '.pdf'], 'ContentType', 'vector');
        case 'png', exportgraphics(f, [fn '.png'], 'Resolution', 300);
    end
end
end
