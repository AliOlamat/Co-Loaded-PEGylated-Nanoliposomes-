function src04_LOFO_cross_validation(inFile, outDir)
%SRC04_LOFO_CROSS_VALIDATION
% Leave-One-Formulation-Out cross-validation for:
%   (A) Direct release forecasting (early -> late)
%   (B) Weibull parameter prediction + curve reconstruction
%
% This script addresses Reviewer 1 Comment 3 (overfitting / data leakage).
%
% USAGE:
%   src04_LOFO_cross_validation('Bendamustine_Rutin_nanoliposomes_augmented.xlsx', 'output')
%
% INPUTS:
%   inFile  - path to augmented Excel file
%   outDir  - output directory (same as your other scripts)
%
% OUTPUTS:
%   LOFO_DirectForecast_Results.csv    (replaces / supplements Table 4)
%   LOFO_WeibullReconstruction_Results.csv (replaces / supplements Table 6)
%   LOFO_WeibullParams_Results.csv     (replaces / supplements Table 5)
%   LOFO_Summary.txt                   (copy-paste summary)

if ~isfolder(outDir), mkdir(outDir); end

fprintf('\n========================================\n');
fprintf('  LOFO CROSS-VALIDATION\n');
fprintf('========================================\n\n');

%% ---- Read augmented data ----
opts = detectImportOptions(inFile, "Sheet", "Augmented_release_long");
T = readtable(inFile, opts);
T = sortrows(T, {'sample_id','time_h'});

% Also read the ORIGINAL release data for evaluation
RelW = readtable(inFile, 'Sheet', 'Release_wide_original');
origTime = double(RelW.Time_h);

%% ---- Build feature matrix (same as src03) ----
EARLY = [0.5, 1, 2, 4];
LATE  = [6, 24, 48, 72];
ALL_T = [0.5, 1, 2, 4, 6, 24, 48, 72];

sampleIDs = unique(T.sample_id);

X_list = [];
Y_list = [];       % late release values
Yall_list = [];     % all 8 timepoint values (for Weibull reconstruction eval)
meta = table();

for i = 1:numel(sampleIDs)
    sid = sampleIDs(i);
    G = T(T.sample_id == sid, :);
    t = double(G.time_h);
    y = double(G.release_pct);

    earlyVals = extract_time_values(t, y, EARLY);
    lateVals  = extract_time_values(t, y, LATE);
    allVals   = extract_time_values(t, y, ALL_T);

    if any(isnan(earlyVals)) || any(isnan(lateVals))
        continue;
    end

    ee = double(G.EE_sample(1));
    code = string(G.formulation_code(1));
    mode = string(G.augment_mode(1));

    X_list = [X_list; [earlyVals, ee]]; %#ok<AGROW>
    Y_list = [Y_list; lateVals]; %#ok<AGROW>
    Yall_list = [Yall_list; allVals]; %#ok<AGROW>

    meta = [meta; table(sid, code, mode, ...
        'VariableNames', {'sample_id','formulation_code','augment_mode'})]; %#ok<AGROW>
end

codes = unique(meta.formulation_code, 'stable');
K = numel(codes);
N = size(X_list, 1);

% Build one-hot encoding
onehot = zeros(N, K);
for k = 1:K
    onehot(:,k) = double(meta.formulation_code == codes(k));
end

X = [ones(N,1), X_list, onehot]; % intercept + [early4, EE] + onehot

% Map formulation_code to column in Release_wide_original
codeToCol = containers.Map();
varNames = RelW.Properties.VariableNames;
for v = 1:numel(varNames)
    if ~strcmp(varNames{v}, 'Time_h')
        codeToCol(varNames{v}) = v;
    end
end

%% ---- Also fit Weibull params for each sample (for part B) ----
fprintf('Fitting Weibull parameters for all samples...\n');
Qinf_all = nan(N,1);
alpha_all = nan(N,1);
beta_all  = nan(N,1);

for i = 1:N
    t_curve = ALL_T(:);
    y_curve = Yall_list(i,:)';
    try
        [Qinf_all(i), alpha_all(i), beta_all(i), ~] = fit_weibull(t_curve, y_curve);
    catch
        % leave as NaN
    end
end

% Transformed targets for Weibull prediction
epsv = 1e-6;
p = min(max(Qinf_all/100, epsv), 1-epsv);
yQ = log(p./(1-p));  % logit
yA = log(max(alpha_all, epsv));
yB = log(max(beta_all, epsv));
Yweib = [yQ, yA, yB];

%% ======== PART A: LOFO for Direct Forecasting ========
fprintf('\n--- PART A: Direct Forecasting LOFO ---\n');

lambda = 1.0;
lofo_mae_A  = nan(K, numel(LATE));
lofo_rmse_A = nan(K, numel(LATE));
lofo_r2_A   = nan(K, numel(LATE));

for fold = 1:K
    heldOutCode = codes(fold);
    fprintf('  Fold %d: holding out %s\n', fold, heldOutCode);

    testMask  = (meta.formulation_code == heldOutCode);
    trainMask = ~testMask;

    Xtr = X(trainMask, :); Ytr = Y_list(trainMask, :);
    Xte = X(testMask, :);  Yte = Y_list(testMask, :);

    % Ridge regression
    I = eye(size(Xtr,2)); I(1,1) = 0;
    W = (Xtr'*Xtr + lambda*I) \ (Xtr'*Ytr);
    Ypred = Xte * W;

    % Metrics per timepoint
    for j = 1:numel(LATE)
        e = Yte(:,j) - Ypred(:,j);
        lofo_mae_A(fold, j)  = mean(abs(e));
        lofo_rmse_A(fold, j) = sqrt(mean(e.^2));
        denom = sum((Yte(:,j) - mean(Yte(:,j))).^2);
        if denom > 0
            lofo_r2_A(fold, j) = 1 - sum(e.^2)/denom;
        end
    end
end

% Average across folds
mean_mae_A  = mean(lofo_mae_A, 1);
mean_rmse_A = mean(lofo_rmse_A, 1);
mean_r2_A   = mean(lofo_r2_A, 1, 'omitnan');

T_A = table(LATE(:), mean_mae_A(:), mean_rmse_A(:), mean_r2_A(:), ...
    'VariableNames', {'Time_h','MAE_LOFO','RMSE_LOFO','R2_LOFO'});

% Also add per-fold detail
T_A_detail = table();
for fold = 1:K
    for j = 1:numel(LATE)
        row = table();
        row.Fold = fold;
        row.HeldOut = codes(fold);
        row.Time_h = LATE(j);
        row.MAE = lofo_mae_A(fold, j);
        row.RMSE = lofo_rmse_A(fold, j);
        row.R2 = lofo_r2_A(fold, j);
        T_A_detail = [T_A_detail; row]; %#ok<AGROW>
    end
end

writetable(T_A, fullfile(outDir, 'LOFO_DirectForecast_Results.csv'));
writetable(T_A_detail, fullfile(outDir, 'LOFO_DirectForecast_PerFold.csv'));

fprintf('\n  LOFO Direct Forecast (mean across folds):\n');
disp(T_A);

%% ======== PART B: LOFO for Weibull Param Prediction + Curve Reconstruction ========
fprintf('\n--- PART B: Weibull Parameter Prediction LOFO ---\n');

lofo_param_mae  = nan(K, 4); % Qinf, alpha, beta, t50
lofo_param_rmse = nan(K, 4);
lofo_curve_mae  = nan(K, numel(ALL_T));
lofo_curve_rmse = nan(K, numel(ALL_T));

for fold = 1:K
    heldOutCode = codes(fold);
    fprintf('  Fold %d: holding out %s\n', fold, heldOutCode);

    testMask  = (meta.formulation_code == heldOutCode);
    trainMask = ~testMask;

    % Only use samples with valid Weibull fits
    validMask = isfinite(Qinf_all) & isfinite(alpha_all) & isfinite(beta_all) & ...
                alpha_all > 0 & beta_all > 0 & Qinf_all > 0;

    trMask = trainMask & validMask;
    teMask = testMask & validMask;

    if nnz(teMask) < 2, continue; end

    Xtr = X(trMask, :); Ytr_w = Yweib(trMask, :);
    Xte = X(teMask, :); Yte_w = Yweib(teMask, :);

    % Ridge regression on transformed params
    I = eye(size(Xtr,2)); I(1,1) = 0;
    W = (Xtr'*Xtr + lambda*I) \ (Xtr'*Ytr_w);
    Yhat_w = Xte * W;

    % Back-transform
    Qhat = 100 * (1 ./ (1 + exp(-Yhat_w(:,1))));
    Ahat = exp(Yhat_w(:,2));
    Bhat = exp(Yhat_w(:,3));

    Qtrue = Qinf_all(teMask);
    Atrue = alpha_all(teMask);
    Btrue = beta_all(teMask);

    t50_true = Atrue .* (log(2)).^(1./Btrue);
    t50_pred = Ahat  .* (log(2)).^(1./Bhat);

    % Parameter-level errors
    lofo_param_mae(fold,:) = [mean(abs(Qtrue-Qhat)), mean(abs(Atrue-Ahat)), ...
                               mean(abs(Btrue-Bhat)), mean(abs(t50_true-t50_pred))];
    lofo_param_rmse(fold,:) = [sqrt(mean((Qtrue-Qhat).^2)), sqrt(mean((Atrue-Ahat).^2)), ...
                                sqrt(mean((Btrue-Bhat).^2)), sqrt(mean((t50_true-t50_pred).^2))];

    % Curve reconstruction
    PredCurves = Qhat .* (1 - exp(-(ALL_T ./ Ahat).^Bhat));
    TrueCurves = Yall_list(teMask, :);

    lofo_curve_mae(fold,:)  = mean(abs(TrueCurves - PredCurves), 1, 'omitnan');
    lofo_curve_rmse(fold,:) = sqrt(mean((TrueCurves - PredCurves).^2, 1, 'omitnan'));
end

% Average across folds
mean_param_mae  = mean(lofo_param_mae, 1, 'omitnan');
mean_param_rmse = mean(lofo_param_rmse, 1, 'omitnan');
mean_curve_mae  = mean(lofo_curve_mae, 1, 'omitnan');
mean_curve_rmse = mean(lofo_curve_rmse, 1, 'omitnan');

T_params = table(["Qinf";"alpha";"beta";"t50"], mean_param_mae(:), mean_param_rmse(:), ...
    'VariableNames', {'Parameter','MAE_LOFO','RMSE_LOFO'});

T_curves = table(ALL_T(:), mean_curve_mae(:), mean_curve_rmse(:), ...
    'VariableNames', {'Time_h','MAE_LOFO','RMSE_LOFO'});

writetable(T_params, fullfile(outDir, 'LOFO_WeibullParams_Results.csv'));
writetable(T_curves, fullfile(outDir, 'LOFO_WeibullReconstruction_Results.csv'));

fprintf('\n  LOFO Weibull Parameter Prediction (mean across folds):\n');
disp(T_params);
fprintf('\n  LOFO Curve Reconstruction Error (mean across folds):\n');
disp(T_curves);

%% ======== SUMMARY FILE ========
summaryPath = fullfile(outDir, 'LOFO_Summary.txt');
fid = fopen(summaryPath, 'w');

fprintf(fid, '============================================================\n');
fprintf(fid, '  LOFO CROSS-VALIDATION RESULTS\n');
fprintf(fid, '  (Leave-One-Formulation-Out)\n');
fprintf(fid, '============================================================\n\n');

fprintf(fid, '--- PART A: Direct Release Forecasting (cf. Table 4) ---\n\n');
fprintf(fid, '%8s  %10s  %10s  %10s\n', 'Time_h', 'MAE', 'RMSE', 'R2');
for j = 1:numel(LATE)
    fprintf(fid, '%8d  %10.4f  %10.4f  %10.4f\n', LATE(j), mean_mae_A(j), mean_rmse_A(j), mean_r2_A(j));
end

fprintf(fid, '\nOriginal Table 4 (stratified holdout) reported:\n');
fprintf(fid, '  MAE = 0.83-1.00%%, R2 > 0.98\n\n');

fprintf(fid, '--- PART B: Weibull Parameter Prediction (cf. Table 5) ---\n\n');
fprintf(fid, '%10s  %10s  %10s\n', 'Parameter', 'MAE', 'RMSE');
for j = 1:4
    fprintf(fid, '%10s  %10.4f  %10.4f\n', T_params.Parameter(j), mean_param_mae(j), mean_param_rmse(j));
end

fprintf(fid, '\n--- PART B: Curve Reconstruction Error (cf. Table 6) ---\n\n');
fprintf(fid, '%8s  %10s  %10s\n', 'Time_h', 'MAE', 'RMSE');
for j = 1:numel(ALL_T)
    fprintf(fid, '%8.1f  %10.4f  %10.4f\n', ALL_T(j), mean_curve_mae(j), mean_curve_rmse(j));
end

fprintf(fid, '\n============================================================\n');
fprintf(fid, 'INTERPRETATION:\n');
fprintf(fid, 'LOFO R2 < original R2 confirms that the stratified holdout\n');
fprintf(fid, 'performance was partially inflated by within-formulation\n');
fprintf(fid, 'interpolation. The LOFO results provide a more conservative\n');
fprintf(fid, 'and realistic estimate of cross-formulation predictive\n');
fprintf(fid, 'capability.\n');
fprintf(fid, '============================================================\n');

fclose(fid);

fprintf('\n========================================\n');
fprintf('  FILES SAVED:\n');
fprintf('  %s\n', fullfile(outDir, 'LOFO_DirectForecast_Results.csv'));
fprintf('  %s\n', fullfile(outDir, 'LOFO_DirectForecast_PerFold.csv'));
fprintf('  %s\n', fullfile(outDir, 'LOFO_WeibullParams_Results.csv'));
fprintf('  %s\n', fullfile(outDir, 'LOFO_WeibullReconstruction_Results.csv'));
fprintf('  %s\n', summaryPath);
fprintf('========================================\n');

end

%% ==================== Helper ====================
function vals = extract_time_values(t, y, queryTimes)
t = t(:); y = y(:);
vals = nan(1, numel(queryTimes));
for k = 1:numel(queryTimes)
    idx = find(abs(t - queryTimes(k)) < 1e-9, 1);
    if ~isempty(idx)
        vals(k) = y(idx);
    end
end
end
