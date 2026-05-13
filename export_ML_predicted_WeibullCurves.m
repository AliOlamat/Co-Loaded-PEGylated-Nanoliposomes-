function export_ML_predicted_WeibullCurves(outDir)
%EXPORT_ML_PREDICTED_WEIBULLCURVES
% Uses your existing outputs:
%   outDir/denoised_curves.csv
%   outDir/kinetics_params.csv
% and trains a ridge regression model that predicts Weibull parameters
% (Qinf, alpha, beta) from early-time points (0.5/1/2/4h) + EE + formulation ID.
%
% Then reconstructs curves: Q(t)=Qinf*(1-exp(-(t/alpha)^beta))
%
% Outputs:
%   nanolipo_figs/Fig7_ML_predicted_WeibullCurves.png
%   Table5_ML_KineticParamPrediction.csv
%   Table6_ML_CurvePrediction.csv

figDir = fullfile(outDir, "nanolipo_figs");
if ~isfolder(figDir), mkdir(figDir); end

denFile = fullfile(outDir, "denoised_curves.csv");
kinFile = fullfile(outDir, "kinetics_params.csv");
if ~isfile(denFile), error("Missing: %s", denFile); end
if ~isfile(kinFile), error("Missing: %s", kinFile); end

Den = readtable(denFile);
Kin = readtable(kinFile);

% Keep the replicate-like augmentation only (recommended for interpretation)
Den.augment_mode = string(Den.augment_mode);
Kin.augment_mode = string(Kin.augment_mode);
Den = Den(Den.augment_mode == "noise_around_original", :);
Kin = Kin(Kin.augment_mode == "noise_around_original", :);

% Keep only rows with valid Weibull parameters
mask = isfinite(Kin.weibull_Qinf) & isfinite(Kin.weibull_alpha) & isfinite(Kin.weibull_beta) & ...
       Kin.weibull_alpha > 0 & Kin.weibull_beta > 0 & Kin.weibull_Qinf > 0;
Kin = Kin(mask,:);

% Timepoints present (should be 8)
tlist = sort(unique(double(Den.time_h)))';
T = numel(tlist);

% Build matrix of true denoised curves aligned to Kin.sample_id
N = height(Kin);
Dmat = nan(N, T);
for i = 1:N
    sid = Kin.sample_id(i);
    Gi = Den(Den.sample_id == sid, :);
    ti = double(Gi.time_h);
    yi = double(Gi.release_pct_denoised);

    for j = 1:T
        idx = find(abs(ti - tlist(j)) < 1e-9, 1);
        if ~isempty(idx)
            Dmat(i,j) = yi(idx);
        end
    end
end

% Features: early points (0.5,1,2,4h) + EE + one-hot formulation_code
EARLY = [0.5 1 2 4];
earlyIdx = nan(1,numel(EARLY));
for k = 1:numel(EARLY)
    earlyIdx(k) = find(abs(tlist - EARLY(k)) < 1e-9, 1);
end
if any(isnan(earlyIdx))
    error("EARLY timepoints not found in denoised_curves.csv. Expected: 0.5,1,2,4 h.");
end

Xbase = [Dmat(:,earlyIdx), double(Kin.EE_sample)];  % N x 5

codes = unique(string(Kin.formulation_code), 'stable');
K = numel(codes);
onehot = zeros(N,K);
for k = 1:K
    onehot(:,k) = double(string(Kin.formulation_code) == codes(k));
end

X = [ones(N,1), Xbase, onehot]; % intercept + base + onehot

% Targets: transform Weibull params for stable regression
epsv = 1e-6;
Qinf = double(Kin.weibull_Qinf);
p = min(max(Qinf/100, epsv), 1-epsv);        % (0,1)
yQ = log(p./(1-p));                          % logit

alpha = double(Kin.weibull_alpha);
beta  = double(Kin.weibull_beta);
yA = log(alpha);
yB = log(beta);

Y = [yQ, yA, yB];  % N x 3

% Stratified 80/20 split per formulation_code
rng(42);
testMask = false(N,1);
for k = 1:K
    idx = find(string(Kin.formulation_code) == codes(k));
    idx = idx(randperm(numel(idx)));
    nTest = max(1, round(0.2 * numel(idx)));
    testMask(idx(1:nTest)) = true;
end
trainMask = ~testMask;

Xtr = X(trainMask,:); Ytr = Y(trainMask,:);
Xte = X(testMask,:);  Yte = Y(testMask,:);
KinTe = Kin(testMask,:);
Dte = Dmat(testMask,:);

% Ridge regression (closed form)
lambda = 1.0;
I = eye(size(Xtr,2)); I(1,1)=0; % do not penalize intercept
W = (Xtr'*Xtr + lambda*I) \ (Xtr'*Ytr);

Yhat = Xte * W;

% Inverse transforms -> predicted parameters
Qhat = 100 * (1 ./ (1 + exp(-Yhat(:,1))));
Ahat = exp(Yhat(:,2));
Bhat = exp(Yhat(:,3));

% True parameters (test)
Qtrue = Qinf(testMask);
Atrue = alpha(testMask);
Btrue = beta(testMask);

% t50
t50_true = Atrue .* (log(2)).^(1 ./ Btrue);
t50_pred = Ahat  .* (log(2)).^(1 ./ Bhat);

% ===== Table 5: parameter prediction performance =====
T5 = table();
T5.Parameter = ["Qinf"; "alpha"; "beta"; "t50"];
T5.MAE = [mean(abs(Qtrue-Qhat)); mean(abs(Atrue-Ahat)); mean(abs(Btrue-Bhat)); mean(abs(t50_true-t50_pred))];
T5.RMSE = [sqrt(mean((Qtrue-Qhat).^2)); sqrt(mean((Atrue-Ahat).^2)); sqrt(mean((Btrue-Bhat).^2)); sqrt(mean((t50_true-t50_pred).^2))];

writetable(T5, fullfile(outDir,"Table5_ML_KineticParamPrediction.csv"));

% ===== Reconstruct curves from predicted parameters =====
% Predicted curves at the same discrete timepoints
PredMat = Qhat .* (1 - exp(- (tlist ./ Ahat).^Bhat ));  % implicit expansion: (Ntest x T)

% ===== Table 6: curve prediction error per timepoint =====
mae_t = mean(abs(Dte - PredMat), 1, 'omitnan')';
rmse_t = sqrt(mean((Dte - PredMat).^2, 1, 'omitnan'))';
T6 = table(tlist(:), mae_t, rmse_t, 'VariableNames', {'Time_h','MAE','RMSE'});
writetable(T6, fullfile(outDir,"Table6_ML_CurvePrediction.csv"));

% ===== FIGURE 7: mean true curve vs mean ML-predicted Weibull curve (per formulation) =====
orderNames = [
    "Bendamustine-loaded Nanoliposomes"
    "Bendamustine–Rutin Co-loaded Nanoliposomes"
    "Rutin-loaded Nanoliposomes"
    "Rutin–Bendamustine Co-loaded Nanoliposomes"
];

fig = figure('Color','w','Position',[100 100 1200 700]);
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

for k = 1:numel(orderNames)
    nexttile
    formName = orderNames(k);
    idxF = string(KinTe.formulation_name) == formName;

    if nnz(idxF) < 2
        title(formName + " (insufficient test samples)");
        axis off
        continue;
    end

    Df = Dte(idxF, :);
    Pf = PredMat(idxF, :);

    muTrue = mean(Df, 1, 'omitnan');
    sdTrue = std(Df, 0, 1, 'omitnan');

    muPred = mean(Pf, 1, 'omitnan');

    % Plot true (mean ± SD) and predicted (mean)
    hold on
    errorbar(tlist, muTrue, sdTrue, 'o-', 'LineWidth', 1.2, 'MarkerSize', 4);
    plot(tlist, muPred, 's-', 'LineWidth', 1.5, 'MarkerSize', 4);

    xlabel("Time (h)");
    ylabel("Cumulative release (%)");
    title(formName);
    grid on
    legend("True (mean±SD)", "ML-predicted Weibull (mean)", 'Location','best');
end

title(tl, "ML-predicted kinetic parameters reconstructed as Weibull release curves (test split)");
outPng = fullfile(figDir,"Fig7_ML_predicted_WeibullCurves.png");

try
    exportgraphics(fig, outPng, "Resolution", 300);
catch
    print(fig, outPng, "-dpng", "-r300");
end
close(fig);
fprintf("Saved: %s\n", outPng);

% ===== Print copy-paste summary in Command Window =====
fprintf("\n=== COPY/PASTE SUMMARY (ML→Kinetics) ===\n");
disp(T5);
disp(T6);

fprintf("\nSaved tables:\n  %s\n  %s\n", ...
    fullfile(outDir,"Table5_ML_KineticParamPrediction.csv"), ...
    fullfile(outDir,"Table6_ML_CurvePrediction.csv"));
end