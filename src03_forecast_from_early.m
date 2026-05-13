function src03_forecast_from_early(inFile, outDir)
%SRC03_FORECAST_FROM_EARLY Forecast late release points from early points + EE + formulation ID.
% Base MATLAB only: stratified holdout + ridge regression.

rng(42);

EARLY = [0.5, 1, 2, 4];
LATE  = [6, 24, 48, 72];

opts = detectImportOptions(inFile, "Sheet", "Augmented_release_long");
T = readtable(inFile, opts);
T = sortrows(T, {'sample_id','time_h'});

sampleIDs = unique(T.sample_id);

X_list = [];
Y_list = [];
meta = table();

for i = 1:numel(sampleIDs)
    sid = sampleIDs(i);
    G = T(T.sample_id == sid, :);

    t = double(G.time_h);
    y = double(G.release_pct);

    earlyVals = extract_time_values(t, y, EARLY);
    lateVals  = extract_time_values(t, y, LATE);

    if any(isnan(earlyVals)) || any(isnan(lateVals))
        continue;
    end

    ee = double(G.EE_sample(1));
    code = string(G.formulation_code(1));

    X_list = [X_list; [earlyVals, ee]]; %#ok<AGROW>
    Y_list = [Y_list; lateVals]; %#ok<AGROW>

    meta = [meta; table(sid, code, string(G.augment_mode(1)), ...
        'VariableNames', {'sample_id','formulation_code','augment_mode'})]; %#ok<AGROW>
end

X_base = X_list; % N x 5 (early4 + EE)
Y = Y_list;      % N x 4

codes = unique(meta.formulation_code);
K = numel(codes);
N = size(X_base,1);
onehot = zeros(N, K);
for k = 1:K
    onehot(:,k) = double(meta.formulation_code == codes(k));
end

X = [ones(N,1), X_base, onehot];

% Stratified 20% test per class
testMask = false(N,1);
for k = 1:K
    idx = find(meta.formulation_code == codes(k));
    idx = idx(randperm(numel(idx)));
    nTest = max(1, round(0.2 * numel(idx)));
    testMask(idx(1:nTest)) = true;
end
trainMask = ~testMask;

Xtr = X(trainMask, :); Ytr = Y(trainMask, :);
Xte = X(testMask, :);  Yte = Y(testMask, :);
metaTe = meta(testMask, :);

lambda = 1.0;
I = eye(size(Xtr,2)); I(1,1) = 0;
W = (Xtr' * Xtr + lambda * I) \ (Xtr' * Ytr);

Ypred = Xte * W;

maeAll = mean(abs(Yte(:) - Ypred(:)));
rmseAll = sqrt(mean((Yte(:) - Ypred(:)).^2));

perMAE = zeros(numel(LATE),1);
perRMSE = zeros(numel(LATE),1);
for j = 1:numel(LATE)
    perMAE(j) = mean(abs(Yte(:,j) - Ypred(:,j)));
    perRMSE(j) = sqrt(mean((Yte(:,j) - Ypred(:,j)).^2));
end

metricsPath = fullfile(outDir, "forecast_metrics.txt");
fid = fopen(metricsPath, "w");
fprintf(fid, "Overall MAE: %.4f\n", maeAll);
fprintf(fid, "Overall RMSE: %.4f\n\n", rmseAll);
fprintf(fid, "Per timepoint:\n");
fprintf(fid, "%6s  %10s  %10s\n", "time_h", "MAE", "RMSE");
for j = 1:numel(LATE)
    fprintf(fid, "%6g  %10.4f  %10.4f\n", LATE(j), perMAE(j), perRMSE(j));
end
fclose(fid);
fprintf("Saved: %s\n", metricsPath);

pred = metaTe;
pred.true_6h  = Yte(:,1); pred.pred_6h  = Ypred(:,1);
pred.true_24h = Yte(:,2); pred.pred_24h = Ypred(:,2);
pred.true_48h = Yte(:,3); pred.pred_48h = Ypred(:,3);
pred.true_72h = Yte(:,4); pred.pred_72h = Ypred(:,4);

predPath = fullfile(outDir, "forecast_predictions.csv");
writetable(pred, predPath);
fprintf("Saved: %s\n", predPath);

end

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
