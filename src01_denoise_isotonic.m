function src01_denoise_isotonic(inFile, outDir)
%SRC01_DENOISE_ISOTONIC Monotone smoothing using isotonic regression (PAVA).
%
% Reads:  Augmented_release_long sheet
% Writes: denoised_curves.csv

opts = detectImportOptions(inFile, "Sheet", "Augmented_release_long");
T = readtable(inFile, opts);

% Sort using CHAR cell array for maximum compatibility
T = sortrows(T, {'sample_id','time_h'});

sampleIDs = unique(T.sample_id);
outRows = cell(numel(sampleIDs), 1);

for k = 1:numel(sampleIDs)
    sid = sampleIDs(k);
    G = T(T.sample_id == sid, :);

    % Ensure time order
    G = sortrows(G, {'time_h'});

    t = double(G.time_h);
    y = double(G.release_pct);

    % Isotonic regression (monotone increasing)
    yhat = pava_isotonic(y);

    % Bounds
    yhat = min(max(yhat, 0), 100);

    % Build output rows for this sample_id
    tmp = table();
    tmp.sample_id = repmat(sid, height(G), 1);
    tmp.augment_mode = string(G.augment_mode);
    tmp.formulation_code = string(G.formulation_code);
    tmp.formulation_name = string(G.formulation_name);
    tmp.time_h = t;
    tmp.release_pct_noisy = y;
    tmp.release_pct_denoised = yhat;
    tmp.EE_sample = repmat(double(G.EE_sample(1)), height(G), 1);

    outRows{k} = tmp;
end

out = vertcat(outRows{:});
outPath = fullfile(outDir, "denoised_curves.csv");
writetable(out, outPath);
fprintf("Saved: %s\n", outPath);

end

% -------------------- helper: PAVA isotonic regression --------------------
function yhat = pava_isotonic(y)
%PAVA_ISOTONIC Pool Adjacent Violators Algorithm (equal weights).
% Returns monotone nondecreasing fit minimizing SSE.

y = y(:);
n = numel(y);

level  = zeros(n,1);
weight = zeros(n,1);
bStart = zeros(n,1);
bEnd   = zeros(n,1);

m = 0;
for i = 1:n
    m = m + 1;
    level(m)  = y(i);
    weight(m) = 1;
    bStart(m) = i;
    bEnd(m)   = i;

    while m > 1 && level(m-1) > level(m)
        totW = weight(m-1) + weight(m);
        level(m-1)  = (weight(m-1)*level(m-1) + weight(m)*level(m)) / totW;
        weight(m-1) = totW;
        bEnd(m-1)   = bEnd(m);
        m = m - 1;
    end
end

yhat = zeros(n,1);
for j = 1:m
    yhat(bStart(j):bEnd(j)) = level(j);
end

end