function make_paper_figures_and_tables(inFile, outDir)
%MAKE_PAPER_FIGURES_AND_TABLES (v2 FIXED)
% Generates paper-ready figures + tables from:
%   - input Excel: Bendamustine_Rutin_nanoliposomes_augmented.xlsx
%   - outputs: denoised_curves.csv, kinetics_params.csv, forecast_predictions.csv
%
% Outputs (in outDir\nanolipo_figs):
%   Fig1_pipeline.png
%   Fig2_EE.png
%   Fig3_release_profiles.png
%   Fig4_t50_boxplot.png
%   Fig5_forecast_scatter.png
%   Fig6_forecast_MAE.png
%
% Tables:
%   Tables_and_Summaries.xlsx
%   Table1_EE.csv
%   Table2_ReleaseSummary.csv
%   Table3_KineticsSummary.csv
%   Table4_ForecastSummary.csv

% -------------------- settings --------------------
figDir = fullfile(outDir, "nanolipo_figs");
if ~isfolder(figDir), mkdir(figDir); end

exportPDF = false; % set true if you also want PDF vector

% files produced by run_all
denFile  = fullfile(outDir, "denoised_curves.csv");
kinFile  = fullfile(outDir, "kinetics_params.csv");
predFile = fullfile(outDir, "forecast_predictions.csv");

if ~isfile(denFile),  error("Missing file: %s", denFile); end
if ~isfile(kinFile),  error("Missing file: %s", kinFile); end
if ~isfile(predFile), error("Missing file: %s", predFile); end

% -------------------- read input excel (EE + original release) --------------------
EE   = readtable_first_existing_sheet(inFile, ["Encapsulation_EE_original","Encapsulation_EE"]);
RelW = readtable_first_existing_sheet(inFile, ["Release_wide_original","Release_wide"]);

% -------------------- read outputs --------------------
Den  = readtable(denFile);
Kin  = readtable(kinFile);
Pred = readtable(predFile);

Den.formulation_name = string(Den.formulation_name);
Den.formulation_code = string(Den.formulation_code);
Den.augment_mode     = string(Den.augment_mode);

Kin.formulation_name = string(Kin.formulation_name);
Kin.formulation_code = string(Kin.formulation_code);
Kin.augment_mode     = string(Kin.augment_mode);

Pred.formulation_code = string(Pred.formulation_code);
Pred.augment_mode     = string(Pred.augment_mode);

% -------------------- consistent order --------------------
orderNames = [
    "Bendamustine-loaded Nanoliposomes"
    "Bendamustine–Rutin Co-loaded Nanoliposomes"
    "Rutin-loaded Nanoliposomes"
    "Rutin–Bendamustine Co-loaded Nanoliposomes"
];

% -------------------- FIGURE 1: pipeline diagram (NO TeX issues) --------------------
fig = figure('Color','w','Position',[100 100 1300 520]);
axis off

boxes = [ ...
    0.03 0.62 0.18 0.25;  % Data
    0.26 0.62 0.18 0.25;  % Augment
    0.49 0.62 0.18 0.25;  % Denoise
    0.72 0.62 0.25 0.25;  % Kinetics
    0.17 0.18 0.25 0.25;  % Forecast
    0.52 0.18 0.45 0.25]; % Outputs

% Use cell-array-of-lines for multi-line text (no \n, no TeX parsing)
txt = { ...
    {'Input dataset','(4 formulations)','EE + 8-point release'}; ...
    {'Data augmentation','replicate-like + parametric','(2400 curves)'}; ...
    {'Monotone denoising','Isotonic regression (PAVA)'}; ...
    {'Kinetic modeling','Weibull + Korsmeyer–Peppas','AIC model selection'}; ...
    {'Early→late forecasting','(0.5–4 h → 6–72 h)','Ridge regression'}; ...
    {'Outputs','Figures (Fig1–Fig6)','Tables (EE, release, kinetics, forecasting)'} ...
    };

for i=1:size(boxes,1)
    annotation("textbox", boxes(i,:), ...
        "String", txt{i}, ...
        "Interpreter","none", ...
        "HorizontalAlignment","center", ...
        "VerticalAlignment","middle", ...
        "FontSize", 12, ...
        "LineWidth", 1.3);
end

annotation("arrow",[0.21 0.26],[0.74 0.74],"LineWidth",1.5);
annotation("arrow",[0.44 0.49],[0.74 0.74],"LineWidth",1.5);
annotation("arrow",[0.67 0.72],[0.74 0.74],"LineWidth",1.5);
annotation("arrow",[0.60 0.35],[0.62 0.43],"LineWidth",1.5);
annotation("arrow",[0.42 0.52],[0.30 0.30],"LineWidth",1.5);

title("Analysis pipeline for Bendamustine–Rutin nanoliposomes", "FontSize", 14);
save_fig(fig, fullfile(figDir,"Fig1_pipeline.png"), exportPDF);
close(fig);

% -------------------- TABLE 1 + FIGURE 2: EE --------------------
EE.Formula = string(EE.Formula);
EE = reorder_by_names(EE, "Formula", orderNames);

% Expect EE_mean / EE_std
T1 = EE(:,["Formula","EE_mean","EE_std"]);
writetable(T1, fullfile(outDir,"Table1_EE.csv"));

fig = figure('Color','w','Position',[100 100 1200 450]);
x = 1:height(EE);
bar(x, EE.EE_mean); hold on
errorbar(x, EE.EE_mean, EE.EE_std, 'k.', 'LineWidth', 1.3);
set(gca,'XTick',x,'XTickLabel',EE.Formula,'XTickLabelRotation',20);
ylabel("Encapsulation efficiency (EE, %)");
title("Encapsulation efficiency across formulations");
grid on
save_fig(fig, fullfile(figDir,"Fig2_EE.png"), exportPDF);
close(fig);

% -------------------- TABLE 2 + FIGURE 3: release profiles --------------------
time = double(RelW.Time_h);

% Use CHAR variable names (fixes RelW.(c) error)
varNames = RelW.Properties.VariableNames;          % cell array of char
varNames = varNames(~strcmp(varNames, 'Time_h'));  % remove time column

% Map code -> name from Den table
codeToName = containers.Map('KeyType','char','ValueType','char');
uCodes = unique(Den.formulation_code);
for i=1:numel(uCodes)
    c = char(uCodes(i));
    nm = unique(Den.formulation_name(Den.formulation_code==string(c)));
    if ~isempty(nm)
        codeToName(c) = char(nm(1));
    end
end

rows = cell(numel(varNames), 5);
for i=1:numel(varNames)
    v = varNames{i};          % char
    y = double(RelW.(v));     % ✅ works

    burst = pick_time_value(time, y, 0.5);
    rel72 = pick_time_value(time, y, 72);
    auc   = trapz(time, y);

    if isKey(codeToName, v)
        nm = codeToName(v);
    else
        nm = v;
    end

    rows(i,:) = {string(nm), string(v), burst, rel72, auc};
end

T2 = cell2table(rows, "VariableNames", ...
    ["Formulation","Code","Burst_0p5h","Release_72h","AUC0_72"]);
T2 = reorder_by_names(T2, "Formulation", orderNames);
writetable(T2, fullfile(outDir,"Table2_ReleaseSummary.csv"));

% Mean±SD from denoised curves (noise_around_original) + overlay original
D = Den(Den.augment_mode=="noise_around_original", :);

[G, gForm, gTime] = findgroups(D.formulation_name, D.time_h);
mu = splitapply(@mean, D.release_pct_denoised, G);
sd = splitapply(@std,  D.release_pct_denoised, G);

S = table(string(gForm), double(gTime), mu, sd, ...
    'VariableNames', {'Formulation','Time_h','Mean','SD'});

fig = figure('Color','w','Position',[100 100 1200 520]);
hold on

forms = unique(S.Formulation);
hMean = gobjects(numel(forms),1);

for i=1:numel(forms)
    nm = forms(i);
    Si = S(S.Formulation==nm, :);
    [tSorted, idx] = sort(Si.Time_h);
    yMean = Si.Mean(idx);
    ySD   = Si.SD(idx);

    hMean(i) = errorbar(tSorted, yMean, ySD, 'LineWidth', 1.2);
end

% Overlay original curves (use a dummy handle for legend)
hOrigDummy = plot(nan, nan, 'k--o', 'LineWidth', 0.9, 'MarkerSize', 4);

for i=1:numel(varNames)
    v = varNames{i};
    y = double(RelW.(v));
    plot(time, y, 'k--o', 'LineWidth', 0.8, 'MarkerSize', 4);
end

xlabel("Time (h)");
ylabel("Cumulative release (%)");
title("Release profiles (mean±SD from denoised augmented replicates; original curve overlaid)");
grid on
legend([hMean; hOrigDummy], [forms; "Original curve"], 'Location','bestoutside');
save_fig(fig, fullfile(figDir,"Fig3_release_profiles.png"), exportPDF);
close(fig);

% -------------------- TABLE 3 + FIGURE 4: kinetics (t50) --------------------
Kin.t50 = Kin.weibull_alpha .* (log(2)).^(1 ./ Kin.weibull_beta);

valid = isfinite(Kin.t50) & Kin.t50>0 & Kin.t50<1e6;
K2 = Kin(valid, :);

[G2, f2, m2] = findgroups(K2.formulation_name, K2.augment_mode);
t50_mean = splitapply(@mean, K2.t50, G2);
t50_sd   = splitapply(@std,  K2.t50, G2);
nRep     = splitapply(@numel, K2.t50, G2);

T3 = table(string(f2), string(m2), nRep, t50_mean, t50_sd, ...
    'VariableNames', {'Formulation','AugmentMode','N','t50_mean_h','t50_sd_h'});
T3 = reorder_by_names(T3, "Formulation", orderNames);
writetable(T3, fullfile(outDir,"Table3_KineticsSummary.csv"));

Knoise = K2(K2.augment_mode=="noise_around_original", :);
fig = figure('Color','w','Position',[100 100 1200 450]);
catForm = categorical(Knoise.formulation_name, orderNames, orderNames);
boxchart(catForm, Knoise.t50);
ylabel("t_{50} (h) from Weibull fit");
title("Distribution of t_{50} by formulation (noise-augmented replicates)");
grid on
save_fig(fig, fullfile(figDir,"Fig4_t50_boxplot.png"), exportPDF);
close(fig);

% -------------------- TABLE 4 + FIGURES 5–6: forecasting --------------------
LATE = [6 24 48 72];
mae  = zeros(numel(LATE),1);
rmse = zeros(numel(LATE),1);
r2   = zeros(numel(LATE),1);

for i=1:numel(LATE)
    tH = LATE(i);
    yTrue = Pred.(sprintf("true_%dh", tH));
    yPred = Pred.(sprintf("pred_%dh", tH));
    e = yTrue - yPred;

    mae(i)  = mean(abs(e));
    rmse(i) = sqrt(mean(e.^2));

    denom = sum((yTrue - mean(yTrue)).^2);
    if denom > 0
        r2(i) = 1 - sum(e.^2)/denom;
    else
        r2(i) = NaN;
    end
end

T4 = table(LATE(:), mae, rmse, r2, 'VariableNames', {'Time_h','MAE','RMSE','R2'});
writetable(T4, fullfile(outDir,"Table4_ForecastSummary.csv"));

fig = figure('Color','w','Position',[100 100 1200 650]);
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

for i=1:numel(LATE)
    nexttile
    tH = LATE(i);
    yTrue = Pred.(sprintf("true_%dh", tH));
    yPred = Pred.(sprintf("pred_%dh", tH));

    scatter(yTrue, yPred, 10, 'filled'); hold on
    mn = min([yTrue; yPred]); mx = max([yTrue; yPred]);
    plot([mn mx],[mn mx],'k--','LineWidth',1);

    xlabel("True release (%)");
    ylabel("Predicted release (%)");
    title(sprintf("%dh: MAE=%.2f, R^2=%.2f", tH, mae(i), r2(i)));
    grid on
end

title(tl, "Early→late forecasting performance (predicted vs true)");
save_fig(fig, fullfile(figDir,"Fig5_forecast_scatter.png"), exportPDF);
close(fig);

fig = figure('Color','w','Position',[100 100 900 420]);
bar(LATE, mae);
xlabel("Time (h)");
ylabel("MAE (%)");
title("Forecasting error (MAE) by timepoint");
grid on
save_fig(fig, fullfile(figDir,"Fig6_forecast_MAE.png"), exportPDF);
close(fig);

% -------------------- Save all tables into one Excel workbook --------------------
xlsxOut = fullfile(outDir, "Tables_and_Summaries.xlsx");
writetable(T1, xlsxOut, 'Sheet', 'Table1_EE');
writetable(T2, xlsxOut, 'Sheet', 'Table2_ReleaseSummary');
writetable(T3, xlsxOut, 'Sheet', 'Table3_KineticsSummary');
writetable(T4, xlsxOut, 'Sheet', 'Table4_ForecastSummary');

fprintf("\nSaved figures to: %s\n", figDir);
fprintf("Saved tables to:  %s\n", xlsxOut);

% --- Kinetics R^2 model-comparison table (as CSV + PNG figure) ---
TR2 = compute_kinetic_R2_table(inFile, outDir);
export_R2_table_figure(TR2, outDir);

end

% ==================== helpers ====================

function T = readtable_first_existing_sheet(xlsxFile, sheetCandidates)
for i=1:numel(sheetCandidates)
    sh = sheetCandidates(i);
    try
        opts = detectImportOptions(xlsxFile, "Sheet", sh);
        T = readtable(xlsxFile, opts);
        return;
    catch
    end
end
error("None of the candidate sheets could be read: %s", strjoin(sheetCandidates, ", "));
end

function Tout = reorder_by_names(T, nameCol, desiredOrder)
names = string(T.(nameCol));
idx = [];
for i=1:numel(desiredOrder)
    j = find(names == desiredOrder(i));
    idx = [idx; j(:)]; %#ok<AGROW>
end
rest = setdiff((1:height(T))', idx, 'stable');
idx = [idx; rest];
Tout = T(idx,:);
end

function val = pick_time_value(t, y, tQuery)
[~, idx] = min(abs(t - tQuery));
val = y(idx);
end

function save_fig(figHandle, pngPath, exportPDF)
[folder,~,~] = fileparts(pngPath);
if ~isfolder(folder), mkdir(folder); end

try
    exportgraphics(figHandle, pngPath, "Resolution", 300);
catch
    print(figHandle, pngPath, "-dpng", "-r300");
end

if exportPDF
    pdfPath = replace(pngPath, ".png", ".pdf");
    try
        exportgraphics(figHandle, pdfPath, "ContentType", "vector");
    catch
        print(figHandle, pdfPath, "-dpdf");
    end
end



end