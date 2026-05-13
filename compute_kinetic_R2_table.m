function Tout = compute_kinetic_R2_table(inFile, outDir)
%COMPUTE_KINETIC_R2_TABLE
% Builds classic kinetic-model R^2 table (Zero/First/Higuchi/KP + n)
% using ORIGINAL release curves from the Excel file.
%
% Robust version: uses column indexing (RelW{:,i}) to avoid header/type issues.
%
% Outputs:
%   outDir/KineticModel_R2_Table.csv
%   outDir/Tables_and_Summaries.xlsx (sheet: Table_Kinetics_R2) if possible

RelW = readtable_first_existing_sheet(inFile, ["Release_wide_original","Release_wide"]);

% Find time column robustly
timeCol = find(strcmpi(RelW.Properties.VariableNames, "Time_h"), 1);
if isempty(timeCol)
    error("Could not find 'Time_h' column in the Release_wide sheet.");
end
t = double(RelW{:, timeCol});

% All other columns are formulation release curves
varNames = RelW.Properties.VariableNames;
curveCols = setdiff(1:numel(varNames), timeCol);

rows = cell(numel(curveCols), 6);

for k = 1:numel(curveCols)
    colIdx = curveCols(k);
    code = string(varNames{colIdx});      % label for output
    y = double(RelW{:, colIdx});

    mask = isfinite(t) & isfinite(y) & t > 0;
    tt = t(mask);
    yy = y(mask);

    % Zero-order: Q vs t
    R2_zero = r2_linear(tt, yy);

    % First-order: ln(100-Q) vs t
    rem = 100 - yy;
    rem(rem <= 0) = NaN;
    mask1 = isfinite(rem);
    R2_first = NaN;
    if nnz(mask1) >= 3
        R2_first = r2_linear(tt(mask1), log(rem(mask1)));
    end

    % Higuchi: Q vs sqrt(t)
    R2_higuchi = r2_linear(sqrt(tt), yy);

    % Korsmeyer–Peppas: log(Q) vs log(t), early phase <= 6h
    maskKP = tt <= 6 & yy > 0;
    R2_kp = NaN; n_kp = NaN;
    if nnz(maskKP) >= 3
        x = log(tt(maskKP));
        z = log(yy(maskKP));
        p = polyfit(x, z, 1);   % z = a + n*x
        zhat = polyval(p, x);
        R2_kp = r2_from_pred(z, zhat);
        n_kp = p(1);
    end

    rows(k,:) = {code, R2_zero, R2_first, R2_higuchi, R2_kp, n_kp};
end

Tout = cell2table(rows, "VariableNames", ...
    ["FormulationCode","R2_ZeroOrder","R2_FirstOrder","R2_Higuchi","R2_KorsmeyerPeppas","KP_n"]);

% Save CSV
csvPath = fullfile(outDir, "KineticModel_R2_Table.csv");
writetable(Tout, csvPath);

% Append to Excel workbook if possible
xlsxPath = fullfile(outDir, "Tables_and_Summaries.xlsx");
try
    writetable(Tout, xlsxPath, 'Sheet', 'Table_Kinetics_R2');
catch
    writetable(Tout, fullfile(outDir, "KineticModel_R2_Table.xlsx"), 'Sheet', 'Table_Kinetics_R2');
end

fprintf("Saved: %s\n", csvPath);
end

% ---------------- helpers ----------------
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
error("Could not read any of these sheets: %s", strjoin(sheetCandidates,", "));
end

function R2 = r2_linear(x, y)
x = x(:); y = y(:);
p = polyfit(x, y, 1);
yhat = polyval(p, x);
R2 = r2_from_pred(y, yhat);
end

function R2 = r2_from_pred(y, yhat)
ss_res = sum((y - yhat).^2);
ss_tot = sum((y - mean(y)).^2);
if ss_tot <= 0
    R2 = NaN;
else
    R2 = 1 - ss_res/ss_tot;
end
end