function outPng = export_R2_table_figure(TR2, outDir)
%EXPORT_R2_TABLE_FIGURE
% Render the kinetic R^2 table as a figure and export as PNG (300 dpi).
% Fixes MATLAB uitable limitation by converting strings -> char.

figDir = fullfile(outDir, "nanolipo_figs");
if ~isfolder(figDir), mkdir(figDir); end
outPng = fullfile(figDir, "FigX_KineticModel_R2_Table.png");

% Make a copy and round numeric columns for display
T = TR2;

numCols = ["R2_ZeroOrder","R2_FirstOrder","R2_Higuchi","R2_KorsmeyerPeppas","KP_n"];
for c = numCols
    if ismember(c, string(T.Properties.VariableNames))
        T.(char(c)) = round(T.(char(c)), 4);
    end
end

% Convert table to cell array suitable for uitable (numeric/logical/char ONLY)
data = table2cell(T);
for i = 1:numel(data)
    if isstring(data{i})
        data{i} = char(data{i});
    elseif iscategorical(data{i})
        data{i} = char(string(data{i}));
    end
end

colNames = T.Properties.VariableNames;

fig = figure('Color','w','Position',[100 100 1250 320]);
axis off
title("Kinetic model fitting (R^2) for nanoliposome release", ...
    "FontSize", 14, "FontWeight","bold");

uit = uitable(fig, ...
    "Data", data, ...
    "ColumnName", colNames, ...
    "Units", "normalized", ...
    "Position", [0.02 0.08 0.96 0.78]);

% Style (best effort)
try
    uit.FontSize = 11;
    uit.RowName = [];
catch
end

% Export
try
    exportgraphics(fig, outPng, "Resolution", 300);
catch
    print(fig, outPng, "-dpng", "-r300");
end

close(fig);
fprintf("Saved: %s\n", outPng);
end