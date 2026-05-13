function src00_data_overview(inFile)
%SRC00_DATA_OVERVIEW Print a quick overview of the augmented dataset.

opts = detectImportOptions(inFile, "Sheet", "Augmented_release_long");
T = readtable(inFile, opts);

fprintf("Rows (long): %d\n", height(T));
fprintf("Unique samples: %d\n", numel(unique(T.sample_id)));

formNames = unique(string(T.formulation_name));
fprintf("Formulations (%d):\n", numel(formNames));
disp(formNames);

modes = unique(string(T.augment_mode));
fprintf("Augmentation modes (%d):\n", numel(modes));
disp(modes);

times = sort(unique(T.time_h));
fprintf("Timepoints (%d):\n", numel(times));
disp(times');

try
    optsF = detectImportOptions(inFile, "Sheet", "Augmented_curve_features");
    F = readtable(inFile, optsF);
    fprintf("\nCurve feature preview:\n");
    disp(F(1:min(10,height(F)), :));
catch
    fprintf("\n(No Augmented_curve_features sheet found or could not be read.)\n");
end

end
