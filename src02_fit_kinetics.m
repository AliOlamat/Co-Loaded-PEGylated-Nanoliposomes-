function src02_fit_kinetics(inFile, outDir)
%SRC02_FIT_KINETICS Fit Weibull + KP kinetics for each replicate curve and select by AIC.

opts = detectImportOptions(inFile, "Sheet", "Augmented_release_long");
T = readtable(inFile, opts);
T = sortrows(T, {'sample_id','time_h'});

sampleIDs = unique(T.sample_id);
rows = cell(numel(sampleIDs),1);

for i = 1:numel(sampleIDs)
    sid = sampleIDs(i);
    G = T(T.sample_id == sid, :);

    t = double(G.time_h);
    y = double(G.release_pct);

    try
        [Qinf, alpha, beta, rssW] = fit_weibull(t, y);
        aicW = aic(numel(t), rssW, 3);
    catch
        Qinf = NaN; alpha = NaN; beta = NaN; rssW = NaN; aicW = NaN;
    end

    try
        [kKP, nKP, rssKP, nPts] = fit_kp(t, y);
        aicKP = aic(nPts, rssKP, 2);
    catch
        kKP = NaN; nKP = NaN; rssKP = NaN; aicKP = NaN;
    end

    if isfinite(aicW) && (~isfinite(aicKP) || aicW < aicKP)
        best = "Weibull";
    else
        best = "Korsmeyer-Peppas";
    end

    tmp = table();
    tmp.sample_id = sid;
    tmp.augment_mode = string(G.augment_mode(1));
    tmp.formulation_code = string(G.formulation_code(1));
    tmp.formulation_name = string(G.formulation_name(1));
    tmp.EE_sample = double(G.EE_sample(1));

    tmp.weibull_Qinf = Qinf;
    tmp.weibull_alpha = alpha;
    tmp.weibull_beta = beta;
    tmp.weibull_rss = rssW;
    tmp.weibull_AIC = aicW;

    tmp.KP_k = kKP;
    tmp.KP_n = nKP;
    tmp.KP_rss = rssKP;
    tmp.KP_AIC = aicKP;

    tmp.best_model_by_AIC = best;

    rows{i} = tmp;
end

out = vertcat(rows{:});
outPath = fullfile(outDir, "kinetics_params.csv");
writetable(out, outPath);
fprintf("Saved: %s\n", outPath);

end
