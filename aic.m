function A = aic(n, rss, kParams)
%AIC Akaike information criterion (Gaussian residuals, up to a constant).
rss = max(rss, 1e-12);
A = n*log(rss/n) + 2*kParams;
end
