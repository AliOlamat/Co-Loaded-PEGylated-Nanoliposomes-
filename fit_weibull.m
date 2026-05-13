function [Qinf, alpha, beta, rss] = fit_weibull(t, y)
%FIT_WEIBULL Fit Weibull release model using fminsearch with bounded transforms.

t = t(:); y = y(:);

lowQ = max(0.0, 0.9*max(y));
highQ = 100.0;

Q0 = min(highQ, max(y)*1.2);
alpha0 = 24.0;
beta0 = 0.8;

u1 = log((Q0 - lowQ) / (highQ - Q0 + eps));
u2 = log(alpha0);
betaMin = 0.05; betaMax = 5.0;
p = (beta0 - betaMin) / (betaMax - betaMin);
p = min(max(p, 1e-6), 1-1e-6);
u3 = log(p/(1-p));

u0 = [u1; u2; u3];

obj = @(u) sum((weibull_fun(t, unpack(u, lowQ, highQ, betaMin, betaMax)) - y).^2);

opts = optimset("Display","off","MaxIter",5000,"MaxFunEvals",20000);
uOpt = fminsearch(obj, u0, opts);

params = unpack(uOpt, lowQ, highQ, betaMin, betaMax);
Qinf = params(1); alpha = params(2); beta = params(3);

yhat = weibull_fun(t, params);
rss = sum((y - yhat).^2);
end

function params = unpack(u, lowQ, highQ, betaMin, betaMax)
Qinf = lowQ + (highQ-lowQ) ./ (1 + exp(-u(1)));
alpha = exp(u(2));
beta  = betaMin + (betaMax-betaMin) ./ (1 + exp(-u(3)));
params = [Qinf; alpha; beta];
end

function yhat = weibull_fun(t, params)
Qinf = params(1); alpha = params(2); beta = params(3);
yhat = Qinf .* (1 - exp(- (t./alpha).^beta ));
end
