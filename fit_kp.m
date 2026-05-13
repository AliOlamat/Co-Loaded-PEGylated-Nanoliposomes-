function [k, n, rss, nPts] = fit_kp(t, y)
%FIT_KP Fit Korsmeyer–Peppas-like power law on early phase (t <= 6h): Q(t)=k*t^n

t = t(:); y = y(:);

mask = t <= 6.0;
t2 = t(mask); y2 = y(mask);
nPts = numel(t2);

n0 = 0.3;
k0 = max(y2(1) / max(t2(1)^n0, eps), 1e-6);

u1 = log(k0);
p = n0/2; p = min(max(p, 1e-6), 1-1e-6);
u2 = log(p/(1-p));

obj = @(u) sum((kp_fun(t2, unpack(u)) - y2).^2);

opts = optimset("Display","off","MaxIter",5000,"MaxFunEvals",20000);
uOpt = fminsearch(obj, [u1; u2], opts);

params = unpack(uOpt);
k = params(1); n = params(2);

yhat = kp_fun(t2, params);
rss = sum((y2 - yhat).^2);
end

function params = unpack(u)
k = exp(u(1));
n = 2 ./ (1 + exp(-u(2)));
params = [k; n];
end

function yhat = kp_fun(t, params)
k = params(1); n = params(2);
yhat = k .* (t.^n);
end
