function yhat = pava_isotonic(y, w)
%PAVA_ISOTONIC Pool Adjacent Violators Algorithm for isotonic regression.

y = y(:);
n = numel(y);

if nargin < 2 || isempty(w)
    w = ones(n,1);
else
    w = w(:);
end

level = zeros(n,1);
weight = zeros(n,1);
bStart = zeros(n,1);
bEnd = zeros(n,1);

m = 0;
for i = 1:n
    m = m + 1;
    level(m) = y(i);
    weight(m) = w(i);
    bStart(m) = i;
    bEnd(m) = i;

    while m > 1 && level(m-1) > level(m)
        totW = weight(m-1) + weight(m);
        level(m-1) = (weight(m-1)*level(m-1) + weight(m)*level(m)) / totW;
        weight(m-1) = totW;
        bEnd(m-1) = bEnd(m);
        m = m - 1;
    end
end

yhat = zeros(n,1);
for j = 1:m
    yhat(bStart(j):bEnd(j)) = level(j);
end
end
