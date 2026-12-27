function [totals, within] = rowsum_(a, tol, scale)
% Exact sums of the rows, correctly rounded. Two running corrections serve all
% rows at once; what they may miss is at most OFF. A sum that rounds alike at
% both ends is right, because rounding preserves the order. The few other rows,
% nonfinite ones and ties with the tolerance are summed one by one.
[m, n] = size(a);
hi = zeros(m, 1);
low = hi;
rest = hi;
missed = hi;
for j = 1:n
    b = a(:, j);
    s = hi + b;
    z = s - hi;
    e = (hi - (s - z)) + (b - z);
    hi = s;
    s = low + e;
    z = s - low;
    f = (low - (s - z)) + (e - z);
    low = s;
    rest = rest + f;
    missed = missed + abs(f);
end
s = hi + low;
z = s - hi;
rest = ((hi - (s - z)) + (low - z)) + rest;
off = 2^-51 * (n * missed + abs(rest) .* (missed > 0));
totals = s + (rest - off);
left = ~(totals == s + (rest + off));
if nargout > 1
    scale = scale(:);
    cutoff = tol * scale;
    within = abs(totals) < cutoff;
    left = left | abs(totals) == cutoff;
    if any(left)
        [totals(left), within(left)] = ...
            rowsum_one_(a(left, :), tol, scale(left));
    end
elseif any(left)
    totals(left) = rowsum_one_(a(left, :));
end
end
