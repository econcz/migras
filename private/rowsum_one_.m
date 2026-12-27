function [totals, within] = rowsum_one_(a, tol, scale)
% Accumulate each row as a FastTwoSum expansion. A single running correction
% can itself lose small terms when several scales cancel.
[m, n] = size(a);
totals = zeros(m, 1);
if nargout > 1, within = true(m, 1); end
parts = zeros(n, 1);
wide = any(abs(a) > 2^900, 2);
for row = 1:m
    count = 0;
    v = a(row, :);
    v = v(v ~= 0);
    if wide(row)
        % Consume the opposite sign first when available. This avoids
        % overflowing before cancellation without scaling tiny terms away.
        v = [v(v > 0) v(v < 0)];
        left = 1;
        right = numel(v);
    end
    for col = 1:numel(v)
        if ~wide(row)
            x = v(col);
        elseif count && parts(count) > 0
            x = v(right);
            right = right - 1;
        else
            x = v(left);
            left = left + 1;
        end
        j = 0;
        for i = 1:count
            y = parts(i);
            if abs(x) < abs(y)
                tmp = x;
                x = y;
                y = tmp;
            end
            hi = x + y;
            lo = y - (hi - x);
            if lo ~= 0
                j = j + 1;
                parts(j) = lo;
            end
            x = hi;
        end
        count = j;
        if x ~= 0
            count = count + 1;
            parts(count) = x;
        end
    end
    if count == 0, continue; end
    hi = parts(count);
    for i = count-1:-1:1
        x = hi;
        hi = x + parts(i);
        lo = parts(i) - (hi - x);
        if lo ~= 0
            % Account for a lower part breaking a half-way tie.
            if i > 1 && sign(lo) == sign(parts(i-1)) && (hi + 2*lo) - hi == 2*lo
                hi = hi + 2*lo;
            end
            break
        end
    end
    totals(row) = hi;
    if nargout > 1
        % Rounding preserves the order except when both sides round alike.
        cutoff = tol * scale(row);
        within(row) = abs(hi) < cutoff;
        if abs(hi) == cutoff
            terms = sign(hi) * parts(1:count).';
            within(row) = rowsum_one_(boundary_(terms, tol, scale(row))) <= 0;
        end
    end
end
if any(~isfinite(totals))
    error('migras:numeric', 'Nonfinite GRAS sum.');
end
end

function terms = boundary_(parts, tol, scale)
% Return terms of |gap| - tol*scale. Dekker's split gives the exact
% product as hi + lo. Scale by powers of two to keep the splitting
% operations and the low product in range even for extreme exponents.
if scale == 1
    terms = [parts -tol];
    return
end
up = tol * scale < 1;
if up
    a = tol * 2^256;
    b = scale / 2^128;
else
    a = tol * 2^128;
    b = scale / 2^256;
end
t = 134217729 * a;
ah = t - (t - a);
al = a - ah;
t = 134217729 * b;
bh = t - (t - b);
bl = b - bh;
hi = a * b;
lo = (((ah * bh - hi) + ah * bl) + al * bh) + al * bl;
if up
    terms = [parts * 2^128, -hi, -lo];
else
    terms = [parts, -hi * 2^128, -lo * 2^128];
end
end
