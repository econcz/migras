function f = ib_tiles(o, r, c, fixed)
% One block plan for the normal equations of completion and for signed GRAS.
d = o.reduced(:);
assert(isnumeric(d) && isreal(d) && numel(d)==2 && all(isfinite(d) & d>=3 & ...
    d==floor(d)), ...
    'Reduced size needs two integers >= 3');
v = o.ival;
assert(isnumeric(v) && isreal(v) && ismatrix(v) && ~isempty(v) && ...
    ~any(isinf(v(:))), ...
    'Invalid table');
v = double(v);
[nr, nc] = size(v);
r = margin(r, nr); c = margin(c, nc);
diag0 = isfield(o, 'zero_diagonal') && o.zero_diagonal==1;
if diag0
    j = 1+(0:min(nr, nc)-1)*(nr+1);
    assert(all(isnan(v(j)) | v(j)==0), 'Reduced diagonal must be zero');
    v(j) = 0;
end
assert(isfield(o, 'a_row')==isfield(o, 'a_col'), 'Supply both older totals');
if isfield(o, 'a_row')
    ar = margin(o.a_row, nr); ac = margin(o.a_col, nc);
    if ~any(isnan(v(:)))
        assert(max(mag(sum(v, 2)-ar), mag(sum(v, 1).'-ac))<=1e-6*max( ...
            [1;abs(ar);abs(ac)]), ...
            'Older totals differ from the table');
    end
else
    ar = r; ac = c;
end
same = @(a, b) abs(sum(a)-sum(b))<=1e-12*max(mag(a), mag(b));
assert(same(ar, ac) && (~fixed || same(r, c)), ...
    'Reduced margins have different sums');
for shifted = 0:1
    rows = tiles(nr, d(1)-1, shifted);
    cols = tiles(nc, d(2)-1, shifted);
    [a, loss] = complete(v, ar, ac, rows, cols, diag0);
    if fixed
        [b, err] = balance(a, r, c, rows, cols);
    else
        b = a; err = 0;
    end
    if ~shifted
        f = struct('x_seed', a, 'x', b, 'reduction', ...
            [double(d);numel(rows);numel(cols);loss;err]);
    end
end
gap = @(x, y) mag(x-y)/max([1e-300, mag(x), mag(y)]);
gaps = [gap(f.x_seed, a);gap(f.x, b)];
assert(all(gaps<=1e-9), 'Reduced estimates depend on partition');
f.reduction = [f.reduction;gaps];
end

function x = margin(x, n)
assert(isnumeric(x) && isreal(x) && isvector(x) && numel(x)==n && ...
    all(isfinite(x)), ...
    'Invalid margin');
x = double(x(:));
end

function s = mag(a)
s = max(abs(a(:)));
end

function b = tiles(n, cap, shifted)
cap = min(n, double(cap));
first = cap;
if shifted, first = max(1, floor(first/2)); end
b = {1:first};
for i=first+1:cap:n
    b{end+1} = i:min(i+cap-1, n);
end
end

function [r, c] = totals(x, rows, cols)
r = zeros(size(x, 1), 1); c = zeros(size(x, 2), 1);
for a=1:numel(rows)
    i = rows{a};
    for b=1:numel(cols)
        j = cols{b};
        v = x(i, j);
        r(i) = r(i)+sum(v, 2);
        c(j) = c(j)+sum(v, 1).';
    end
end
end

% Every block contributes to the same row and column residuals.
% A separate fit in each block would require extra totals.
function [x, err] = complete(v, r, c, rows, cols, diag0)
given = ~isnan(v);
if all(given(:)), x = v; err = 0; return; end
v(~given) = 0;
u = max([mag(v), mag(r)/size(v, 2), mag(c)/size(v, 1)]);
if u==0, x = v; err = 0; return; end
r = (r-sum(v, 2))/u; c = (c-sum(v, 1).')/u;
x = zeros(size(v)); p = x; old = 1;
for step=0:4000
    [a, b] = totals(x, rows, cols);
    g = -x.*given;
    for ii=1:numel(rows)
        i = rows{ii};
        for jj=1:numel(cols)
            j = cols{jj};
            g(i, j) = g(i, j)+((r(i)-a(i))+(c(j)-b(j)).');
        end
    end
    if diag0, g(1+(0:min(size(g))-1)*(size(g, 1)+1)) = 0; end
    err = mag(g)/max([1, mag(x), mag(r), mag(c)]);
    if err<=2e-14, break; end
    sq = sum(g(:).^2);
    p = g+(sq/old)*p;
    [a, b] = totals(p, rows, cols);
    den = a.'*a+b.'*b+sum(p(given).^2);
    assert(isfinite(den) && den>0, 'Reduced completion breakdown');
    x = x+(sq/den)*p; old = sq;
end
assert(err<=2e-14, 'Reduced completion did not converge');
x = v+u*x;
tol = 1e-12*mag(x);
small = abs(x)<=tol; x(small) = 0;
rest = small & abs(v)<=tol;
x(rest) = v(rest);
end

function z = factor(p, n, b)
assert(~any((p==0 & n==0 & b~=0) | (p==0 & n>0 & b>=0) | (n==0 & p>0 & ...
    b<=0)), ...
    'Reduced GRAS: incompatible signs');
z = ones(size(b));
root = abs(b)/2+sqrt((b/2).^2+p.*n);
i = b>=0 & p>0; z(i) = root(i)./p(i);
i = b<0; z(i) = n(i)./root(i);
assert(all(isfinite(z) & z>0), 'Reduced GRAS: invalid factor');
end

% Use one multiplier per row and one per column, including rows
% and columns that cross a block boundary.
function [z, err] = balance(x, r, c, rows, cols)
u = max([mag(x), mag(r), mag(c)]);
assert(isfinite(u) && u>0, 'Invalid reduced table');
r = r/u; c = c/u; z = x/u;
for step=0:1000
    [pr, pc] = totals(max(z, 0), rows, cols);
    [nr, nc] = totals(max(-z, 0), rows, cols);
    err = max(mag(pr-nr-r), mag(pc-nc-c));
    if err<=2e-14, break; end
    row = factor(pr, nr, r);
    for ii=1:numel(rows)
        i = rows{ii};
        for jj=1:numel(cols)
            j = cols{jj}; v = z(i, j);
            z(i, j) = max(v, 0).*row(i)+min(v, 0)./row(i);
        end
    end
    [~, pc] = totals(max(z, 0), rows, cols);
    [~, nc] = totals(max(-z, 0), rows, cols);
    col = factor(pc, nc, c);
    for ii=1:numel(rows)
        i = rows{ii};
        for jj=1:numel(cols)
            j = cols{jj}; v = z(i, j);
            z(i, j) = max(v, 0).*col(j).'+min(v, 0)./col(j).';
        end
    end
end
z = z*u;
assert(err<=2e-14 && all(isfinite(z(:)) & sign(z(:))==sign(x(:))), ...
    'Reduced GRAS did not converge or lost a sign');
end
