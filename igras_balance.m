function result = igras_balance(seed, b_row, b_col, varargin)
%IGRAS_BALANCE Generalized RAS (GRAS) for a complete signed table.
%   G = IGRAS_BALANCE(SEED, R, C, 'Name', Value, ...) balances the
%   complete, finite, real matrix SEED to the row totals R and the column
%   totals C by the generalized RAS method of Temurshoev, Miller and
%   Bouwmeester (2013), without fitting a model and without TMPinvi. It is
%   the second stage of IGRAS.
%
%   In plain terms: each row is stretched or shrunk until it adds up to
%   its total, the positive cells being multiplied by one factor z and the
%   negative cells divided by it. With p the positive and n the absolute
%   negative mass of the free cells and t the target less the fixed
%   cells, z > 0 solves p*z - n/z = t. Then the same is done for the
%   columns. A row and a column pass form one sweep, and sweeps repeat
%   until every row and column is within the tolerance. Zeros stay zero,
%   no cell changes its sign and fixed cells are not touched. For example,
%   SEED = [4 -1 3; 1 -5 -2], R = [13.75 -8.5] and C = [8.5 -5.25 2]
%   need 28 sweeps at the default tolerance and give [8 -0.25 6;
%   0.5 -5 -4]: the seed with the row factors (4, 1) and the column
%   factors (0.5, 1, 0.5) applied (positive cells multiplied, negative
%   cells divided by them).
%
%   Syntax
%
%     g = igras_balance(seed, b_row, b_col, 'tolerance', 1e-10, ...
%                       'iterations', 1000, 'bounds', [], ...
%                       'zero_diagonal', false)
%
%   Options
%
%     'tolerance' : double, default = 1e-10
%       Relative stopping tolerance in (0, 1); see Precision below.
%
%     'iterations' : integer, default = 1000
%       Maximum number of sweeps (a positive whole number).
%
%     'bounds' : [low high] or one pair per cell, default = []
%       One pair for all cells or an m*n x 2 matrix in row-major order,
%       NaN for an open end. Equal finite ends fix a cell; the balanced
%       table must satisfy all bounds (they are checked, not imposed).
%
%     'zero_diagonal' : false or 'exact', default = false
%       'exact' fixes the diagonal at zero (the diagonal bounds must admit
%       zero).
%
%     'replaced' : logical matrix, default = []
%       Replacement mask of a TMPinvi fit; any true cell is an error.
%
%   Output
%
%     G is a struct with the fields
%       x          - balanced table
%       converged  - true for every returned result (failure is an error)
%       iterations - number of completed sweeps (0 if SEED already meets
%                    the totals)
%       seed_error - largest scaled gap of SEED (before fixed values are
%                    installed)
%       error      - largest scaled gap of the result
%       row_error, col_error
%                  - largest absolute row and column gaps of the result,
%                    in the units of the table
%
%   Formal statement
%
%     Let p_ij = max(a_ij, 0) and n_ij = max(-a_ij, 0) be the positive and
%     negative parts of the free cells of the seed, and let the row and
%     column targets be net of the fixed cells. GRAS returns x_ij = r_i s_j
%     p_ij - n_ij / (r_i s_j) with multipliers r_i, s_j > 0 such that every
%     row and column meets its target; this solution minimizes the
%     information loss sum |a_ij| z_ij ln(z_ij / e), z_ij = x_ij / a_ij
%     (Temurshoev, Miller and Bouwmeester, 2013). Each sweep solves P z - N
%     / z = t for every row and then every column, with P and N the current
%     positive and negative masses of the line and t its target: z = (t +
%     sqrt(t^2 + 4 P N)) / (2 P), or z = -N / t if P = 0. For a nonnegative
%     seed the method reduces to classical RAS, i.e. iterative proportional
%     fitting (Deming and Stephan, 1940), which preserves every odds ratio
%     of the seed; GRAS extends it to tables with negative cells (Junius and
%     Oosterhaven, 2003).
%
%   Precision
%
%     Both sets of totals are tested at the start (sweep 0) and after
%     every completed sweep, on unrounded values. A row or column is
%     accepted when its absolute gap is at most tolerance times its scale,
%     the largest of 1, abs(target) and the largest absolute free cell of
%     that row or column (fixed cells do not count). The tolerance is
%     therefore relative to the size of the data, whatever their units.
%     A small net total of large cells can be missed completely or have
%     the opposite sign, even when SEED is returned unchanged: with cells
%     near 1e6 and a target near 0, the gap can reach about 1e-4 at the
%     default 1e-10 and about 1 at 1e-6. The warning migras:precision is
%     given when a nonzero target is missed by at least its own size.
%     Check G.row_error and G.col_error against the precision needed in
%     your units. Looser values such as 1e-6 need fewer sweeps; values
%     below about 1e-14 may be unattainable in double precision.
%
%   Rounding safeguards
%
%     An exactly balanced line keeps the factor one. A sole free nonzero
%     cell receives the residual target directly, and two opposite cells
%     at zero net share one scaled geometric mean. Negative targets use
%     the reciprocal factor so that opposite totals are treated alike. For
%     subnormal cells or a stalled table, successive single-cell lines may
%     be resolved directly; this is accepted only if every sign and both
%     sets of totals match exactly. Nothing is clipped, and no partial
%     result is returned on failure.
%
%   Limitations
%
%     A balanced table meets its totals but is not thereby a better estimate
%     of the true table. Only fixed cells and an exact zero diagonal are
%     imposed during balancing; other bounds are checked on the result. A
%     total that needs a cell that is zero in the seed cannot be met. Small
%     totals of large cells are met only to the precision of the cells, and
%     nearly decomposable tables can need many thousands of sweeps.
%
%   Errors use the identifiers migras:input, :support, :numeric, :bounds
%   and :convergence.
%
%   Example
%
%     g = igras_balance([4 -1 3; 1 -5 -2], [13.75 -8.5], [8.5 -5.25 2]);
%     disp(g.x)                                  % [8 -0.25 6; 0.5 -5 -4]
%     disp(g.iterations)                         % 28
%
%   See also IGRAS.
o = struct('tolerance', 1e-10, 'iterations', 1000, 'bounds', [], ...
           'zero_diagonal', false, 'replaced', []);
if mod(numel(varargin), 2)
    error('migras:input', 'Expected name-value pairs.');
end
for k = 1:2:numel(varargin)
    name = varargin{k};
    if isa(name, 'string') && isscalar(name), name = char(name); end
    if ~ischar(name) || size(name, 1) ~= 1 || ~isfield(o, lower(name))
        error('migras:input', 'Unknown balancing option.');
    end
    o.(lower(name)) = varargin{k+1};
end
[r, c, tol, it] = controls_(b_row, b_col, o.tolerance, o.iterations);
m = numel(r);
n = numel(c);
if ~((isnumeric(seed) || islogical(seed)) && isreal(seed) && ...
        isequal(size(seed), [m n]) && all(isfinite(seed(:))))
    error('migras:input', 'Expected a finite real seed matching the margins.');
end
if ~isempty(o.replaced) && ...
        (~isequal(size(o.replaced), [m n]) || any(o.replaced(:)))
    error('migras:input', 'Invalid mask or replaced seed cells.');
end
seed = full(double(seed));
[lo, hi] = limits_(o.bounds, m, n, o.zero_diagonal);
fixed = lo == hi;
initial = errors_(seed, fixed, r, c, tol);
offset = zeros(m, n);
offset(fixed) = lo(fixed);
free = seed;
free(fixed) = 0;
[rs, cs] = scales_(offset, fixed, r, c);
[dr, rowOK] = rowsum_([offset -r], tol, rs);
[dc, colOK] = rowsum_([offset.' -c], tol, cs);
u = -dr;
v = -dc;
P = max(free, 0);
N = max(-free, 0);
support_(any(P, 2), any(N, 2), u, rowOK);
support_(any(P, 1).', any(N, 1).', v, colOK);
nr = sum(free ~= 0, 2);
nc = sum(free ~= 0, 1).';
% The column step cancels a row factor on every singleton column.
% Skip rows with no other edges before a subnormal can round to zero.
shared = any(free(:,nc > 1) ~= 0, 2);
leaves = any(nr == 1) || any(nc == 1);
tiny = leaves && (any(free(:) ~= 0 & abs(free(:)) < realmin) || ...
    any(u ~= 0 & abs(u) < realmin) || any(v ~= 0 & abs(v) < realmin));
previous = [];
for sweep = 0:it
    x = P - N + offset;
    if any(~isfinite(x(:))) || any(sign(P(:)-N(:)) ~= sign(free(:)))
        error('migras:numeric', 'Nonfinite cell or lost free-cell sign.');
    end
    [err, re, ce, within, dr] = errors_(x, fixed, r, c, tol);
    if within
        if any(x(:) < lo(:) | x(:) > hi(:))
            error('migras:bounds', 'Balanced table violates bounds.');
        end
        warn_missed_(x, r, c);
        result = struct('x', x, 'converged', true, 'iterations', sweep, ...
                        'seed_error', initial, 'error', err, ...
                        'row_error', re, 'col_error', ce);
        return
    end
    if sweep == it, break; end
    if leaves && (tiny || isequal(x, previous))
        leaves = false;
        forced = forced_projection_(free, offset, r, c);
        if ~isempty(forced)
            P = max(forced, 0);
            N = max(-forced, 0);
            continue
        end
    end
    if leaves, previous = x; end
    [P, N] = project_(P, N, u, shared & dr ~= 0, nr);
    dc = rowsum_([(P - N + offset).' -c]);
    [pt, nt] = project_(P.', N.', v, dc ~= 0, nc);
    P = pt.';
    N = nt.';
end
error('migras:convergence', ['GRAS did not converge in %d sweeps at ' ...
      'tolerance %g (error %g); allow more sweeps or a looser ' ...
      'tolerance.'], it, tol, err);
end

function [lo, hi] = limits_(bounds, m, n, diagonal)
if isequal(bounds, []), bounds = [-Inf Inf]; end
if ~((isnumeric(bounds) || islogical(bounds)) && isreal(bounds) && ...
        ismatrix(bounds) && size(bounds, 2) == 2 && ...
        (size(bounds, 1) == 1 || size(bounds, 1) == m*n))
    error('migras:input', 'Supply one [low high] pair or one per cell.');
end
b = full(double(bounds));
if size(b, 1) == 1, b = repmat(b, m*n, 1); end
lo = reshape(b(:,1), n, m).';
hi = reshape(b(:,2), n, m).';
lo(isnan(lo)) = -Inf;
hi(isnan(hi)) = Inf;
if any(lo(:) > hi(:) | lo(:) == Inf | hi(:) == -Inf)
    error('migras:input', 'Invalid lower or upper bounds.');
end
if strcmp(diagonal, 'exact')
    d = 1:m+1:(m+1)*(min(m,n)-1)+1;
    if any(lo(d) > 0 | hi(d) < 0)
        error('migras:input', 'Diagonal bounds must admit zero.');
    end
    lo(d) = 0;
    hi(d) = 0;
elseif ~isequal(diagonal, false)
    error('migras:input', 'Use false or ''exact'' for the diagonal.');
end
end

function [rs, cs] = scales_(x, fixed, r, c)
% Tolerance is relative to the largest of one, the target and the
% free cells of that margin: a zero-net row of large cells cannot be
% resolved below their spacing. Fixed cells are constants, not scale.
z = abs(x);
z(fixed) = 0;
rs = max(max(1, abs(r)), max(z, [], 2));
cs = max(max(1, abs(c)), max(z, [], 1).');
end

function [err, re, ce, within, dr] = errors_(x, fixed, r, c, tol)
% Subtraction after rounding a margin could erase the entire residual.
[rs, cs] = scales_(x, fixed, r, c);
[dr, rowOK] = rowsum_([x -r], tol, rs);
[dc, colOK] = rowsum_([x.' -c], tol, cs);
within = all(rowOK) && all(colOK);
dr = abs(dr);
dc = abs(dc);
re = max(dr);
ce = max(dc);
err = max([dr ./ rs; dc ./ cs]);
end

function warn_missed_(x, r, c)
% The table is accepted, but a nonzero target is missed by its own size.
t = [r; c];
gap = abs([rowsum_([x -r]); rowsum_([x.' -c])]);
missed = find(t ~= 0 & gap >= abs(t));
if ~isempty(missed)
    i = missed(1);
    if i <= numel(r)
        name = sprintf('row %d', i);
    else
        name = sprintf('column %d', i - numel(r));
    end
    warning('migras:precision', ['GRAS: %s misses its target %g by %g ' ...
            '(nonzero targets missed by at least their own size: %d); ' ...
            'tighten the tolerance if such totals matter.'], ...
            name, t(i), gap(i), numel(missed));
end
end

function support_(pos, neg, b, within)
if any(~isfinite(b))
    error('migras:numeric', 'Nonfinite residual targets.');
end
if any((pos & ~neg & b <= 0) | (neg & ~pos & b >= 0) | ...
       (~pos & ~neg & ~within))
    error('migras:support', 'Infeasible signs or empty support.');
end
end

function freeX = forced_projection_(free, offset, r, c)
% Eliminate terminal edges. Each has a forced value and a multiplier
% recoverable in reverse order. No cell on a cycle is adjusted.
left = free ~= 0;
x = offset;
while true
    changed = false;
    for target = {r, c}
        i = find(sum(left, 2) == 1);
        if ~isempty(i)
            [~, j] = max(left(i,:), [], 2);
            ij = sub2ind(size(x), i, j);
            x(ij) = -rowsum_([x(i,:) -target{1}(i)]);
            left(ij) = false;
            changed = true;
        end
        x = x.';
        left = left.';
    end
    if ~changed, break; end
end
x(left) = free(left);
freeX = x - offset;
if any(sign(freeX(:)) ~= sign(free(:))) || ...
        any(rowsum_([x -r])) || any(rowsum_([x.' -c]))
    freeX = [];
end
end

function g = geometric_(p, n)
% A single square root preserves exact products like 300000*1200000.
% Normalize extreme operands independently by even powers of two.
[x,i] = log2(p);
[y,j] = log2(n);
e = i + j;
g = pow2(sqrt(pow2(x.*y, mod(e,2))), floor(e/2));
end

function [P, N] = project_(P, N, b, active, count)
% An exact margin has multiplier one. Cancel the ratios algebraically on
% a singleton and use one common geometric mean on a zero-net pair.
active = active & count > 0;
single = active & count == 1;
if any(single)
    P(single,:) = (P(single,:) > 0) .* b(single);
    N(single,:) = (N(single,:) > 0) .* -b(single);
end
pair = active & count == 2 & b == 0;
if any(pair)
    g = geometric_(max(P(pair,:), [], 2), max(N(pair,:), [], 2));
    P(pair,:) = (P(pair,:) > 0) .* g;
    N(pair,:) = (N(pair,:) > 0) .* g;
end
i = find(active & ~single & ~pair);
% For negative targets solve the conjugate equation by exchanging signs.
flip = i(b(i) < 0);
if ~isempty(flip)
    tmp = P(flip,:);
    P(flip,:) = N(flip,:);
    N(flip,:) = tmp;
end
while ~isempty(i)
    [p, u] = mass_(P(i,:));
    [n, v] = mass_(N(i,:));
    % With masses p*u^2 and n*v^2 substitute a = z*v/u.
    a = factors_(p, n, abs(b(i)) ./ (u.*v)) .* (v./u);
    % Apply a power of two first if the ratio exceeds the safe range.
    high = a > 2^1000;
    low = a < 2^-1000;
    a(high) = 2^512;
    a(low) = 2^-512;
    if any(~isfinite(a) | a <= 0)
        error('migras:numeric', 'Invalid GRAS factor.');
    end
    P(i,:) = P(i,:) .* a;
    N(i,:) = N(i,:) ./ a;
    i = i(high | low);
    if any(sum(P(i,:) + N(i,:) > 0, 2) ~= count(i))
        error('migras:numeric', 'Lost free-cell sign.');
    end
end
if ~isempty(flip)
    tmp = P(flip,:);
    P(flip,:) = N(flip,:);
    N(flip,:) = tmp;
end
end

function [p, u] = mass_(x)
% Give each sign its own headroom so the smaller mass is not lost.
u = ones(size(x,1), 1);
large = max(x, [], 2) > 2^900;
if any(large)
    u(large) = 2^32;
    x(large,:) = x(large,:) / 2^64;
end
p = rowsum_(x);
end

function a = factors_(p, n, b)
% Positive root of p*a - n/a = b with nonnegative target b.
a = b ./ p;
k = n > 0;
if ~any(k), return; end
pp = p(k);
g = geometric_(pp, n(k));
s = max(g, b(k));
t = b(k) ./ s;
q = g ./ s;
h = (sqrt(t.*t + 4*(q.*q)) + t) / 2;
% Form the positive mass first unless near the exponent limits.
edge = s < 2^-900 | s > 2^900;
z = (s .* h) ./ pp;
z(edge) = (s(edge) ./ pp(edge)) .* h(edge);
a(k) = z;
end
