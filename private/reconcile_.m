function f = reconcile_(o, ival, solver, hooked, seedfit, boundsof)
% iGRAS 2.0: older totals, uncertain new totals, subtotals, standard errors.
% igras() comes here only if one of the new options is used. The four steps
% are separate functions: older_, totals_, igras_balance and subtotals_. All
% of them work on the whole table, one vector entry per cell (column by
% column). The weight of a cell is its size w = |y|; zero and fixed cells
% have weight 0 and drop out, and the signs of the cells cancel.
%   o        - options of igras
%   solver   - an option or hook of TMPinvi was used
%   hooked   - the preestimation hook was used
%   seedfit  - the call of TMPinvi, seedfit(r, c, hook)
%   boundsof - the bounds for a given older table
[~, ~, tol, it] = controls_(0, 0, o.gras_tolerance, o.gras_iterations);
if ~(isnumeric(o.level) && isreal(o.level) && isscalar(o.level) && ...
        o.level > 0 && o.level < 1)
    error('migras:input', 'Level must be a number between 0 and 1.');
end
r = numbers_(o.b_row, max(numel(o.b_row), 1), 'b_row');
c = numbers_(o.b_col, max(numel(o.b_col), 1), 'b_col');
B = struct('nr', numel(r), 'nc', numel(c), 'n', numel(r) + numel(c), ...
           'cells', numel(r)*numel(c));
s = [stated_(o.se_row, B.nr, 'se_row'); stated_(o.se_col, B.nc, 'se_col')];
if isempty(o.b_sub) ~= isempty(o.sub) || ...
        (isempty(o.b_sub) && ~isempty(o.se_sub))
    error('migras:input', 'Subtotals need b_sub (values) and sub (cells).');
end
k = numel(o.b_sub);
v = numbers_(o.b_sub, k, 'b_sub');
s_sub = stated_(o.se_sub, k, 'se_sub');
L = selection_(o.sub, k, B);
old = older_(o, ival, [r; c], seedfit, boundsof, solver, hooked, tol, it, B);
f = newer_(o, old, [r; c], s, v, s_sub, L, tol, it, B);
end

% ---- Row and column sums ------------------------------------------------
% B is the matrix that gives the row and column sums of a table.

function s = of_(B, x)
% B x for every column of x: row sums, then column sums.
a = reshape(x, B.nr, B.nc, size(x, 2));
s = [permute(sum(a, 2), [1 3 2]); permute(sum(a, 1), [2 3 1])];
end

function z = back_(B, m)
% B'm for every column of m: m(i) + m(nr+j) at cell (i, j).
a = reshape(m, B.n, 1, size(m, 2));
z = a(1:B.nr,:,:) + permute(a(B.nr+1:end,:,:), [2 1 3]);
z = reshape(z, B.cells, size(m, 2));
end

function G = gram_(B, v)
% B diag(v) B'.
V = reshape(v, B.nr, B.nc);
G = [diag(sum(V, 2)), V; V.', diag(sum(V, 1))];
end

function q = quad_(B, M)
% b'Mb, where b is the column of B that belongs to the cell.
d = diag(M);
i = 1:B.nr;
j = B.nr+1:B.n;
q = d(i) + d(j).' + M(i,j) + M(j,i).';
q = q(:);
end

function M = pinv_(G, tol)
% Generalized inverse of a symmetric matrix. It is scaled to a unit diagonal
% first, so that lines of very different size are treated alike.
d = sqrt(max(diag(G), 0));
d(d == 0) = 1;
[v, e] = eig((G + G.') ./ (2*(d*d.')));
e = diag(e);
keep = e > tol*max(max(e), 0);
v = v(:,keep) ./ d ./ sqrt(e(keep)).';
M = v*v.';
end

% ---- Step 1: complete the older table and learn from earlier ones -------

function x = update_(x, r, c, tol, it)
% GRAS update of an earlier table. A line of one sign whose new total is
% zero becomes zero, the limit of the GRAS factor.
none = 1e-12*max(abs([r; c]));
while true
    i = abs(r) <= none & any(x, 2) & ~(any(x > 0, 2) & any(x < 0, 2));
    j = abs(c).' <= none & any(x, 1) & ~(any(x > 0, 1) & any(x < 0, 1));
    if ~any(i) && ~any(j), break; end
    x(i,:) = 0;
    x(:,j) = 0;
end
state = warning('off', 'migras:precision');
restore = onCleanup(@() warning(state)); %#ok<NASGU>
g = igras_balance(x, r, c, 'tolerance', tol, 'iterations', it);
x = g.x;
end

function a = point_(m, q, u, sg, d, B)
% Cells, dual objective and gaps of the totals at the multipliers m.
z = max(q + u.*sg.*back_(B, m), 0);
z(u <= 0) = 0;
on = u > 0;
a = struct('m', m, 'z', z, 'f', sum(z(on).^2 ./ u(on))/2 - d.'*m, ...
           'g', of_(B, sg.*z) - d);
a.gap = max(abs(a.g));
end

function z = nonnegative_(q, u, sg, d, B)
% min sum (z - q)^2 / (2u) subject to B(sg z) = d and z >= 0: Newton steps
% on the multipliers of the row and column totals.
top = max([abs(d); of_(B, q)]);
a = point_(zeros(B.n, 1), q, u, sg, d, B);
best = a;
for k = 1:500
    now = a;
    if now.gap <= 1e-15*top, break; end
    % A cell at zero keeps a small weight, so a line can leave zero.
    weight = u;
    weight(now.z <= 0) = 1e-6*u(now.z <= 0);
    step = -pinv_(gram_(B, weight), 1e-14)*now.g;
    slope = now.g.'*step;
    s = 1;
    while true
        a = point_(now.m + s*step, q, u, sg, d, B);
        if a.f <= now.f + 1e-4*s*slope || a.gap < now.gap/2 || s < 1e-12
            break
        end
        s = s/2;
    end
    if a.gap < best.gap
        best = a;
    elseif k > 5 && best.gap <= 1e-11*top
        break
    end
end
if best.gap > 1e-8*top
    error('migras:support', ['The missing cells cannot meet the totals ' ...
          'a_row and a_col with the signs of the last earlier table; ' ...
          'supply a cell that changed its sign.']);
end
z = best.z;
end

function [A, u, miss] = complete_(A, miss, G, r, c, B)
% Missing cells of the older table A with totals r and c. G is the last
% earlier table, updated to these totals: it gives the signs and sizes.
big = max(abs([r; c]));
least = 1e-9*sum(abs(G(:)));
sg = ones(size(G));
sg(G < 0) = -1;
% A cell that is zero in the earlier table starts from a small value.
small = 1e-4*max(abs(r*c.')/max(abs(sum(r)), 1e-9*sum(abs(r))), least);
q = abs(G);
q(G == 0) = small(G == 0);
A(miss) = 0;
while true
    d = [r; c] - of_(B, A(:));
    d(abs(d) <= 1e-10*big) = 0;
    % A cell that is alone in its row or column is given by the total, and
    % so is its sign.
    ni = sum(miss, 2);
    nj = sum(miss, 1);
    k = find(miss & (ni == 1 | nj == 1), 1);
    if ~isempty(k)
        [i, j] = ind2sub(size(miss), k);
        if ni(i) == 1, A(k) = d(i); else, A(k) = d(B.nr+j); end
        miss(k) = false;
        continue
    end
    % Cells of one sign that must add up to zero are zero.
    up = of_(B, double(miss(:) & sg(:) > 0));
    down = of_(B, double(miss(:) & sg(:) < 0));
    none = d == 0 & (up == 0) ~= (down == 0);
    if ~any(none), break; end
    miss(back_(B, double(none)) ~= 0) = false;
end
if any(up + down == 0 & abs(d) > 1e-6*big)
    error('migras:input', ['a_row and a_col disagree with the known ' ...
          'cells of ival.']);
end
q(~miss) = 0;
u = max(q, least);
u(~miss) = 0;
if any(miss(:))
    z = nonnegative_(q(:), u(:), sg(:), d, B);
    A = A + sg.*reshape(z, size(A));
end
end

function s = growth_(u, v)
% Size-weighted variance of the log growth of the totals.
k = u > 0 & v > 0;
s = 0;
if any(k)
    w = u(k)/sum(u(k));
    growth = log(v(k)./u(k));
    s = sum(w.*(growth - sum(w.*growth)).^2);
end
end

function d = update_errors_(g, x, skip, B)
% Errors of a GRAS update g of a table that is known (x): errors and sizes
% relative to the mean size, and leverages.
w = abs(g(:));
m = mean(w(w > 0));
h = w.*quad_(B, pinv_(gram_(B, w), 1e-10));
d = [(g(:) - x(:))/m, w/m, h];
d = d(w > 0 & ~skip(:) & h < 1 - 1e-12,:);
end

function law = law_(d)
% Variance law of these errors: a share c grows with the square of the size,
% the rest with the size. Most likely c on a grid.
best = Inf;
law = [0 0];
for c = (0:20)/20
    v = ((1 - c)*d(:,2) + c*d(:,2).^2).*(1 - d(:,3));
    s = mean(d(:,1).^2 ./ v);
    f = numel(v)*log(s) + sum(log(v));
    if f < best
        best = f;
        law = [s*(1 - c), s*c];
    end
end
end

function out = learn_(tables, G, miss, B, tol, it)
% What earlier tables teach about growth and errors. tables: earlier tables,
% oldest first, then the older table A itself. G: update of the last earlier
% table to the totals of A.
n = numel(tables);
A = tables{n};
O = tables{n-1};
known = ~miss & G ~= 0;
notes = {};
top = mean(abs(G(G ~= 0)));
phi = sum((A(known) - G(known)).^2)/sum(abs(G(known)));
if ~isfinite(phi) || phi < 1e-12*top
    phi = 1e-12*top;
    notes{end+1} = ['the last earlier table predicts the older table ' ...
                    'without error'];
end
errors = update_errors_(G, A, miss, B);
updates = double(~isempty(errors));
for k = [n-1, n-2]
    if k < 2, break; end
    x = tables{k};
    try
        g = update_(tables{k-1}, sum(x, 2), sum(x, 1).', tol, it);
    catch err
        if ~strncmp(err.identifier, 'migras:', 7), rethrow(err); end
        notes{end+1} = sprintf(['earlier table %d could not be updated ' ...
            'to the next one and was left out'], k - 1); %#ok<AGROW>
        continue
    end
    errors = [errors; update_errors_(g, x, false(size(x)), B)]; %#ok<AGROW>
    updates = updates + 1;
end
law = [];
if ~isempty(errors), law = law_(errors); end
if updates > 0 && updates < 3
    plural = {'', 's'};
    notes{end+1} = sprintf(['standard errors rest on %d earlier update%s ' ...
        'instead of 3'], updates, plural{updates});
end
if isempty(law)
    notes{end+1} = 'no earlier update can be judged: no standard errors';
end
out = struct('tau2', [growth_(sum(O, 2), sum(A, 2)); ...
                      growth_(sum(O, 1).', sum(A, 1).')], 'phi', phi, ...
             'law', law, 'updates', updates, 'size', top, 'notes', {notes});
end

% ---- Step 2: reconcile the new totals -----------------------------------

function N = parts_(live)
% Connected parts of the table: 1 for their rows, -1 for their columns.
% Within a part both sums of totals must agree.
[nr, nc] = size(live);
a = (1:nr).';
while true
    t = repmat(a, 1, nc);
    t(~live) = Inf;
    b = min(t, [], 1);
    t = repmat(b, nr, 1);
    t(~live) = Inf;
    new = min(a, min(t, [], 2));
    if isequal(new, a), break; end
    a = new;
end
a(~any(live, 2)) = Inf;
ids = reshape(unique(a(isfinite(a))), 1, []);
N = [double(a == ids); -double(b.' == ids)];
end

function s = line_(k, nr)
if k <= nr, s = sprintf('row %d', k); else, s = sprintf('column %d', k-nr); end
end

function out = totals_(z, b, s, tau2, phi, conflict, tol, B)
% Estimate of the totals as gain*b. z: older table without its fixed cells;
% b, s: new totals and standard errors, net of fixed cells. S: variances of
% the totals, grow: variance from the growth of the totals.
nr = B.nr;
n = B.n;
side = [ones(nr, 1); 2*ones(n - nr, 1)];
N = parts_(reshape(z ~= 0, nr, B.nc));
notes = {};
none = ~any(N, 2);
for k = find(none & abs(b) > tol*max(1, max(abs(b)))).'
    if s(k) == 0
        error('migras:support', ['GRAS: %s has no free cell but a ' ...
              'nonzero exact total.'], line_(k, nr));
    end
    notes{end+1} = sprintf('%s has no free cell; its total was not used', ...
                           line_(k, nr)); %#ok<AGROW>
end
b(none) = 0;
s(none) = 0;
off = @(v) abs(N.'*v) > tol*max(1, max(abs(v)));
sums = [sum(b(side == 1)); sum(b(side == 2))];
S = s.^2;
out = struct('estimate', b, 'gain', eye(n), 'S', S, 'grow', zeros(n), ...
             'g', NaN, 'factor', 1, 'notes', {notes});
if ~any(s)
    if any(off(b))
        if strcmp(conflict, 'error')
            error('migras:input', ['Inconsistent grand totals: state the ' ...
                  'standard errors of the totals or use ''conflict'', ' ...
                  '''rescale''.']);
        end
        rescalable_(sums);
        b = b.*(mean(sums)./sums(side));
        if any(off(b))
            error('migras:input', ['The totals of a separate block of ' ...
                  'the table disagree.']);
        end
        out.estimate = b;
        out.notes{end+1} = 'both grand totals were rescaled to their mean';
    end
    return
end
ratio = (sums(1) - sums(2))^2/sum(S);
if ratio > 3.84
    S = ratio*S;
    out.S = S;
    out.factor = ratio;
    out.notes{end+1} = sprintf(['the grand totals differ by %.3g of its ' ...
        'standard errors: all stated standard errors of the totals were ' ...
        'multiplied by %.3g'], sqrt(ratio), sqrt(ratio));
end
% The remaining gap of a part is spread in proportion to the variances.
v = sum(N.^2 .* S, 1).';
if any(v == 0 & off(b))
    error('migras:input', ['The exact totals of a separate block of the ' ...
          'table disagree.']);
end
v(v == 0) = Inf;
even = eye(n) - (S.*N)*(N./v.').';
if isempty(tau2)
    out.gain = even;
    out.notes{end+1} = ['no earlier table: the growth of the totals is ' ...
                        'taken as unknown'];
else
    scale = mean(sums)/sum(z);
    if ~(isfinite(scale) && scale > 0)
        error('migras:input', ['The grand totals of the older table and ' ...
              'of the new totals must have the same sign.']);
    end
    m = of_(B, z)*scale;
    H = gram_(B, abs(z)*scale);
    out.grow = H*(tau2(side).*H);
    Q = pinv_(out.grow + phi*H + diag(S), 1e-13);
    q = Q*m;
    out.g = (q.'*b)/(q.'*m);
    out.gain = even*(eye(n) - S.*(Q - (q*q.')/(q.'*m)));
end
out.estimate = even*(out.gain*b);
end

function rescalable_(sums)
if prod(sums) <= 0
    error('migras:input', ['Grand totals of different sign cannot be ' ...
          'rescaled.']);
end
end

% ---- Covariance of the error of the balanced table ----------------------
% Three sources: errors of the update (cell variances om), growth of the
% totals (grow) and errors of the new totals (S).

function c = covariance_(w, total, B)
P = pinv_(gram_(B, w), 1e-10);
rest = eye(B.n) - total.gain;
of = (total.gain.*total.S.')*total.gain.' + rest*total.grow*rest.';
c = struct('w', w, 'P', P, 'J', P*total.gain, 'rest', rest, 'of', of, ...
           'R', P*of*P, 'B', B);
end

function v = variances_(c, om)
v = om - 2*c.w.*om.*quad_(c.B, c.J) + ...
    c.w.^2 .* quad_(c.B, c.J*gram_(c.B, om)*c.J.' + c.R);
end

function v = times_(c, om, x)
bx = of_(c.B, c.w.*x);
z = om.*(x - back_(c.B, c.J.'*bx));
v = z + c.w.*back_(c.B, c.R*bx - c.J*of_(c.B, z));
end

function v = line_covariance_(c, om)
v = c.of + c.rest*gram_(c.B, om)*c.rest.';
end

function c = imputation_(w, P, D, u, o, B)
% Further errors from the completion of the older table. o: variances of the
% missing cells there, u: their weights, D: new over older size.
c = struct('w', w, 'P', P, 'D', D, 'u', u, 'o', o, ...
           'Q', pinv_(gram_(B, u), 1e-10), 'B', B);
end

function v = imputed_variances_(c)
B = c.B;
P = c.P;
D = c.D;
u = c.u;
o = c.o;
Q = c.Q;
A = gram_(B, D.*u)*Q;
Go = gram_(B, o);
Gd = gram_(B, D.*o);
N = gram_(B, D.^2 .* o) - A*Gd - Gd*A.' + A*Go*A.';
v = c.w.^2 .* quad_(B, P*N*P) + ...
    D.^2 .* (o - 2*u.*o.*quad_(B, Q) + u.^2 .* quad_(B, Q*Go*Q)) - ...
    2*D.*c.w.*(o.*(D.*quad_(B, P) - quad_(B, P*A)) - ...
               u.*quad_(B, Q*(Gd - Go*A.')*P));
end

function a = imputed_times_(c, x)
B = c.B;
a = c.D.*(x - back_(B, c.P*of_(B, c.w.*x)));
a = c.o.*(a - back_(B, c.Q*of_(B, c.u.*a)));
a = c.D.*(a - c.u.*back_(B, c.Q*of_(B, a)));
a = a - c.w.*back_(B, c.P*of_(B, a));
end

% ---- Step 4: subtotals and limits of the cells --------------------------

function [x, held] = limited_(start, lo, hi, tol, column)
% Point nearest to start with lo <= x <= hi in the metric of a covariance
% matrix whose columns are column(p): dual active-set method of Goldfarb and
% Idnani (1983). The solution is unique.
x = start;
held = zeros(0, 1);
side = zeros(0, 1);
nu = zeros(0, 1);
A = zeros(numel(x), 0);
solve = @(A, held, side, rhs) pinv_(side.*A(held,:), 1e-14)*(side.*rhs);
for pass = 1:20*numel(x)+100 %#ok<NASGU>
    over = max(lo - x, x - hi) - tol;
    over(held) = -Inf;
    [worst, p] = max(over);
    if worst <= 0
        at = hi(held);
        at(side > 0) = lo(held(side > 0));
        if ~isempty(held)
            x = start + A*solve(A, held, side, at - start(held));
        end
        x = min(max(x, lo), hi);
        x(held) = at;
        return
    end
    s = 1;
    if lo(p) <= x(p), s = -1; end
    a = s*column(p);
    own = 0;
    while true
        r = zeros(0, 1);
        if ~isempty(held), r = solve(A, held, side, a(held)); end
        z = a - A*r;
        whole = Inf;
        if s*z(p) > 1e-12*s*a(p)
            if s > 0, whole = lo(p) - x(p); else, whole = x(p) - hi(p); end
            whole = whole/(s*z(p));
        end
        back = Inf(numel(r), 1);
        back(r > 0) = nu(r > 0)./r(r > 0);
        [part, j] = min([back; Inf]);
        step = min(whole, part);
        if ~isfinite(step)
            error('migras:bounds', ['No table meets the exact totals, ' ...
                  'exact subtotals and bounds.']);
        end
        if isfinite(whole), x = x + step*z; end
        nu = nu - step*r;
        own = own + step;
        if step == whole, break; end
        held(j) = [];
        side(j) = [];
        nu(j) = [];
        A(:,j) = [];
    end
    held = [held; p]; %#ok<AGROW>
    side = [side; s]; %#ok<AGROW>
    nu = [nu; own]; %#ok<AGROW>
    A = [A, a]; %#ok<AGROW>
end
error('migras:convergence', 'The limits of the cells could not be met.');
end

function [x, held, K, s1, k] = subtotals_(y, om, times, L, b, s, lo, hi, ...
                                          reports, start)
% Move the balanced table y to the subtotals b (standard errors s, cells L)
% and into its limits. om and times: cell variances and covariance. start:
% first variances of the subtotals; the result does not depend on it.
w = abs(y);
tol = 1e-10*max(w, 1e-4*max(w));
gap = b - L*y;
VL = zeros(numel(y), numel(b));
if ~isempty(b), VL = times(L.'); end
G = L*VL;
% A subtotal that the totals already determine cannot move the table.
use = find(diag(G) + s.^2 > 1e-12*(L*om));
own = s > 0;
s1 = start;
for k = 1:300
    K = zeros(numel(y), numel(b));
    if ~isempty(use)
        K(:,use) = VL(:,use)*pinv_(G(use,use) + diag(s1(use)), 1e-12);
    end
    x = y + K*gap;
    held = zeros(0, 1);
    if any(x < lo - tol | x > hi + tol)
        unit = @(p) double((1:numel(y)).' == p);
        [x, held] = limited_(x, lo, hi, tol, ...
                             @(p) times(unit(p)) - K*VL(p,:).');
    end
    if strcmp(reports, 'gls') || ~any(own), break; end
    s2 = max(s.^2, s.*abs(b - L*x)/1.345);
    if max(abs(s2(own) - s1(own))./s(own).^2) <= 1e-6, break; end
    if k == 300
        error('migras:convergence', ['The weights of the subtotals did ' ...
              'not settle.']);
    end
    if k > 60, s1 = sqrt(s1.*s2); else, s1 = s2; end
end
wrong = find(~own & abs(b - L*x) > 1e-6*max(abs(b), L*abs(x)), 1);
if ~isempty(wrong)
    error('migras:bounds', ['Exact subtotal %d contradicts the totals, ' ...
          'the other exact subtotals or the bounds.'], wrong);
end
end

function [low, high] = cell_limits_(y, lo, hi)
% Limits of the free cells: signs are kept (at least 1e-4 of the size of a
% cell, or 1% of a tighter bound) and the bounds of the user hold.
up = y > 0;
down = y < 0;
if any((up & hi <= 0) | (down & lo >= 0) | (y == 0 & (lo > 0 | hi < 0)))
    error('migras:bounds', 'Bounds contradict the sign of a cell.');
end
low = lo;
low(up) = max(lo(up), min(1e-4*y(up), 1e-2*hi(up)));
high = hi;
high(down) = min(hi(down), max(1e-4*y(down), 1e-2*lo(down)));
low(y == 0) = 0;
high(y == 0) = 0;
end

% ---- Standard errors ----------------------------------------------------

function [se, line, group] = standard_errors_(om, cov, extra, L, K, s1, S, B)
% Standard errors of cells, totals and subtotals after step 4. K: gain of
% the subtotals, s1: their variances in the last round.
more = zeros(size(om));
if ~isempty(extra), more = imputed_variances_(extra); end
free = om + more;
se = variances_(cov, om) + more;
line = diag(line_covariance_(cov, om));
group = zeros(size(L, 1), 1);
if ~isempty(L)
    V1 = times_(cov, om, L.');
    if ~isempty(extra), V1 = V1 + imputed_times_(extra, L.'); end
    KQ = K*(L*V1 + diag(s1));
    after = @(d, k, v, kq) d - 2*sum(k.*v, 2) + sum(kq.*k, 2);
    group = after(diag(L*V1), L*K, L*V1, L*KQ);
    line = after(line, of_(B, K), of_(B, V1), of_(B, KQ));
    se = after(se, K, V1, KQ);
end
root = @(v, free) sqrt(v.*(v > 1e-10*free));
se = root(se, free);
line = root(line, diag(gram_(B, om)) + S);
group = root(group, L*free);
end

function [lower, upper] = interval_(x, se, level)
% Interval of a given level around the estimates.
z = sqrt(2)*erfinv(level);
lower = x - z*se;
upper = x + z*se;
end

% ---- Inputs, order of the steps and result ------------------------------

function v = numbers_(x, n, name)
if ~((isnumeric(x) || islogical(x)) && isreal(x) && numel(x) == n && ...
        all(isfinite(x(:))))
    error('migras:input', '%s must hold %d finite numbers.', name, n);
end
v = reshape(full(double(x)), n, 1);
end

function v = stated_(x, n, name)
% Standard errors: none = exact, one number for all or one per entry.
if isempty(x), x = 0; end
if numel(x) == 1, x = repmat(x, n, 1); end
v = numbers_(x, n, name);
if any(v < 0)
    error('migras:input', '%s must not be negative.', name);
end
end

function v = table_(x, B, name, complete)
if ~((isnumeric(x) || islogical(x)) && isreal(x) && ...
        isequal(size(x), [B.nr B.nc]) && ~any(isinf(x(:))) && ...
        ~(complete && any(isnan(x(:)))))
    word = {'', ' complete'};
    error('migras:input', '%s must be a%s finite numeric %d x %d matrix.', ...
          name, word{1 + complete}, B.nr, B.nc);
end
v = full(double(x));
end

function L = selection_(sub, k, B)
% Cells of the subtotals: row by row in sub, column by column in L.
L = zeros(0, B.cells);
if k == 0, return; end
if k == 1 && isvector(sub), sub = sub(:).'; end
if ~((isnumeric(sub) || islogical(sub)) && ...
        isequal(size(sub), [k B.cells]) && ...
        all(sub(:) == 0 | sub(:) == 1) && all(any(sub, 2)))
    error('migras:input', ['sub must hold 0 and 1, with one row per ' ...
          'subtotal and one column per cell (%d x %d).'], k, B.cells);
end
order = reshape(1:B.cells, B.nc, B.nr).';
L = full(double(sub(:,order(:))));
end

function yes = differ_(v, nr, tol)
yes = abs(sum(v(1:nr)) - sum(v(nr+1:end))) > tol*max(1, max(abs(v)));
end

function out = older_(o, ival, b, seedfit, boundsof, solver, hooked, tol, ...
                      it, B)
% Step 1: complete the older table and learn from the earlier ones.
nr = B.nr;
zero = false;
if isequal(o.zero_diagonal, 'exact'), zero = 'exact'; end
if isempty(ival), ival = NaN(nr, B.nc); end
prior = table_(ival, B, 'ival', false);
if ~o.impute && any(isnan(prior(:)))
    error('migras:input', ['With impute false, ival must be complete and ' ...
          'finite.']);
end
lo = [];
hi = [];
if ~hooked
    [lo, hi] = limits_(boundsof(prior), nr, B.nc, zero);
    prior(isnan(prior) & lo == 0 & hi == 0) = 0;
end
miss = isnan(prior);
given = ~isempty(o.a_row) || ~isempty(o.a_col);
a = [];
if given
    a = [numbers_(o.a_row, nr, 'a_row'); numbers_(o.a_col, B.nc, 'a_col')];
end
tables = o.history;
if ~iscell(tables)
    if isempty(tables), tables = {}; else, tables = {tables}; end
end
for k = 1:numel(tables)
    tables{k} = table_(tables{k}, B, sprintf('history{%d}', k), true);
end
if ~any(miss(:))
    route = 'complete';
elseif given && ~isempty(tables)
    route = 'history';
else
    route = 'tmpinvi';
end
notes = {};
fit = [];
learned = [];
u = [];
open = [];
if strcmp(route, 'tmpinvi')
    r = b;
    source = 'new totals';
    if given
        r = a;
        source = 'older totals';
        if differ_(a, nr, tol)
            error('migras:input', 'a_row and a_col have different sums.');
        end
    elseif differ_(b, nr, tol)
        sums = [sum(b(1:nr)); sum(b(nr+1:end))];
        rescalable_(sums);
        r = b.*(mean(sums)./sums([ones(nr, 1); 2*ones(B.nc, 1)]));
        source = 'new totals (rescaled to their mean)';
    end
    fit = seedfit(r(1:nr), r(nr+1:end), @hook);
    if any(fit.replaced(:))
        error('migras:input', 'Invalid mask or replaced seed cells.');
    end
    Z = fit.x;
    notes{end+1} = ['the missing cells were filled in by TMPinvi from ' ...
        'the ' source ' without an earlier table: no standard errors'];
    if ~isempty(tables)
        notes{end+1} = ['the earlier tables were not used: they need ' ...
                        'a_row and a_col'];
    end
else
    if solver || ~(isequal(o.zero_diagonal, false) || ischar(zero))
        error('migras:input', ['TMPinvi is not used here: remove its ' ...
              'options, the hooks and ''zero_diagonal'', true.']);
    end
    complete = strcmp(route, 'complete');
    if o.update && complete
        error('migras:input', 'Update true needs missing cells in ival.');
    end
    Z = prior;
    if complete
        sums = of_(B, prior(:));
        if given && any(abs(a - sums) > 1e-6*max(1, max(abs(sums))))
            error('migras:input', ['ival is complete, but its sums differ ' ...
                  'from a_row and a_col.']);
        end
        a = sums;
    end
    if ~isempty(tables)
        r = a(1:nr);
        c = a(nr+1:end);
        try
            G = update_(tables{end}, r, c, tol, it);
        catch err
            if ~strncmp(err.identifier, 'migras:', 7), rethrow(err); end
            error('migras:support', ['The last earlier table cannot be ' ...
                  'updated to the older totals: %s'], err.message);
        end
        if ~complete, [Z, u, open] = complete_(prior, miss, G, r, c, B); end
        learned = learn_([tables(:); {Z}], G, miss, B, tol, it);
        notes = [notes, learned.notes];
    end
end
out = struct('route', route, 'prior', prior, 'fit', {fit}, ...
             'notes', {notes}, 'lo', lo, 'hi', hi, 'Z', Z, ...
             'learned', {learned}, 'u', u, 'open', open);

    function pairs = hook(v)
        % Called by TMPinvi after its preestimation hook, before fitting.
        if ~isempty(v), prior = v; end
        pairs = boundsof(v);
        [lo, hi] = limits_(pairs, nr, B.nc, zero);
        if given
            % The bounds belong to the new table; only its zeros hold in
            % both.
            z = (lo == 0 & hi == 0).';
            pairs = NaN(B.cells, 2);
            pairs(z(:),:) = 0;
        end
    end
end

function f = newer_(o, old, b, s, b_sub, s_sub, L, tol, it, B)
% Steps 2 to 4 and the standard errors. old: result of older_().
nr = B.nr;
k = numel(b_sub);
learned = old.learned;
tau2 = [];
phi = NaN;
if ~isempty(learned)
    tau2 = learned.tau2;
    phi = learned.phi;
end
lo = old.lo(:);
hi = old.hi(:);
fixed = lo == hi;
offset = zeros(B.cells, 1);
offset(fixed) = lo(fixed);
z = old.Z(:);
z(fixed) = 0;
net = b - of_(B, offset);
total = totals_(z, net, s, tau2, phi, o.conflict, tol, B);
target = b + (total.estimate - net);
up = of_(B, double(z > 0)) > 0;
down = of_(B, double(z < 0)) > 0;
bad = find((up & ~down & total.estimate <= 0) | ...
           (down & ~up & total.estimate >= 0), 1);
if ~isempty(bad)
    error('migras:support', ['GRAS: %s cannot reach the total %g with ' ...
          'cells of one sign.'], line_(bad, nr), target(bad));
end
own = of_(B, offset);
target(~up & ~down) = own(~up & ~down);
pairs = NaN(nr, B.nc);
pairs(fixed) = lo(fixed);
pairs = reshape(pairs.', [], 1);
g = igras_balance(old.Z, target(1:nr), target(nr+1:end), 'tolerance', tol, ...
                  'iterations', it, 'bounds', [pairs pairs]);
y = g.x(:);
y(fixed) = 0;
w = abs(y);
x = y;
notes = old.notes;
held = zeros(0, 1);
if ~isempty(old.open), held = find(old.open(:) & y == 0 & ~fixed); end
lo(fixed) = 0;
hi(fixed) = 0;
[lo, hi] = cell_limits_(y, lo, hi);
cov = covariance_(w, total, B);
K = zeros(B.cells, k);
s1 = s_sub.^2;
rounds = 0;
if k > 0 || any(y < lo | y > hi)
    om = w;
    if ~isempty(learned)
        om = phi*w;
    elseif any(s_sub > 0) || any(s > 0)
        error('migras:input', ['Subtotals with standard errors, and ' ...
              'subtotals or bounds together with uncertain totals, need ' ...
              'at least one earlier table in history: without it the size ' ...
              'of the update errors is unknown.']);
    end
    [x, at, K, s1, rounds] = subtotals_(y, om, @(v) times_(cov, om, v), L, ...
        b_sub - L*offset, s_sub, lo, hi, o.reports, s1);
    held = [held; at];
end
if ~isempty(held)
    word = {' is', 's are'};
    notes{end+1} = sprintf(['%d cell%s at a limit: no standard error ' ...
        'there'], numel(held), word{1 + (numel(held) > 1)});
end
top = 0;
if any(w), top = mean(w(w > 0)); end
se = NaN(B.cells, 1);
line = NaN(B.n, 1);
group = NaN(k, 1);
law = [NaN NaN];
if ~isempty(learned) && ~isempty(learned.law)
    law = [learned.law(1)*top, learned.law(2)];
    extra = [];
    if any(old.u(:) > 0)
        u = old.u(:);
        D = zeros(B.cells, 1);
        on = u > 0 & z ~= 0;
        D(on) = w(on)./abs(z(on));
        extra = imputation_(w, cov.P, D, u, ...
            learned.law(1)*learned.size*u + learned.law(2)*u.^2, B);
    end
    [se, line, group] = standard_errors_(law(1)*w + law(2)*w.^2, cov, ...
        extra, L, K, s1, total.S, B);
    se(held) = NaN;
end
x = x + offset;
sums = of_(B, x);
i = 1:nr;
j = nr+1:B.n;
report = struct( ...
    'rows', lines_(b(i), s(i), sums(i), line(i), o.level), ...
    'cols', lines_(b(j), s(j), sums(j), line(j), o.level), ...
    'subtotals', lines_(b_sub, s_sub, L*x, group, o.level), ...
    'g', total.g, 'tau', [NaN; NaN], 'phi', phi, 'a', law(1), ...
    'b', law(2), 'factor', total.factor, 'updates', 0, ...
    'held', numel(held), 'rounds', rounds, 'reports', o.reports, ...
    'level', o.level, 'route', old.route, 'notes', {[notes, total.notes].'});
weight = ones(k, 1);
weight(s_sub > 0) = s_sub(s_sub > 0).^2 ./ s1(s_sub > 0);
report.subtotals.weight = weight;
if ~isempty(learned)
    report.tau = sqrt(tau2);
    report.updates = learned.updates;
end
[lower, upper] = interval_(x, se, o.level);
form = @(v) reshape(v, nr, B.nc);
data = form(x);
if o.update
    known = ~isnan(old.prior);
    data(known) = old.prior(known);
end
f = struct('fit', {old.fit}, 'gras', g, 'x_seed', old.Z, 'x', form(x), ...
           'data', data, 'se', form(se), 'lower', form(lower), ...
           'upper', form(upper), 'reconcile', report);
end

function out = lines_(given, s, estimate, se, level)
% Report on some totals or subtotals.
[lower, upper] = interval_(estimate, se, level);
change = NaN(size(s));
change(s > 0) = (estimate(s > 0) - given(s > 0))./s(s > 0);
out = struct('given', given, 'se_given', s, 'estimate', estimate, ...
             'change', change, 'se', se, 'lower', lower, 'upper', upper);
end
