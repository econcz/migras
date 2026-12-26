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

function V = root_(G, tol)
% Factor V of the generalized inverse V*V.' of a symmetric matrix. It is
% scaled to a unit diagonal first, so that lines of very different size are
% treated alike.
d = sqrt(max(diag(G), 0));
d(d == 0) = 1;
[v, e] = eig((G + G.') ./ (2*(d*d.')));
e = diag(e);
keep = e > tol*max(max(e), 0);
V = v(:,keep) ./ d ./ sqrt(e(keep)).';
end

function M = pinv_(G, tol)
V = root_(G, tol);
M = V*V.';
end

function v = clean_(v, big)
% Variances v, computed as the difference of variances of a given size (big):
% what is below 1e-10 of this size is rounding noise.
v(~(big > 0 & v > 1e-10*big)) = 0;
end

function v = size_(P, N, B)
% This size for b'P N P b (N: variances, not negative) at every cell. If it
% is itself zero but for rounding, the sum without signs gives the limit.
v = max(quad_(B, P*N*P), 1e-4*quad_(B, abs(P)*N*abs(P)));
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
z(z <= 1e-12*top) = 0; % rounding noise in cells that are zero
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
% Size-weighted variance of the log growth of the totals; below 1e-24 it is
% rounding noise.
k = u > 0 & v > 0;
s = 0;
if any(k)
    w = u(k)/sum(u(k));
    growth = log(v(k)./u(k));
    s = sum(w.*(growth - sum(w.*growth)).^2);
end
if s <= 1e-24, s = 0; end
end

function d = update_errors_(g, x, skip, B)
% Errors of a GRAS update g of a table that is known (x): errors and sizes
% relative to the mean size, and leverages.
w = abs(g(:));
m = mean(w(w > 0));
h = w.*quad_(B, pinv_(gram_(B, w), 1e-10));
e = g(:) - x(:);
e(abs(e) <= 1e-12*w) = 0;
d = [e/m, w/m, h];
d = d(w > 0 & ~skip(:) & h < 1 - 1e-12,:);
end

function law = law_(d)
% Variance law of these errors: a share c grows with the square of the size,
% the rest with the size. Most likely c on a grid; the smallest one if several
% are equally likely.
best = Inf;
law = [0 0];
if ~any(d(:,1)), return; end
for c = (0:20)/20
    v = ((1 - c)*d(:,2) + c*d(:,2).^2).*(1 - d(:,3));
    s = mean(d(:,1).^2 ./ v);
    f = numel(v)*log(s) + sum(log(v));
    if f < best - 1e-6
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
top = 0;
if any(G(:)), top = mean(abs(G(G ~= 0))); end
phi = sum((A(known) - G(known)).^2)/sum(abs(G(known)));
% Errors below 0.01% of a mean cell: a smaller phi would make step 4 almost
% singular, so that rounding decides.
if ~isfinite(phi) || phi < 1e-8*top
    phi = 1e-8*top;
    notes{end+1} = ['the last earlier table predicts the older table ' ...
                    'without error: phi was set to its lower limit'];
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
    e = update_errors_(g, x, false(size(x)), B);
    errors = [errors; e]; %#ok<AGROW>
    updates = updates + double(~isempty(e));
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

function s = whole_(x)
% Sum of cells of both signs: it can be zero but for rounding.
s = sum(x);
if abs(s) <= 1e-12*sum(abs(x)), s = 0; end
end

function out = totals_(z, b, s, tau2, phi, conflict, tol, B)
% Estimate of the totals as gain*b. z: older table without its fixed cells;
% b, s: new totals and standard errors, net of fixed cells. S: variances of
% the totals; grow*grow.' is the covariance of their growth.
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
sums = [whole_(b(side == 1)); whole_(b(side == 2))];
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
    out.notes{end+1} = sprintf(['the grand totals differ by %.3g ' ...
        'standard errors of their difference: all stated standard ' ...
        'errors of the totals were multiplied by %.3g'], ...
        sqrt(ratio), sqrt(ratio));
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
    if mean(sums)*whole_(z) <= 0
        error('migras:input', ['The grand totals of the older table and ' ...
              'of the new totals must have the same sign.']);
    end
    scale = mean(sums)/whole_(z);
    m = of_(B, z)*scale;
    H = gram_(B, abs(z)*scale);
    out.grow = H.*sqrt(tau2(side)).';
    % The gap says nothing about the growth and is closed first: with it Q is
    % almost singular if the errors of the totals are small. The errors that
    % are left have the covariance S. Its diagonal is the sum of the other
    % entries: a difference of variances would lose digits.
    S = even.*S.';
    S(1:n+1:end) = 0;
    S(1:n+1:end) = sum(abs(S), 2);
    Q = pinv_(out.grow*out.grow.' + phi*H + S, 1e-13);
    q = Q*m;
    out.g = (q.'*(even*b))/(q.'*m);
    out.gain = (eye(n) - S*(Q - (q*q.')/(q.'*m)))*even;
end
out.estimate = even*(out.gain*b);
out.estimate(s > 0 & abs(out.estimate) <= 1e-12*max(abs(b))) = 0;
end

function rescalable_(sums)
if prod(sums) <= 0
    error('migras:input', ['Grand totals of different sign cannot be ' ...
          'rescaled.']);
end
end

% ---- Covariance of the error of the balanced table ----------------------
% The errors have up to three independent sources: the update of the table
% (cell variances om), the new totals (errors S, growth of the totals grow)
% and the completion of the older table. Every source is a struct with the
% variances of the cells (cell) and of the totals (line), the product of its
% covariance matrix with a matrix x (times), and the size that the variances
% of the sums f of cells have before their errors cancel (size). Rounding
% noise is removed source by source: an error that is known and small, such
% as that of a rounded total, must not vanish beside a large one.

function M = trim_(M, big)
% A share below 1e-10 adds less than 1e-10 of the variance of a total.
M(abs(M) <= 1e-10*big) = 0;
end

function [P, given, update] = covariance_(w, total, B)
% given: source of the new totals, update(om): source of the update, P: the
% generalized inverse that both need.
P = pinv_(gram_(B, w), 1e-10);
gain = trim_(total.gain, 1);
J = P*gain;
rest = trim_(eye(B.n) - gain, 1);
grow = trim_(rest*total.grow, abs(rest)*abs(total.grow));
of = (gain.*total.S.')*gain.' + grow*grow.';
R = P*of*P;
top = w.^2 .* size_(P, diag(diag(of)), B);
given = struct('cell', clean_(w.^2 .* quad_(B, R), top), ...
               'line', diag(of), ...
               'times', @(x) w.*back_(B, R*of_(B, w.*x)), ...
               'size', @(f) f(sqrt(top)).^2);
update = @(om) updated_(om, w, J, rest, B);
end

function s = updated_(om, w, J, rest, B)
G = gram_(B, om);
square = @(M) sum((M*G).*M, 2);
v = om - 2*w.*om.*quad_(B, J) + w.^2 .* quad_(B, J*G*J.');
s = struct('cell', clean_(v, om), ...
           'line', clean_(square(rest), square(abs(rest))), ...
           'times', @(x) updated_times_(x, om, w, J, B), ...
           'size', @(f) f(om));
end

function z = updated_times_(x, om, w, J, B)
z = om.*(x - back_(B, J.'*of_(B, w.*x)));
z = z - w.*back_(B, J*of_(B, z));
end

function s = imputation_(w, P, D, u, o, B)
% Errors from the completion of the older table. o: variances of the missing
% cells there, u: their weights, D: new over older size.
Q = pinv_(gram_(B, u), 1e-10);
A = gram_(B, D.*u)*Q;
Go = gram_(B, o);
Gd = gram_(B, D.*o);
N = gram_(B, D.^2 .* o);
top = D.^2 .* o + w.^2 .* size_(P, N, B);
N = N - A*Gd - Gd*A.' + A*Go*A.';
v = w.^2 .* quad_(B, P*N*P) + ...
    D.^2 .* (o - 2*u.*o.*quad_(B, Q) + u.^2 .* quad_(B, Q*Go*Q)) - ...
    2*D.*w.*(o.*(D.*quad_(B, P) - quad_(B, P*A)) - ...
             u.*quad_(B, Q*(Gd - Go*A.')*P));
s = struct('cell', clean_(v, top), 'line', zeros(B.n, 1), ...
           'times', @(x) imputed_times_(x, w, P, D, u, o, Q, B), ...
           'size', @(f) f(sqrt(top)).^2);
end

function a = imputed_times_(x, w, P, D, u, o, Q, B)
a = D.*(x - back_(B, P*of_(B, w.*x)));
a = o.*(a - back_(B, Q*of_(B, u.*a)));
a = D.*(a - u.*back_(B, Q*of_(B, a)));
a = a - w.*back_(B, P*of_(B, a));
end

function parts = sources_(parts, L)
% The same sources with their covariances of cells and subtotals (V = V L'),
% and of the subtotals (G = L V L', variances: group).
for k = 1:numel(parts)
    p = parts{k};
    p.V = zeros(size(L, 2), size(L, 1));
    p.group = zeros(size(L, 1), 1);
    if ~isempty(L), p.V = p.times(L.'); end
    p.G = L*p.V;
    if ~isempty(L), p.group = clean_(diag(p.G), p.size(@(x) L*x)); end
    parts{k} = p;
end
end

function v = total_(parts, name)
v = parts{1}.(name);
for k = 2:numel(parts), v = v + parts{k}.(name); end
end

function v = column_(p, parts, free)
% Column p of the covariance matrix of the cells that can move (free).
e = double((1:numel(free)).' == p);
v = zeros(numel(free), 1);
for k = 1:numel(parts)
    times = parts{k}.times;
    v = v + times(e);
end
v(~free) = 0;
end

% ---- Step 4: subtotals and limits of the cells --------------------------

function x = limited_(start, lo, hi, tol, column, least)
% Point nearest to start with lo <= x <= hi in the metric of a covariance
% matrix whose columns are column(p): dual active-set method of Goldfarb and
% Idnani (1983). The solution is unique. least: a cell with a smaller variance
% cannot move.
x = start;
held = zeros(0, 1);
side = zeros(0, 1);
nu = zeros(0, 1);
A = zeros(numel(x), 0);
for pass = 1:20*numel(x)+100 %#ok<NASGU>
    over = max(lo - x, x - hi) - tol;
    over(held) = -Inf;
    [worst, p] = max(over);
    if worst <= 0
        at = hi(held);
        at(side > 0) = lo(held(side > 0));
        if ~isempty(held)
            V = root_(side.*A(held,:), 1e-14);
            x = start + (A*V)*(V.'*(side.*(at - start(held))));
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
        if ~isempty(held)
            V = root_(side.*A(held,:), 1e-14);
            r = V*(V.'*(side.*a(held)));
            r(abs(r) <= 1e-12*(abs(V)*(abs(V).'*abs(a(held))))) = 0;
        end
        z = a - A*r;
        whole = Inf;
        if s*z(p) > least(p)
            if s > 0, whole = lo(p) - x(p); else, whole = x(p) - hi(p); end
            whole = whole/(s*z(p));
        end
        back = Inf(numel(r), 1);
        back(r > 0) = nu(r > 0)./r(r > 0);
        [part, j] = min([back; Inf]);
        step = min(whole, part);
        if ~isfinite(step)
            % Exact information determines this cell: it can only miss its
            % limit by rounding.
            if worst > 1e4*tol(p), no_table_(); end
            tol(p) = Inf;
            x = limited_(start, lo, hi, tol, column, least);
            return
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
no_table_();
end

function no_table_()
error('migras:bounds', ['No table meets the exact totals, exact subtotals ' ...
      'and bounds.']);
end

function [x, K, s1, rounds, exact] = subtotals_(y, parts, L, b, s, lo, ...
                                                hi, reports)
% Move the balanced table y to the subtotals b (standard errors s, cells L)
% and into its limits. parts: sources of error. Returns also the gain K of the
% subtotals, their variances s1, the number of rounds and what exact
% information determines (exact).
parts = sources_(parts, L);
exact = struct('cell', total_(parts, 'cell') == 0, ...
               'line', total_(parts, 'line') == 0, ...
               'group', total_(parts, 'group') == 0);
solution = @(s1, far) pulled_(y, parts, L, b, s, lo, hi, exact, s1, far);
none = zeros(size(b));
s1 = s.^2;
[x, K] = solution(s1, none);
rounds = 1;
own = s > 0;
if strcmp(reports, 'gls') || ~any(own), return; end
% A subtotal further than 1.345 standard errors from the table is far. The
% right ones are found by exchange: all wrong ones at once as long as their
% number falls (with three more tries), otherwise only the last one, which
% always ends. At the edge a subtotal counts as far first.
edge = 1.345*s;
enter = edge*(1 - 1e-9);
far = none;
fewest = Inf;
tries = 0;
while true
    r = b - L*x;
    wrong = find((far == 0 & own & abs(r) > enter) | ...
                 (far ~= 0 & far.*r < edge*(1 - 1e-9)));
    if isempty(wrong), break; end
    if rounds == 1000
        error('migras:convergence', ['The weights of the subtotals did ' ...
              'not settle.']);
    end
    if numel(wrong) < fewest
        fewest = numel(wrong);
        tries = 3;
    elseif tries > 0
        tries = tries - 1;
    else
        wrong = wrong(end);
    end
    back = wrong(far(wrong) ~= 0);
    far(wrong) = sign(r(wrong));
    far(back) = 0;
    enter(back) = edge(back)*(1 + 1e-9);
    [x, K] = solution(s1, far);
    rounds = rounds + 1;
end
if any(far)
    % Their variances give the same table and the standard errors.
    s1 = max(s1, s.*abs(r)/1.345);
    [x, K] = solution(s1, none);
end
end

function [x, K] = pulled_(y, parts, L, b, s, lo, hi, exact, s1, far)
% Table for subtotals with the variances s1 and their gain K. Subtotals that
% are far pull it up (far 1) or down (-1) with the constant force 1.345/s
% instead. Exact information determines the cells and subtotals without
% variance: they cannot move and cannot move the table.
w = abs(y);
tol = 1e-10*max(w, 1e-4*max(w));
G = total_(parts, 'G');
VL = total_(parts, 'V');
VL(exact.cell,:) = 0;
missed = @(x) find(s == 0 & abs(b - L*x) > 1e-6*max(abs(b), L*w), 1);
near = ~exact.group & far == 0;
pull = ~exact.group & far ~= 0;
K = zeros(numel(y), numel(b));
if any(near)
    % Not pinv_(): this product keeps its digits if some subtotals almost
    % determine each other.
    V = root_(G(near,near) + diag(s1(near)), 1e-12);
    K(:,near) = (VL(:,near)*V)*V.';
end
% The forces of all subtotals in one vector: an empty selection from a single
% subtotal has no column and would empty the table.
force = zeros(size(b));
force(pull) = 1.345*far(pull)./s(pull);
x = y + VL*force;
x = x + K*(b - L*x);
wrong = missed(x);
if ~isempty(wrong)
    error('migras:bounds', ['Exact subtotal %d contradicts the totals or ' ...
          'the other exact subtotals.'], wrong);
end
if any(x < lo - tol | x > hi + tol)
    least = 1e-10*total_(parts, 'cell');
    least(exact.cell) = Inf;
    column = @(p) column_(p, parts, ~exact.cell) - K*VL(p,:).';
    x = limited_(x, lo, hi, tol, column, least);
    if ~isempty(missed(x)), no_table_(); end
end
x = min(max(x, lo), hi);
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

function [se, line, group] = standard_errors_(parts, L, K, s1, B, exact)
% Standard errors of cells, totals and subtotals after step 4. K: gain of
% the subtotals, s1: their variances in the last round. exact: what exact
% information determines, it has no error.
parts = sources_(parts, L);
se = left_('cell', @(x) x, parts, K, s1, exact);
line = left_('line', @(x) of_(B, x), parts, K, s1, exact);
group = left_('group', @(x) L*x, parts, K, s1, exact);
end

function v = left_(name, f, parts, K, s1, exact)
% Standard errors of the sums f of cells (cell, line or group).
k = f(K);
v = k.^2*s1;
for i = 1:numel(parts)
    p = parts{i};
    if isempty(K)
        v = v + p.(name);
    else
        v = v + clean_(p.(name) + sum(k.*(k*p.G - 2*f(p.V)), 2), p.size(f));
    end
end
if ~isempty(exact), v(exact.(name)) = 0; end
v = sqrt(v);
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
    % Rounding noise of the fit in cells that are zero there.
    Z = fit.x;
    Z(abs(Z) <= 1e-12*max(abs(Z(:)))) = 0;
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
notes = old.notes;
lo(fixed) = 0;
hi(fixed) = 0;
[lo, hi] = cell_limits_(y, lo, hi);
x = min(max(y, lo), hi);
off = abs(y - x)./max(max(w, 1e-4*max(w)), 1e-300);
[P, given, update] = covariance_(w, total, B);
K = zeros(B.cells, k);
s1 = s_sub.^2;
exact = [];
rounds = 0;
if k > 0 || any(off > 1e-10)
    om = w;
    if ~isempty(learned)
        om = phi*w;
    elseif any(s_sub > 0) || (any(s > 0) && (k > 0 || any(off > 1e-6)))
        error('migras:input', ['Subtotals with standard errors, and ' ...
              'subtotals or bounds together with uncertain totals, need ' ...
              'at least one earlier table in history: without it the size ' ...
              'of the update errors is unknown.']);
    end
    [x, K, s1, rounds, exact] = subtotals_(y, {update(om), given}, L, ...
        b_sub - L*offset, s_sub, lo, hi, o.reports);
end
% Cells at a limit, also those that the older table or the update put there.
held = find(w > 0 & (x <= lo + 1e-6*w | x >= hi - 1e-6*w));
if ~isempty(old.open)
    held = [find(old.open(:) & y == 0 & ~fixed); held];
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
    parts = {update(law(1)*w + law(2)*w.^2), given};
    if any(old.u(:) > 0)
        u = old.u(:);
        D = zeros(B.cells, 1);
        on = u > 0 & z ~= 0;
        D(on) = w(on)./abs(z(on));
        parts{3} = imputation_(w, P, D, u, ...
            learned.law(1)*learned.size*u + learned.law(2)*u.^2, B);
    end
    [se, line, group] = standard_errors_(parts, L, K, s1, B, exact);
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
