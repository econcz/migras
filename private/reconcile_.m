function f = reconcile_(o, ival, solver, hooked, seedfit, boundsof)
% iGRAS 2: older totals, uncertain new totals, subtotals, standard errors.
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
if isempty(o.b_row) || isempty(o.b_col)
    error('migras:input', 'b_row and b_col must not be empty.');
end
% The same values as in the first stage: 1 and 0 count, too.
if ~((islogical(o.update) || isnumeric(o.update)) && ...
        isscalar(o.update) && any(o.update == [0 1]))
    error('migras:input', 'Update must be true or false.');
end
r = numbers_(o.b_row, numel(o.b_row), 'b_row');
c = numbers_(o.b_col, numel(o.b_col), 'b_col');
B = struct('nr', numel(r), 'nc', numel(c), 'n', numel(r) + numel(c), ...
           'cells', numel(r)*numel(c));
s = [stated_(o.se_row, B.nr, 'se_row'); stated_(o.se_col, B.nc, 'se_col')];
if isempty(o.b_sub) ~= isempty(o.sub) || ...
        (isempty(o.b_sub) && ~isempty(o.se_sub))
    error('migras:input', 'Subtotals need b_sub (values) and sub (cells).');
end
k = numel(o.b_sub);
v = numbers_(o.b_sub, k, 'b_sub');
if any(abs(v) > 1e200)
    error('migras:input', 'b_sub must be between -1e+200 and 1e+200.');
end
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

function x = update_(x, r, c, tol, it, near)
% GRAS update of an earlier table. A line of one sign whose new total is
% zero becomes zero, the limit of the GRAS factor. Zero but for rounding is
% judged within the line: by its cells in x and by the known cells behind the
% new total (near: their sizes, added up by row and by column). A total of the
% other sign can only be rounding: there the largest total counts, too.
nr = numel(r);
total = [r; c];
top = max(abs(total));
lines = @(v) [sum(v, 2); sum(v, 1).'];
while true
    up = lines(x > 0) > 0;
    down = lines(x < 0) > 0;
    other = top*(total.*(up - down) <= 0);
    none = up ~= down & ...
           abs(total) <= 1e-12*max(max(near, lines(abs(x))), other);
    if ~any(none), break; end
    x(none(1:nr),:) = 0;
    x(:,none(nr+1:end)) = 0;
    total(none) = 0;
end
state = warning('off', 'migras:precision');
restore = onCleanup(@() warning(state)); %#ok<NASGU>
g = igras_balance(x, total(1:nr), total(nr+1:end), 'tolerance', tol, ...
                  'iterations', it);
x = g.x;
end

function v = even_(v, M, big)
% Takes the difference between the rows and the columns of each part (the
% columns of M) out of v, most of it from the large lines (big: their sizes).
v = v - big.*(M*((M.'*v)./(abs(M).'*big)));
end

function z = nonnegative_(q, u, sg, d, N, B, whole)
% min sum (z - q)^2 / (2u) subject to B(sg z) = d and z >= 0. The cells are
% z = max(y, 0) with y - q = u sg (m(i) + m(j)), one multiplier m per line, and
% the function of m to be minimized consists of quadratic pieces: Newton steps,
% each to the exact minimum along its direction, end after a few steps. Kept
% is y and not m, which can be larger by many orders. N: separate blocks of
% missing cells, see parts_(); in each of them the totals d of the rows and of
% the columns agree. The gap of a line is compared with its size: a small line
% must not be lost beside a large one. whole: size of the lines with their
% known cells; a line may miss 1e-6 of it, because its total or its known cells
% are rounded.
live = any(N, 2);
big = max(abs(d), of_(B, q));
limit = max(1e-8*max(big), 1e-6*whole);
unit = eye(B.n);
y = q;
terms = q;
best = q;
total = d;
least = Inf;
idle = 0;
for k = 1:500
    z = max(y, 0);
    sums = of_(B, z);
    % Parts of a block that are connected by free cells; a line without a free
    % cell is a part of its own.
    M = parts_(reshape(z > 0, B.nr, B.nc));
    M = [M, unit(:,live & ~any(M, 2))]; %#ok<AGROW>
    % Gaps of the lines, without the rounding noise in the sums of a block and
    % of a part. Free cells cannot close a gap between parts (apart).
    g = even_(of_(B, sg.*z) - total, N, big);
    e = M.'*g;
    apart = any(abs(e) > 1e-14*(abs(M).'*max(big, sums)));
    if ~apart, g = even_(g, M, big); end
    gap = abs(g)./max(big, 1e-4*sums);
    gap = max(gap(live));
    if gap < least
        best = z;
        least = gap;
        idle = 0;
    else
        idle = idle + 1;
    end
    if least <= 1e-15 || (idle >= 5 && least <= 1e-10), break; end
    % Newton step with the free cells, or the parts move against each other
    % until cells at zero open.
    use = (z > 0) ~= apart;
    G = gram_(B, u.*use);
    if apart
        p = -M*(pinv_(M.'*G*M, 1e-14)*e);
    else
        p = -pinv_(G, 1e-14)*g;
    end
    v = u.*sg.*back_(B, p);
    most = u.*back_(B, abs(p));
    v(abs(v) <= 1e-14*most) = 0;
    % The slope along p rises with the curvature sum(v.^2 ./ u) of the free
    % cells.
    on = v ~= 0;
    w = zeros(size(v));
    w(on) = v(on).^2 ./ u(on);
    start = -sum(w(use));
    if start == 0, break; end
    turn = find(on & ((y > 0) == (v < 0)));
    [at, order] = sort(-y(turn)./v(turn));
    turn = turn(order);
    at = [0; at]; %#ok<AGROW>
    opens = w(turn).*(v(turn) > 0);
    curve = sum(w(y > 0 & v > 0)) + cumsum([0; opens]) + ...
            flipud(cumsum([0; flipud(w(turn) - opens)]));
    slope = start + [0; cumsum(curve(1:end-1).*diff(at))];
    n = find(slope < 0, 1, 'last');
    if curve(n) > 0
        s = at(n) - slope(n)/curve(n);
    else
        % No cells with these signs have the totals: p proves it. If only
        % rounding is the cause, the smallest change of the totals helps.
        if p.'*d > abs(p).'*limit, break; end
        s = at(n);
        change = even_(big.*p, N, big);
        total = total + slope(n)*change/(change.'*p);
    end
    y = y + s*v;
    terms = max(max(terms, abs(y)), s*most);
end
if any(abs(of_(B, sg.*best) - d) > limit)
    error('migras:support', ['The missing cells cannot meet the totals ' ...
          'a_row and a_col with the signs of the last earlier table; ' ...
          'supply a cell that changed its sign.']);
end
% Rounding noise in cells that are zero: small beside both of their lines (with
% the known cells) and beside the start value of the cell or the values that it
% has passed through.
whole = max(whole, big);
lines = min(whole(1:B.nr), whole(B.nr+1:end).');
z = best;
z(z <= min(max(1e-10*terms, 1e-6*q), 1e-12*lines(:))) = 0;
end

function [A, u, miss] = complete_(A, miss, G, r, c, B)
% Missing cells of the older table A with totals r and c. G is the last
% earlier table, updated to these totals: it gives the signs and sizes.
a = [r; c];
top = max(abs(a));
least = 1e-9*sum(abs(G(:)));
sg = ones(size(G));
sg(G < 0) = -1;
% A cell that is zero in the earlier table starts from a small value.
whole = max(abs(sum(r)), 1e-9*sum(abs(r)));
if whole == 0, whole = 1; end
small = 1e-4*max(abs(r*c.')/whole, least);
q = abs(G);
q(G == 0) = small(G == 0);
A(miss) = 0;
while true
    % What the known cells leave of the totals. Zero but for rounding is
    % judged by the total and the known cells of the line.
    near = max(abs(a), of_(B, abs(A(:))));
    d = a - of_(B, A(:));
    d(abs(d) <= 1e-10*near) = 0;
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
% The totals may be rounded: a line without missing cells (full) may miss its
% total, and so the rests of a separate block of missing cells may disagree.
% Their difference is spread in proportion to them; no sign changes.
full = up + down == 0;
N = parts_(miss);
q(~miss) = 0;
u = max(q, least);
u(~miss) = 0;
gap = N.'*d;
rest = abs(N).'*abs(d);
most = max(abs(d), of_(B, q(:)));
most = max([0; most(~full)]);
if any(full & abs(d) > 1e-6*top) || ...
        any(abs(gap) > max(min(1e-6*top, 1e-2*rest), 1e-8*most))
    error('migras:input', ['a_row and a_col disagree with the known ' ...
          'cells of ival.']);
end
if any(miss(:))
    rest(rest == 0) = 1;
    d = d - abs(d).*(N*(gap./rest));
    d(full) = 0;
    z = nonnegative_(q(:), u(:), sg(:), d, N, B, near);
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
% relative to the mean size, and leverages. A cell that fills its row and its
% column almost alone follows from their totals (leverage 1 but for
% rounding): it says nothing about the errors.
w = abs(g(:));
m = mean(w(w > 0));
h = w.*quad_(B, pinv_(gram_(B, w), 1e-10));
e = g(:) - x(:);
e(abs(e) <= 1e-12*w) = 0;
d = [e/m, w/m, h];
d = d(w > 0 & ~skip(:) & h < 1 - 1e-8,:);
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
% Size of the errors, NaN if no cell of the older table is known. Then the
% latest update of an earlier table tells it.
share = @(g, x) sum((x - g).^2)/sum(abs(g));
phi = 0;
if any(G(:)), phi = share(G(known), A(known)); end
errors = update_errors_(G, A, miss, B);
updates = double(~isempty(errors));
for k = [n-1, n-2]
    if k < 2, break; end
    x = tables{k};
    try
        g = update_(tables{k-1}, sum(x, 2), sum(x, 1).', tol, it, ...
                    of_(B, abs(x(:))));
    catch err
        if ~strncmp(err.identifier, 'migras:', 7), rethrow(err); end
        notes{end+1} = sprintf(['earlier table %d could not be updated ' ...
            'to the next one and was left out'], k - 1); %#ok<AGROW>
        continue
    end
    if isnan(phi), phi = share(g(g ~= 0), x(g ~= 0)); end
    e = update_errors_(g, x, false(size(x)), B);
    errors = [errors; e]; %#ok<AGROW>
    updates = updates + double(~isempty(e));
end
% Errors below 0.01% of a mean cell: a smaller phi would make step 4 almost
% singular, so that rounding decides.
if isnan(phi)
    notes = [{['no known older cell and no earlier update tells the size ' ...
               'of the update errors: phi is unknown']}, notes];
elseif phi < 1e-8*top
    phi = 1e-8*top;
    word = 'the last earlier table predicts the older table';
    if ~any(known(:)), word = 'an earlier table predicts the next one'; end
    notes = [{[word ' without error: phi was set to its lower limit']}, notes];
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

function out = totals_(z, b, s, tau2, phi, conflict, tol, B, near)
% Estimate of the totals as gain*b. z: older table without its fixed cells;
% b, s: new totals and standard errors, net of fixed cells; near: sizes of the
% totals with fixed cells. S: variances of the totals; grow*grow.' is the
% covariance of their growth; rest: share of the prior estimate, I - gain
% before the gaps of the totals are closed.
nr = B.nr;
n = B.n;
side = [ones(nr, 1); 2*ones(n - nr, 1)];
N = parts_(reshape(z ~= 0, nr, B.nc));
notes = {};
none = ~any(N, 2);
for k = find(none & abs(b) > max(tol*near, 1e-14*max(abs(b)))).'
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
out = struct('estimate', b, 'gain', eye(n), 'rest', zeros(n), 'S', S, ...
             'grow', zeros(n), 'g', NaN, 'factor', 1, 'notes', {notes});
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
% A difference that is only rounding says nothing about the errors.
gap = sums(1) - sums(2);
if abs(gap) <= 1e-14*sum(abs(b)), gap = 0; end
ratio = gap^2/sum(S);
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
% x/x and not x*(1/x): what exact totals determine has exactly no share.
even = eye(n) - (S.*N./v.')*N.';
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
    C = out.grow*out.grow.' + phi*H;
    Q = pinv_(C + S, 1e-13);
    q = Q*m;
    out.g = (q.'*(even*b))/(q.'*m);
    % Estimate: g*m + C*M*b or, the same in exact arithmetic, b - S*M*b. A
    % line takes the form with the smaller variance: with a stated error that
    % is larger by many orders (an unknown total) the other one has no digits.
    share = q/(q.'*m);
    M = Q - q*share.';
    gain = m*share.' + C*M;
    rest = eye(n) - gain;
    own = diag(S) <= diag(C);
    direct = S*M;
    rest(own,:) = direct(own,:);
    direct = eye(n) - rest;
    gain(own,:) = direct(own,:);
    out.gain = gain*even;
    out.rest = rest;
end
out.estimate = even*(out.gain*b);
% Zero but for rounding is judged by the terms of this total: others may be
% larger by many orders.
none = s > 0 & ...
       abs(out.estimate) <= 1e-14*(abs(even)*(abs(out.gain)*abs(b)));
lost = find(none & abs(b) > max(s, 1e-10*of_(B, abs(z))), 1);
if ~isempty(lost)
    error('migras:input', ['The total of %s is lost in the rounding of ' ...
          'much larger totals: state a smaller standard error for it.'], ...
          line_(lost, nr));
end
out.estimate(none) = 0;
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

function [P, given, update, errors] = covariance_(w, total, B)
% given: source of the new totals, update(om): source of the update, P: the
% generalized inverse that both need, errors(om, miss): both as independent
% errors.
P = pinv_(gram_(B, w), 1e-10);
% Entries between different parts of the table are zero by construction.
N = parts_(reshape(w > 0, B.nr, B.nc));
if size(N, 2) > 1, P(N*N.' == 0) = 0; end
gain = total.gain;
J = P*gain;
rest = total.rest;
grow = trim_(rest*total.grow, abs(rest)*abs(total.grow), 1e-10);
of = (gain.*total.S.')*gain.' + grow*grow.';
R = P*of*P;
top = w.^2 .* size_(P, diag(diag(of)), B);
given = struct('cell', clean_(w.^2 .* quad_(B, R), top), ...
               'line', diag(of), ...
               'times', @(x) w.*back_(B, R*of_(B, w.*x)), ...
               'size', @(f) f(sqrt(top)).^2);
update = @(om) updated_(om, w, J, rest, B);
errors = @(om, miss) errors_(om, miss, w, P, ...
                             [gain.*sqrt(total.S).', grow], rest, B, N);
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

function e = errors_(om, miss, w, P, H, rest, B, N)
% The same errors as sums of independent ones of variance 1: u of the update,
% t of the totals (H: what the totals have of them). into(x): the sums x of
% cells as x + B'm, one column [x; m] each, where x is 0 in the cells of the
% tree; of(a): what these sums have of [u; t]; size: size of the errors that
% an entry of a brings; free: cells that can move; out(z): change of the cells
% by z = [u; t]. noise(a, big): rounding of the values of these sums, whose
% terms have the size big. What the table misses of its totals (miss) belongs
% to it, because sums that the totals tie together differ by that much without
% reason.
root = sqrt(om);
% The totals of a part depend on each other: its least precise line follows
% from the others, so that small errors stay apart.
line = sum(H.^2, 2) + sum((rest*gram_(B, om)).*rest, 2);
[~, last] = max(line.*(N ~= 0) - (N == 0), [], 1);
side = N(sub2ind(size(N), last, 1:numel(last))).';
tree = tree_(w, last, B);
e = struct('number', B.cells + size(H, 2), 'size', [root; sqrt(line)], ...
           'free', w > 0, ...
           'into', @(x) errors_into_(x, w > 0, tree, B), ...
           'of', @(a) errors_of_(a, root, w, P, H, rest, N, last, side, B), ...
           'noise', @(a, big) 1e-13*big + abs(a(B.cells+1:end,:)).'*miss, ...
           'out', @(z) errors_out_(z, root, w, P, H, rest, N, last, side, B));
% Not those that exact totals determine
alone = reshape(find(e.free & 1 - w.*quad_(B, P) <= 1e-8), 1, []);
of = e.of(e.into(double((1:B.cells).' == alone)));
e.free(alone) = any(of, 1);
end

function a = errors_into_(x, live, tree, B)
m = zeros(B.n, size(x, 2));
for k = 1:size(tree, 1)
    m(tree(k,1),:) = x(tree(k,3),:) - m(tree(k,2),:);
end
a = [(x - back_(B, m)).*live; m];
end

function e = errors_of_(a, root, w, P, H, rest, N, last, side, B)
x = a(1:B.cells,:);
m = P*of_(B, w.*x);
m = m + P*of_(B, w.*(x - back_(B, m)));
x = x - back_(B, m);
m = a(B.cells+1:end,:) + m - N*(side.*m(last,:));
e = [root.*(x + back_(B, rest.'*m)); H.'*m];
end

function z = errors_out_(e, root, w, P, H, rest, N, last, side, B)
z = root.*e(1:B.cells,:);
sums = of_(B, z);
more = rest*sums + H*e(B.cells+1:end,:);
more(last,:) = more(last,:) - side.*(N.'*more);
for twice = 1:2
    z = z + w.*back_(B, P*(more - sums));
    sums = of_(B, z);
end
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

% ---- Step 4: subtotals and limits of the cells --------------------------
% Step 4 changes the table by conditions: its subtotals, whose own errors have
% the standard deviations s, and cells that are held at a limit (s = 0).
% Conditions can depend on each other but for errors that are smaller by many
% orders, such as those of precise subtotals and totals. These errors decide
% then, and must not be lost in the rounding of the larger ones. Which
% conditions depend on each other is therefore found with the sums of cells
% themselves: they consist of whole numbers, so that zero is easy to see.
% Every sum is written as x + B'm: m is the part that the totals determine.

function tree = tree_(w, roots, B)
% Tree of the largest cells of every connected part of the table, from the
% lines roots. Every row [line, start, cell] joins one more line to the line
% start by a cell.
w = reshape(w, B.nr, B.nc);
tree = zeros(0, 3);
most = zeros(B.n, 1);
near = zeros(B.n, 1);
inside = false(B.n, 1);
for first = reshape(roots, 1, [])
    line = first;
    while true
        inside(line) = true;
        v = zeros(B.n, 1);
        if line <= B.nr
            v(B.nr+1:end) = w(line,:);
        else
            v(1:B.nr) = w(:,line-B.nr);
        end
        near(v > most) = line;
        most = max(most, v);
        most(inside) = 0;
        [top, line] = max(most);
        if top == 0, break; end
        i = min(line, near(line));
        j = max(line, near(line)) - B.nr;
        tree(end+1,:) = [line, near(line), i + (j - 1)*B.nr]; %#ok<AGROW>
    end
end
end

function x = trim_(x, big, tol)
% x without the entries that are only rounding noise of their terms (big).
x(abs(x) <= tol*big) = 0;
end

function W = settle_(a, s, errors)
% Independent combinations Y of the conditions a (one column [x; m] each); the
% first ones have the own errors s. The combinations are uncorrelated errors
% of variance 1, with the coefficients Q on the independent errors of the
% table and on the own ones. So Y*Y.' is the inverse of the covariance matrix
% of the conditions. First elimination from the largest error down (steps S
% with the largest error in row): it keeps apart what differs by many orders.
% Then the combinations are made orthogonal from the smallest up.
[n, k] = size(a);
own = n+1:n+numel(s);
of = @(x) [errors.of(x(1:n,:)); s.*x(own,:)];
big = [errors.size; s; zeros(k - numel(s), 1)];
whole = [a; eye(k)];
A = whole;
S = zeros(n + k, 0);
row = zeros(0, 1);
while ~isempty(A)
    [top, i] = max(abs(A).*big, [], 1);
    [top, j] = max(top);
    if top == 0, break; end
    i = i(j);
    v = A(:,j);
    S = [S, v]; %#ok<AGROW>
    row = [row; i]; %#ok<AGROW>
    A(:,j) = [];
    f = A(i,:)/v(i);
    A = trim_(A - v*f, abs(A) + abs(v)*abs(f), 1e-10);
    A(i,:) = 0;
end
E = of(S);
Q = zeros(size(E, 1), 0);
Y = zeros(k, 0);
for j = numel(row):-1:1
    q = E(:,j);
    y = S(n+1:end,j);
    for twice = 1:2
        g = Q.'*q;
        q = q - Q*g;
        y = y - Y*g;
    end
    unit = sqrt(sum(q.^2));
    Q = [Q, q/unit]; %#ok<AGROW>
    Y = [Y, y/unit]; %#ok<AGROW>
end
if ~isempty(A)
    % Exact conditions that depend on each other: contradictions are only
    % rounding and are averaged.
    d = sqrt(sum(of(whole).^2, 1)).';
    D = A(n+1:end,:);
    % The projection removes every multiple of a column of D. Take out
    % large multiples first, so that a small exact sum keeps its digits.
    for j = 1:size(D, 2)
        [~, i] = max(abs(D(:,j)).*d);
        v = D(:,j)/D(i,j);
        Z = Y - v*Y(i,:);
        take = max(abs(Z).*d, [], 1) < .5*max(abs(Y).*d, [], 1);
        Y(:,take) = Z(:,take);
        D(:,j+1:end) = D(:,j+1:end) - v*D(i,j+1:end);
    end
    % As for Q above, start at the last column and orthogonalize twice.
    O = zeros(k, 0);
    for j = size(D, 2):-1:1
        q = D(:,j).*d;
        for twice = 1:2
            q = q - O*(O.'*q);
        end
        O = [O, q/sqrt(sum(q.^2))]; %#ok<AGROW>
    end
    Y = Y - (O*(O.'*(Y.*d)))./d;
end
W = struct('of', of, 'size', big, 'S', S, 'row', row, 'Q', Q, 'Y', Y);
end

function r = pulled_(W, a, force)
% Forces of 1 that pull at the sums a of cells: change e of the errors, and
% what the conditions lose of their own forces (share). First what the
% conditions leave of the sums (a), then the conditions give way by their own
% errors. With force, the sums are added up in between, the largest force first:
% forces that hold each other must leave nothing, because the forces of precise
% subtotals are so large that their rounding alone would move the table. each:
% share of every single force.
A = [a; zeros(size(W.Y, 1), size(a, 2))];
R = W.S(W.row,:);
f = A(W.row,:);
for j = 1:numel(W.row)
    f(j,:) = f(j,:)/R(j,j);
    on = j+1:numel(W.row);
    part = R(on,j)*f(j,:);
    f(on,:) = trim_(f(on,:) - part, abs(f(on,:)) + abs(part), 1e-10);
end
A = trim_(A - W.S*f, abs(A) + abs(W.S)*abs(f), 1e-10);
A(W.row,:) = 0;
r = given_(W, A, size(a, 1));
if nargin < 3, return; end
each = r.share.*force(:).';
sums = zeros(size(A, 1), 1);
[~, order] = sort(-abs(force(:)));
for j = order.'
    v = A(:,j)*force(j);
    sums = trim_(sums + v, abs(sums) + abs(v), 1e-12);
end
r = given_(W, sums, size(a, 1));
r = struct('e', r.e, 'each', each);
end

function r = given_(W, A, n)
% The conditions give way by their own errors. A: what they leave of the sums,
% whose first n rows are those of the cells and totals.
E = W.of(A);
g = W.Q.'*E;
loss = A(n+1:end,:);
share = trim_(W.Y*g - loss, abs(W.Y)*abs(g) + abs(loss), 1e-12);
r = struct('a', A, 'e', E - W.Q*g, 'share', share);
end

function s = total_(v)
% Sums of the rows of v, the largest numbers first: numbers that cancel leave
% nothing, so that the small ones after them count.
n = size(v, 1);
s = zeros(n, 1);
[~, at] = sort(-abs(v), 2);
for j = 1:size(v, 2)
    x = v((1:n).' + (at(:,j) - 1)*n);
    s = trim_(s + x, abs(s) + abs(x), 1e-12);
end
end

function W = add_(W, r)
% W with one more condition, for which r is the result of pulled_().
unit = sqrt(sum(r.e.^2));
[~, i] = max(abs(r.a).*W.size);
W.row = [W.row; i];
W.size = [W.size; 0];
W.S = [W.S, r.a; zeros(1, size(W.S, 2)), 1];
W.Q = [W.Q, r.e/unit];
W.Y = [W.Y, -r.share/unit; zeros(1, size(W.Y, 2)), 1/unit];
end

function [x, K, s1, rounds, exact, worst] = subtotals_(y, lines, errors, ...
                                    L, b, s, lo, hi, reports, tol, slack, big)
% Move the balanced table y to the subtotals b (standard errors s, cells L)
% and into its limits. lines: variances of the totals, errors: errors of the
% table as independent ones. A limit that is missed by at most tol counts as
% met; a cell that exact information determines may miss it by slack. big: size
% of the values in the gaps of the subtotals. A gap that is only their rounding
% is none, however precise the subtotals are. Returns also the gain K of the
% subtotals, their variances s1, the number of rounds, what exact information
% determines (exact), and the number of the subtotal that fits least (worst, 0
% if the table and the subtotals agree within their errors).
w = abs(y);
A = errors.into(L.');
q = struct('y', y, 'w', w, 'errors', errors, 'L', L, 'b', b, 's', s, ...
           'lo', lo, 'hi', hi, 'tol', tol, 'slack', slack, 'A', A, ...
           'gap', b - L*y, 'noise', errors.noise(A, big), ...
           'most', max(abs(b), L*w));
% Subtotals and cells without errors are determined by exact information: they
% cannot move the table and cannot move.
g = sum(errors.of(A).^2, 1).';
q.use = g > 0;
q.absurd = s > 0 & q.use & abs(q.gap).*g./(g + s.^2) > 1e6*max(w);
% Y*Y.' is the inverse of the covariance matrix of the gaps. Do the subtotals
% fit the table? The squares of their m independent combinations have the sum
% Q, with the mean m. fit: gap of a subtotal, given all others, in standard
% errors.
near = reshape(find(q.use), [], 1);
W = settle_(A(:,near), s(near), errors);
Y = W.Y;
own = sqrt(sum(Y.^2, 2));
part = trim_(Y.'*q.gap(near), abs(Y).'*q.noise(near), 1);
alone = s > 0 & ~q.use;
fit = trim_(q.gap, q.noise, 1)./s;
fit(~alone) = 0;
Q = sum(part.^2) + sum(fit.^2);
m = size(Y, 2) + sum(alone);
% Divide first: the product with a very precise Y could be too large.
fit(near) = (Y./max(own, 1e-300))*part;
worst = 0;
if Q > 3.84*m
    fit = abs(fit);
    worst = find(fit >= max(fit) - 1e-9*max(fit), 1);
end
q.limit = repmat(1.345, size(b));
if strcmp(reports, 'bounded')
    % The pull of a subtotal is at most that of a gap of 1.96 standard errors.
    q.limit(near) = min(1.345, 1.96*s(near).*own);
    q.limit(s == 0) = 1.345;
end
% A subtotal that would move the table absurdly far starts as a far one.
far = zeros(size(b));
if ~strcmp(reports, 'gls'), far = sign(q.gap).*q.absurd; end
if any(far)
    now = solution_(q, s, far);
else
    now = solution_(q, s, far, W);
end
rounds = 1;
if ~strcmp(reports, 'gls') && any(s > 0)
    % A subtotal further than limit standard errors from the table is far. The
    % right ones are found by exchange: all wrong ones at once as long as their
    % number falls (with three more tries), otherwise only the last one, which
    % always ends. At the edge a subtotal counts as far first. A miss that is
    % only rounding does not count.
    edge = q.limit.*s;
    enter = edge*(1 - 1e-9);
    fewest = Inf;
    tries = 0;
    seen = zeros(0, numel(b));
    while true
        r = now.r;
        wrong = find((far == 0 & s > 0 & now.free > max(enter, q.noise)) | ...
                     (far ~= 0 & far.*r < max(edge, q.noise)*(1 - 1e-9)));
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
            % A state can only come again if rounding decides at the edge: then
            % the table is the same on both sides of it.
            if any(all(seen == far.', 2))
                edge(wrong) = 2*edge(wrong) + q.noise(wrong);
            end
            seen = [seen; far.']; %#ok<AGROW>
        end
        back = wrong(far(wrong) ~= 0);
        far(wrong) = sign(r(wrong));
        far(back) = 0;
        enter(back) = edge(back)*(1 + 1e-9) + q.noise(back);
        now = solution_(q, s, far);
        rounds = rounds + 1;
    end
    if any(far)
        % Their variances give the same table and the standard errors.
        now = solution_(q, sqrt(max(s.^2, ...
                                    abs(far).*s.*abs(r)./q.limit)), 0*far);
    end
end
x = now.x;
s1 = now.s1;
K = zeros(numel(y), numel(b));
if ~isempty(now.near), K(:,now.near) = change_(now.W.Q, errors)*now.W.Y.'; end
exact = struct('cell', ~errors.free, 'line', lines == 0, ...
               'group', ~q.use | s == 0);
end

function out = solution_(q, v, far, W)
% Table for subtotals with the standard errors v. Those that are far pull it
% up (far 1) or down (-1) with the constant force limit/s instead. The limits
% follow by the dual active-set method of Goldfarb and Idnani (1983): the cell
% that misses its limit most is pulled there; a cell at a limit that loses its
% force on the way is let go. W: settle_() of the near subtotals, if it is
% known already.
near = reshape(find(q.use & far == 0), [], 1);
pulls = reshape(find(q.use & far ~= 0), [], 1);
n = numel(near);
q.far = far;
q.near = near;
q.v = v(near);
q.pulls = pulls;
q.f = far(pulls).*q.limit(pulls)./q.s(pulls);
% Cells that are held at a limit: numbers, side of the limit (1 for the lower
% one), forces nu, sums (cells)
c = struct('held', zeros(0, 1), 'side', zeros(0, 1), 'nu', zeros(0, 1), ...
           'cells', zeros(size(q.A, 1), 0));
if nargin < 4, W = settled_(q, c); end
z = state_(q, c, W);
out = struct('near', near, 'W', W, 's1', v.^2);
% Whether exact information contradicts itself does not depend on the pulls,
% which can move the table very far before they are settled.
judge = isempty(pulls);
lost = missed_(q, z.x);
if judge && ~isempty(lost)
    fail_(q, sprintf(['Exact subtotal %d contradicts the totals or the ' ...
                      'other exact subtotals.'], lost));
end
none = 'No table meets the exact totals, exact subtotals and bounds.';
x = z.x;
% On the way table, forces and W are changed step by step (sure false).
% Nothing is concluded from them before they are calculated anew.
sure = true;
tol = q.tol;
steps = 20*numel(q.y) + 100;
while true
    if any(~isfinite(x)), fail_(q, none); end
    over = max(q.lo - x, x - q.hi) - tol;
    over(c.held) = -Inf;
    wide = max(abs(x)) > 1e4*max(q.w);
    [worst, p] = max(over);
    stuck = false;
    if worst > 0
        steps = steps - 1;
        if steps == 0, fail_(q, none); end
        up = 1;
        if q.lo(p) <= x(p), up = -1; end
        own = 0;
        cell = q.errors.into(double((1:numel(q.y)).' == p));
        r = pulled_(W, cell);
        % If the held cells determine this one, use their limits directly.
        % Two large pulls can otherwise exchange the same limits.
        if sure && wide && n == 0 && ~isempty(c.held) && all(r.e == 0)
            at = q.y(p) + r.share.'*(ends_(q, c) - q.y(c.held));
            if isfinite(at) && max(q.lo(p) - at, at - q.hi(p)) <= tol(p)
                x(p) = at;
                continue
            end
        end
        while true
            way = up*change_(r.e, q.errors);
            loss = up*c.side.*r.share(n+1:end);
            full = Inf;
            if up*way(p) > 0
                full = max(q.lo(p) - x(p), x(p) - q.hi(p))/(up*way(p));
            end
            back = Inf(numel(c.held), 1);
            back(loss > 0) = c.nu(loss > 0)./loss(loss > 0);
            [part, j] = min([back; Inf]);
            step = min(full, part);
            stuck = step == Inf;
            if stuck, break; end
            if full < Inf, x = x + step*way; end
            c.nu = c.nu - step*loss;
            own = own + step;
            if step == full, break; end
            c = leave_(c, j);
            W = settled_(q, c);
            sure = false;
            r = pulled_(W, cell);
        end
        if ~stuck
            W = add_(W, r);
            c.held = [c.held; p];
            c.side = [c.side; up];
            c.nu = [c.nu; own];
            c.cells = [c.cells, cell];
            sure = false;
            % Cells that come back from very far away have lost their digits.
            if ~wide, continue; end
        end
    end
    if ~sure
        [z, c] = again_(q, c, tol);
        W = z.W;
        x = z.x;
        sure = true;
    elseif stuck
        % Exact information determines this cell: it can only miss its limit by
        % rounding.
        if judge && worst > q.slack(p), fail_(q, none); end
        tol(p) = Inf;
    else
        break
    end
end
x = min(max(x, q.lo), q.hi);
x(c.held) = ends_(q, c);
if judge && ~isempty(missed_(q, x)), fail_(q, none); end
out.x = x;
% A precise subtotal is missed by less than the rounding of its value.
on = (1:n).';
out.r = q.b - q.L*x;
out.r(near) = v(near).^2 .* z.force(on);
% What the near ones would miss if they pulled with the constant force: what is
% left of their force beside it decides, also if they hold a far one with the
% same large force.
out.free = abs(out.r);
if n
    most = q.limit(near)./q.s(near);
    most(q.s(near) == 0) = 0;
    rest = total_([-most, sign(z.force(on)).*z.parts(on,:)]);
    out.free(near) = q.limit(near).*q.s(near) + rest./sum(z.W.Y(on,:).^2, 2);
end
end

function W = settled_(q, c)
W = settle_([q.A(:,q.near), c.cells], q.v, q.errors);
end

function z = state_(q, c, W)
% Table and forces from all conditions; parts: forces that hold the gaps, and
% what every far subtotal adds to them.
at = ends_(q, c);
rough = [q.noise(q.near); q.errors.noise(c.cells, abs(at) + q.w(c.held))];
h = trim_(W.Y.'*[q.gap(q.near); at - q.y(c.held)], abs(W.Y).'*rough, 1);
e = W.Q*h;
parts = W.Y*h;
if ~isempty(q.pulls)
    r = pulled_(W, q.A(:,q.pulls), q.f);
    e = e + r.e;
    parts = [parts, -r.each];
end
z = struct('W', W, 'x', q.y + change_(e, q.errors), 'force', total_(parts), ...
           'parts', parts);
end

function [z, c] = again_(q, c, tol)
% Table and forces are calculated anew. A cell that is pulled away from its
% limit is let go.
while true
    z = state_(q, c, settled_(q, c));
    on = numel(q.near) + (1:numel(c.held)).';
    c.nu = c.side.*z.force(on);
    off = -c.nu./sum(z.W.Y(on,:).^2, 2) - tol(c.held);
    if ~any(off > 0), break; end
    [~, j] = max(off);
    c = leave_(c, j);
end
c.nu = max(c.nu, 0);
end

function c = leave_(c, j)
c.held(j,:) = [];
c.side(j,:) = [];
c.nu(j,:) = [];
c.cells(:,j) = [];
end

function at = ends_(q, c)
at = q.hi(c.held);
at(c.side > 0) = q.lo(c.held(c.side > 0));
end

function z = change_(e, errors)
% Change of the cells by the errors e of the table; the rest of e belongs to
% the conditions.
z = errors.out(e(1:errors.number,:)).*errors.free;
end

function k = missed_(q, x)
k = find(q.s == 0 & abs(q.b - q.L*x) > 1e-6*q.most, 1);
end

function fail_(q, text)
% A near subtotal that would move the table absurdly far leaves no digits for
% all the others.
p = find(q.absurd & q.far == 0, 1);
if ~isempty(p)
    error('migras:input', ['Subtotal %d is too far from the table to be ' ...
          'used: check its value and its unit.'], p);
end
error('migras:bounds', '%s', text);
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
% Standard errors of cells, totals and subtotals after step 4. parts: result of
% sources_(), K: gain of the subtotals, s1: their variances in the last round.
% exact: what exact information determines, it has no error.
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

% ---- Doubtful subtotals --------------------------------------------------

function K = effect_(Q, Y, errors)
% A wrong figure can multiply the rounding error of terms that cancel.
e = change_(Q, errors);
K = trim_(e*Y.', abs(e)*abs(Y).', 1e-12);
end

function q = doubtful_(y, errors, L, b, s, share, parts, big, within)
% Which figure is wrong where a subtotal and the table disagree? The subtotals
% b (standard errors s, cells L, size of the values big) and the balanced table
% y with its errors (as independent ones). share: prior probabilities, parts:
% result of sources_(), within: moves a table into the limits of the cells,
% given the standard errors of the subtotals. Returns the probabilities that a
% report (p_report) or the value of the table (p_table) is wrong, whether they
% are only approximate (near), the mean x of all patterns (see doubt_()), and
% what doubt_errors_() needs.
k = numel(b);
A = errors.into(L.');
use = sum(errors.of(A).^2, 1).' > 0;
gap = b - L*y;
p = find(s > 0 & abs(gap) > 1e100, 1);
if ~isempty(p)
    error('migras:input', ['Doubt: subtotal %d is too far from the table, ' ...
          'check its value and its unit.'], p);
end
noise = errors.noise(A, big);
sure = reshape(find(use & s == 0), [], 1);
open = reshape(find(use & s > 0), [], 1);
% What the exact subtotals leave of the others: errors E, variances g, gaps d
W = settle_(A(:,sure), s(sure), errors);
r = pulled_(W, A(:,open));
E = r.e(1:errors.number,:);
g = sum(E.^2, 1).';
pull = effect_(W.Q, W.Y, errors);
d = gap - L*(pull*gap(sure));
d = d(open);
p = find(g > 0 & max(abs(d), s(open)).^3 > 1e300*g, 1);
if ~isempty(p)
    if abs(d(p)) >= s(open(p))
        error('migras:input', ['Doubt: subtotal %d is too far from the ' ...
              'table, check its value and its unit.'], open(p));
    end
    error('migras:input', ['Doubt: the standard error of subtotal %d ' ...
          'is too large for the table, check its value and its unit.'], ...
          open(p));
end
% A sum that exact information determines says nothing about the others.
on = open(g > 0);
both = [sure; on];
% Smaller standard errors of the reports would only cost digits: the logs of the
% weights grow with (d/f)^2, and what the other subtotals add to them has to
% stay visible.
f = s;
f(open) = max(max(s(open), 1e-6*sqrt(g)), 1e-6*abs(d).*(g > 0));
settled = @(f) combined_(A, f, both, gap, noise, errors);
[Y, h, Q] = settled(f);
K = effect_(Q, Y, errors);
q = struct('p_report', zeros(k, 1), 'p_table', zeros(k, 1), 'near', false, ...
           'x', y, 'K', K, 'T', zeros(0, k), 'row', zeros(0, 1), ...
           'coef', zeros(0, 1), 'A', {cell(1, numel(parts) + 1)});
if share(1) > 0
    % A sum that exact information determines: only its reports can be wrong.
    known = s > 0 & ~use;
    known(open(g == 0)) = true;
    z = trim_(gap, noise, 1);
    rest = noise + abs(L)*(abs(pull)*noise(sure));
    z(open) = trim_(d, rest(open), 1);
    z = z(known)./s(known);
    l = log(share(1)/(1 - share(1))) - log(10) + .495*z.^2;
    q.p_report(known) = 1./(1 + exp(-l));
end
v = s;
shift = zeros(k, 1);
if ~isempty(on)
    S = cell(1, numel(parts) + 1);
    for i = 1:numel(parts), S{i} = parts{i}.G; end
    S{end} = diag(s.^2);
    E = E(:,g > 0);
    G = trim_(E.'*E, abs(E).'*abs(E), 1e-12);
    m = doubt_(G, f, Y, on, h, share, d(g > 0), s, S, settled);
    if m.reports, q.p_report(on) = m.p(1:m.reports); end
    if m.tables, q.p_table(on) = m.p(m.reports + m.sum); end
    q.near = m.near;
    q.T = m.T;
    q.row = on(m.at);
    q.coef = m.coef;
    q.A = m.A;
    for j = 1:numel(q.row)
        shift(q.row(j)) = shift(q.row(j)) + q.coef(j)*m.a(j);
    end
    v(on) = 1./sqrt((1 - q.p_report(on))./f(on).^2 + ...
                    q.p_report(on)./(f(on).^2 + m.more.^2));
end
q.x = within(y + K*(gap + shift), v);
end

function [Y, h, Q] = combined_(A, f, both, gap, noise, errors)
% Independent combinations h = Y'gap of the gaps for the standard errors f.
W = settle_(A(:,both), f(both), errors);
Y = zeros(numel(f), size(W.Y, 2));
Y(both,:) = W.Y;
h = trim_(Y.'*gap, abs(Y).'*noise, 1);
Q = W.Q;
end

function z = within_(x, s, y, L, lo, hi, small, step4)
% A table that fits the subtotals with the standard errors s: the cells of x
% beyond a limit are moved there, the others follow as in step 4. A table very
% far away leaves no digits for the totals. But if x moves away from y in one
% direction, its result moves along a straight line in the end, and two points
% of this line are enough.
if any(~isfinite(x))
    % max and min would pass over a cell that is not a number.
    error('migras:numeric', 'Nonfinite cell or lost free-cell sign.');
end
top = max(abs(y));
far = max(abs(x - y));
if far <= 2e4*top
    z = moved_(x, s, L, lo, hi, small, step4);
    return
end
far = far/(1e4*top);
one = moved_(y + (x - y)/far, s, L, lo, hi, small, step4);
two = moved_(y + 2*(x - y)/far, s, L, lo, hi, small, step4);
big = 2e4*abs(y) + abs(x - y)/far + abs(one) + abs(two);
z = min(max(one + (far - 1)*trim_(two - one, big, 1e-10), lo), hi);
end

function x = moved_(x, s, L, lo, hi, small, step4)
if any(max(lo - x, x - hi) > small), x = step4(x, L*x, s, 'gls'); end
x = min(max(x, lo), hi);
end

function [se, line, group] = doubt_errors_(parts, L, q, s, x, w, B, exact)
% Standard errors with doubt: variance of the mean of all patterns (sources of
% the errors, errors of the subtotals and of wrong figures, differences between
% the patterns) and the square of its distance from the final table x. q:
% result of doubtful_(); the other arguments as in standard_errors_().
se = spread_('cell', @(x) x, parts, q, s, x, w, exact);
line = spread_('line', @(x) of_(B, x), parts, q, s, x, w, exact);
group = spread_('group', @(x) L*x, parts, q, s, x, w, exact);
end

function v = spread_(name, f, parts, q, s, x, w, exact)
% These standard errors for the sums f of cells (cell, line or group).
k = trim_(f(q.K), f(abs(q.K)), 1e-12);
t = k(:,q.row).*q.coef.';
center = k + t*q.T;
% Variance that errors of the gaps with the covariance matrix N bring
brought = @(N, A) sum((k*N).*k, 2) + 2*sum(((k*N)*q.T.').*t, 2) + ...
                  sum((t*A).*t, 2);
v = max(brought(diag(s.^2), q.A{end}), 0);
for i = 1:numel(parts)
    p = parts{i};
    v = v + clean_(p.(name) + brought(p.G, q.A{i}) - ...
                   2*sum(center.*f(p.V), 2), p.size(f));
end
d = f(q.x - x);
d(abs(d) <= 1e-12*f(w) + 1e-14*f(abs(q.x - x))) = 0;
v = v + d.^2;
v(exact.(name)) = 0;
v = sqrt(v);
end

% ---- Inputs, order of the steps and result ------------------------------

function v = numbers_(x, n, name)
right = isnumeric(x) && isreal(x);
% In a matrix with several rows and columns the order would decide.
if right && sum(size(x) > 1) > 1
    error('migras:input', '%s must be a vector, not a matrix.', name);
end
if ~(right && numel(x) == n && all(isfinite(x(:))))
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
% Their squares have to be numbers.
if any(v > 0 & (v < 1e-100 | v > 1e100))
    error('migras:input', '%s must be 0 or between 1e-100 and 1e+100.', name);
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
if ~ischar(zero) && ...
        ~((islogical(o.zero_diagonal) || isnumeric(o.zero_diagonal)) && ...
          isscalar(o.zero_diagonal) && any(o.zero_diagonal == [0 1]))
    error('migras:input', 'zero_diagonal must be true, false or ''exact''.');
end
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
    Z = denoised_(fit.x, prior);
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
        known = prior;
        known(miss) = 0;
        try
            G = update_(tables{end}, r, c, tol, it, of_(B, abs(known(:))));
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
prior = phi;
if ~isempty(learned) && isnan(phi), prior = 1e-8*learned.size; end
total = totals_(z, net, s, tau2, prior, o.conflict, tol, B, ...
                max(max(1, abs(b)), of_(B, abs(offset))));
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
% Smaller misses of a limit are cut off: 1e-10 of the cell or 1e-14 of the
% largest cell in its row and in its column, the smaller one.
form = @(v) reshape(v, nr, B.nc);
most = [max(form(w), [], 2); max(form(w), [], 1).'];
both = @(v) reshape(min(v(1:nr), v(nr+1:end).'), [], 1);
small = 1e-10*max(w, 1e-4*both(most));
off = abs(y - x);
fine = k > 0 || any(off > small);
law = [];
if ~isempty(learned), law = learned.law; end
if fine || ~isempty(law)
    [P, given, update, errors] = covariance_(w, total, B);
end
K = zeros(B.cells, k);
s1 = s_sub.^2;
exact = [];
rounds = 0;
doubts = {};
wrong = [];
if fine
    om = phi*w;
    if isnan(phi)
        if any(s_sub > 0) || (any(s > 0) && (k > 0 || any(off > 1e4*small)))
            word = 'at least one earlier table in history';
            if ~isempty(learned)
                word = 'a known older cell or one more earlier table';
            end
            error('migras:input', ['Subtotals with standard errors, and ' ...
                  'subtotals or bounds together with uncertain totals, ' ...
                  'need %s: without it the size of the update errors is ' ...
                  'unknown.'], word);
        end
        om = w;
    end
    % A cell that exact information determines may miss its limit only as far
    % as GRAS may miss the exact total of its line.
    slack = 10*max(tol, 1e-10)*max(max(1, abs(target)), most);
    slack(s > 0) = Inf;
    slack = min(1e4*small, both(slack));
    source = update(om);
    % GRAS misses the totals by its tolerance, which is absolute for sums below
    % 1: with cells far below 1 such a miss is no rounding.
    whole = of_(B, abs(offset) + w);
    miss = min(max(abs(target - of_(B, offset + y)), 1e-15*whole), 1e-6*whole);
    moves = errors(om, miss);
    values = b_sub - L*offset;
    big = abs(values) + L*(abs(offset) + w);
    step4 = @(y, b, s, reports) subtotals_(y, given.line + source.line, ...
        moves, L, b, s, lo, hi, reports, small, slack, big);
    [x, K, s1, rounds, exact, worst] = step4(y, values, s_sub, o.reports);
    if worst && ~isnan(phi)
        doubts{end+1} = sprintf(['subtotals and updated table disagree ' ...
            'more than the standard errors allow, most of all for ' ...
            'subtotal %d: a subtotal or a total may be wrong, standard ' ...
            'errors may be too small, or the cells have really changed'], ...
            worst);
    end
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
judged = ~isempty(law);
parts = {};
if ~judged
    law = [NaN NaN];
else
    law = [law(1)*top, law(2)];
    parts = {update(law(1)*w + law(2)*w.^2), given};
    if any(old.u(:) > 0)
        u = old.u(:);
        D = zeros(B.cells, 1);
        on = u > 0 & z ~= 0;
        D(on) = w(on)./abs(z(on));
        parts{3} = imputation_(w, P, D, u, ...
            learned.law(1)*learned.size*u + learned.law(2)*u.^2, B);
    end
    parts = sources_(parts, L);
end
if any(o.doubt) && any(s_sub > 0)
    wrong = doubtful_(y, moves, L, values, s_sub, o.doubt, parts, big, ...
                      @(x, s) within_(x, s, y, L, lo, hi, small, step4));
    if wrong.near
        doubts{end+1} = ['doubt: too many subtotals depend on each other ' ...
                         'to add up all patterns of wrong figures, the ' ...
                         'probabilities are approximate'];
    end
    far = find(wrong.p_report + wrong.p_table > .5);
    if ~isempty(far)
        far = sprintf('%d, ', far);
        doubts{end+1} = ['doubtful subtotals (report or table wrong with a ' ...
                         'probability above 50%): ' far(1:end-2)];
    end
elseif any(o.doubt)
    doubts{end+1} = ['doubt: there is no subtotal with a standard error, ' ...
                     'nothing was changed'];
end
if judged && isempty(wrong)
    [se, line, group] = standard_errors_(parts, L, K, s1, B, exact);
elseif judged
    [se, line, group] = doubt_errors_(parts, L, wrong, s_sub, x, w, B, exact);
end
se(held) = NaN;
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
    'level', o.level, 'route', old.route, ...
    'notes', {[notes, total.notes, doubts].'}, 'doubt', []);
weight = ones(k, 1);
weight(s_sub > 0) = s_sub(s_sub > 0).^2 ./ s1(s_sub > 0);
report.subtotals.weight = weight;
if any(o.doubt)
    report.doubt = o.doubt;
    for name = {'p_report', 'p_table'}
        report.subtotals.(name{1}) = zeros(k, 1);
        if ~isempty(wrong)
            report.subtotals.(name{1}) = wrong.(name{1});
        end
    end
end
if ~isempty(learned)
    report.tau = sqrt(tau2);
    report.updates = learned.updates;
end
[lower, upper] = interval_(x, se, o.level);
% The sign of a cell is known, and so are the bounds of the user.
lo = old.lo(:);
hi = old.hi(:);
lo(x > 0) = max(lo(x > 0), 0);
hi(x < 0) = min(hi(x < 0), 0);
lower = max(lower, lo);
upper = min(upper, hi);
lower(isnan(se)) = NaN;
upper(isnan(se)) = NaN;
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
