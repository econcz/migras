function f = igras_bayes(o)
% IGRAS_BAYES  Estimate a balanced table by minimizing posterior expected WAPE.
%
%   f = igras_bayes(o) takes a scalar structure with these fields:
%   b_row, b_col
%       Current row and column totals. A zero standard error makes a total
%       exact. Use se_row and se_col for uncertain totals.
%   ival
%       Latest table. Supply its totals in a_row and a_col if it has missing
%       cells and the current totals are uncertain.
%   sub, b_sub, se_sub
%       One mask per row, reading the cells across rows. Give the reported
%       sums and their standard errors.
%   source, report_id
%       Source and report labels. Repeating the same report from one source
%       adds no information.
%   mean, sd, p_change
%       Center, cell standard deviations and probability of structural change.
%       Alternatively, use tables, prob and changed for a finite set of
%       possible tables.
%   scalable
%       Use the joint approximation for a large normal model. Omit directions
%       and order and leave keep off.
%   reduced
%       Block dimensions for completion and GRAS. These do not split the
%       posterior calculation.
%
%   x is the estimate. mean, sd, lower and upper describe the posterior of
%   each cell. expected_wape gives the risks of x and mean, in percent. See
%   BAYES.md for the assumptions and limits.
%
%   Example
%     s = [100 100];
%     o = struct('ival',[60 40; 40 60],'b_row',s,'b_col',s, ...
%         'sd',4,'p_change',0,'p_bad',0,'sub',[1 0 0 0], ...
%         'b_sub',70,'se_sub',2);
%     f = igras_bayes(o);
%     disp(f.x(1,1))
%
%   The exact margins imply equal diagonal cells. Both are estimated at 65.
%
%   Monte Carlo comparison of iGRAS 1.0 to 2.3
%
%   WHICH METHOD TO USE
%     Use Huber (the default) if the accuracy of the subtotals is uncertain.
%     Use GLS if their stated standard errors are reliable, and bounded weights
%     if large reporting errors are likely. Use the Bayesian method for prior
%     information or dependent reports. Use the dynamic method to compare
%     plausible changes over time or to select a further measurement, given
%     complete past tables and exact current totals.
%
%     Mean weighted absolute percentage error (WAPE). On each draw, divide the
%     sum of the absolute cell errors by the sum of the absolute true cell
%     values and multiply by 100. Cases: (1) small errors as stated; (2) large
%     errors as stated; (3) threefold error scale for totals; (4) one total
%     raised by 50%; (5) threefold error scale for subtotals; (6) 30% of
%     subtotals shifted by 50%; (7) exact totals.
%
%     iGRAS             (1)   (2)   (3)   (4)   (5)   (6)   (7)
%     ---------------------------------------------------------
%     1.0             32.59 34.80 39.99 36.59 33.70 33.69 32.48
%     2.0 Huber        8.63  9.96 11.18 10.96 10.00 10.50  8.45
%     2.0 GLS          8.60  9.95 11.10 10.94 10.28 12.86  8.41
%     2.1 Huber        8.63  9.96 11.18 10.96 10.00 10.50  8.45
%     2.1 bounded      8.64  9.97 11.20 10.97  9.93  9.93  8.46
%     2.2 Bayes        9.75 12.51 11.97 12.72 11.73 13.53  8.54
%     2.3 dynamic      9.41 11.06 12.62 12.10 10.55 10.30  9.24
%
%     The same 10,240 simulated tables were used for all versions. The table
%     for 1.0 is obtained in one call (CLSP-PI + pure GRAS). Version 2.3
%     retains the Huber (default), GLS and bounded options of igras. They
%     differ in the treatment of outlying subtotals. Bayes uses the stated
%     standard errors and one historical regime. The dynamic method takes the
%     completed older table and the working totals from steps 1 to 3 of iGRAS,
%     then uses the reported subtotals once. Mean WAPE is calculated on the
%     draws solved by all the methods in each case. The numbers of common draws
%     in cases 1 to 7 are 10,239, 10,239, 10,239, 10,230, 10,239, 10,234,
%     10,239. GLS gave the lowest mean WAPE in cases 1 to 4 and 7. The bounded
%     method gave the lowest mean in cases 5 and 6, where the errors in the
%     subtotals were larger than stated. The nominal 95% intervals of the
%     dynamic method covered 11.4% to 13.7% of the nonzero true values. They
%     describe uncertainty among the candidate tables with the working totals
%     held fixed. Of 112,640 Bayesian fits in version 2.2, 26 stopped. A
%     separate check of these 26 inputs in version 2.3 gave 20 estimates. In
%     six cases the bounds left too little probability for the approximation.
%     The figures retain the original results.
names = {'ival', 'b_row', 'b_col', 'a_row', 'a_col', 'history', 'bounds', ...
    'zero_diagonal', 'sub', 'b_sub', 'se_sub', 'se_col', 'se_row', 'source', ...
    'report_id', 'p_bad', 'p_bad_change', 'bad_scale', 'rho', 'correlation', ...
    'tables', 'prob', 'changed', 'mean', 'sd', 'directions', 'inflation', ...
    'shift', 'p_change', 'order', 'level', 'keep', 'scalable', 'reduced'};
assert(isstruct(o) && isscalar(o) && isempty(setdiff(fieldnames(o), names)), ...
    'Unknown option or invalid input');
[nr, nc] = size(o.ival);
n = nr*nc;
assert(isnumeric(o.ival) && isreal(o.ival) && ismatrix(o.ival) && n>0, ...
    'Invalid table');
level = nums(opt(o, 'level', .95), 1, false);
keep = opt(o, 'keep', false);
scalable = opt(o, 'scalable', false);
assert(isscalar(scalable) && any(scalable==[0 1]), 'Invalid scalable option');
if scalable
    assert(~any(isfield(o, {'tables', 'directions', 'order'})) && ~keep, ...
        'scalable requires cell SDs, no integration order and keep=false');
end
assert(level>0 && level<1 && isscalar(keep) && any(keep==[0 1]), ...
    'Invalid level or keep');
r = nums(o.b_row, nr, false); c = nums(o.b_col, nc, false);
b = opt(o, 'b_sub', []); k = numel(b);
if scalable || isfield(o, 'reduced')
    nrpt = nr+nc+k;
    assert(nrpt*max(n, nrpt)<=32000000, 'Scalable design too large');
end
L = opt(o, 'sub', zeros(0, n));
assert((k>0 || ~isfield(o, 'se_sub')) && isequal(size(L), [k n]) && ...
    all(L(:)==0 | L(:)==1) && all(sum(L, 2)>0), 'Invalid subtotal mask');
A = [kron(eye(nr), ones(1, nc));repmat(eye(nc), 1, nr);L];
b = [r;c;nums(b, k, false)];
s = [nums(opt(o, 'se_row', 0), nr, true);nums(opt(o, 'se_col', 0), nc, ...
    true); ...
    nums(opt(o, 'se_sub', 0), k, true)];
assert(all(s>=0), 'Negative standard error');
exact = s==0;
fixed = all(exact(1:nr+nc));
assert(isfield(o, 'a_row')==isfield(o, 'a_col'), 'Supply both older totals');
mat = @(x) reshape(x, nc, nr).';
args = {'ival', o.ival, 'se_row', 0};
if isfield(o, 'a_row')
    args = [args, {'a_row', o.a_row, 'a_col', o.a_col}];
end
if ~fixed
    assert(isfield(o, 'a_row') || ~any(isnan(o.ival(:))), ...
        'Supply older totals for an incomplete table and noisy margins');
    r = opt(o, 'a_row', sum(o.ival, 2)); c = opt(o, 'a_col', sum(o.ival, 1).');
end
if isfield(o, 'history')
    past = cell(size(o.history, 1), 1);
    for j=1:numel(past), past{j} = mat(o.history(j, :)); end
    args = [args, {'history', past}];
end
diag0 = opt(o, 'zero_diagonal', false);
assert(isscalar(diag0) && any(diag0==[0 1]), 'Invalid zero_diagonal');
if diag0, args = [args, {'zero_diagonal', 'exact'}]; end
if isfield(o, 'reduced')
    phi = [];
    if isfield(o, 'history')
        assert(isfield(o, 'a_row') || ~any(isnan(o.ival(:))), ...
            'Reduced history needs older totals');
        ar = opt(o, 'a_row', sum(o.ival, 2)); ac = opt(o, 'a_col', ...
            sum(o.ival, 1).');
        pastfit = igras('b_row', ar, 'b_col', ac, args{:});
        phi = pastfit.reconcile.phi;
        o.ival = pastfit.x_seed;
    end
    seed = ib_tiles(o, r, c, fixed);
    center = seed.x;
else
    seed = igras('b_row', r, 'b_col', c, args{:});
    if fixed, center = seed.gras.x; else, center = seed.x_seed; end
    phi = seed.reconcile.phi;
end
u = max(abs(center(:)));
assert(isfinite(u) && u>0, 'Invalid gross');
range = opt(o, 'bounds', [NaN NaN]);
assert(isnumeric(range) && isreal(range) && ismatrix(range) && ...
    size(range, 2)==2 && any(size(range, 1)==[1 n]), 'Invalid bounds');
if size(range, 1)==1, range = repmat(range, n, 1); end
lo = range(:, 1); hi = range(:, 2);
lo(isnan(lo)) = -Inf; hi(isnan(hi)) = Inf;
y = reshape(center.', [], 1);
assert(all(lo<=hi & lo<Inf & hi>-Inf) && ~any((y>0 & hi<=0) | ...
    (y<0 & lo>=0) | (y==0 & (lo>0 | hi<0))), 'Bounds contradict signs');
lo(y>0) = max(lo(y>0), min(1e-4*y(y>0), 1e-2*hi(y>0)));
hi(y<0) = min(hi(y<0), max(1e-4*y(y<0), 1e-2*lo(y<0)));
lo(y==0) = 0; hi(y==0) = 0;
h = struct('C', A(exact, :), 'b', b(exact)/u, 'lo', lo/u, 'hi', hi/u);
[blocks, keys, used, g] = observations(o, A, b, s, k, u);
line = [];
if isfield(o, 'tables')
    assert(~isfield(o, 'order') && size(o.tables, 2)==n, 'Invalid scenarios');
    post = discrete(o, h, u, blocks);
else
    assert(~isfield(o, 'changed') && ~isfield(o, 'prob'), 'Missing scenarios');
    m = field(opt(o, 'mean', center), nr, nc);
    infl = field(opt(o, 'inflation', 10), nr, nc);
    p = nums(opt(o, 'p_change', .02), 1, false);
    assert(all(infl>=1) && p>=0 && p<=1, 'Invalid inflation or probability');
    D = []; sd = [];
    if isfield(o, 'directions')
        D = o.directions.'/u;
        assert(~isfield(o, 'sd') && size(D, 1)==n && size(D, 2)>=1 && ...
            size(D, 2)<=4 ...
            && all(isfinite(D(:))) && all(any(D~=0, 1)), ...
                'Invalid directions or SD');
    else
        if isfield(o, 'sd'), sd = field(o.sd, nr, nc);
        elseif ~isempty(phi) && phi>0, sd = sqrt(phi)*sqrt(abs(m));
        else, sd = .1*abs(m);
        end
        assert(all(sd>=0), 'Negative prior SD');
        sd = sd/u;
    end
    args = {p, m/u, D, sd, field(opt(o, 'shift', 0), nr, nc)/u, infl, h, ...
        blocks, opt(o, 'order', [])};
    if scalable
        [post, line, space] = ib_large(p, m/u, sd, args{5}, infl, h, blocks, ...
            A, level, find(~exact));
        if isempty(post)
            scalable = false;
            args{7}.space = space;
        end
    end
    if ~scalable
        post = normalfit(args{:}, ~keep);
    end
    if ~scalable && ~isempty(post.lines)
        line = oneline(post.lines, h, A, level);
        if isempty(line) && isempty(post.T), post = normalfit(args{:}, ...
            false); end
    end
end
w = post.w;
if isempty(line)
    stats = moments(post.T, w, level);
    sums = moments(post.T*A.', w, level);
    [x, risk] = decide(post.T, w, stats(:, 1), h);
else
    x = line.x; risk = line.risk; stats = line.stats; sums = line.sums;
    post.approx = line.approx;
end
assert(feasible(x.', h, 1e-8) && all(isfinite(risk)) && ...
    risk(1)<=risk(2)+1e-7*max(1, risk(2)), 'Invalid WAPE decision');
sums(exact, :) = h.b*[1 0 1 1];
sources = zeros(numel(blocks), 7);
for j=1:numel(blocks)
    t = post.c; z = post.bad(:, j); a = blocks{j};
    sources(j, :) = [a.n, a.p*[1-post.prior;post.prior], ...
        w.'*[z, (1-t).*(1-z), (1-t).*z, t.*(1-z), t.*z]];
end
f = struct('x', mat(u*x), 'mean', mat(u*stats(:, 1)), 'sd', mat(u*stats(:, ...
    2)), ...
    'lower', mat(u*stats(:, 3)), 'upper', mat(u*stats(:, 4)), 'level', ...
        level, ...
    'prediction', center, 'x_seed', seed.x_seed, 'expected_wape', risk, ...
    'p_change', w.'*post.c, 'prior_change', post.prior, 'sources', sources, ...
    'source_keys', keys, 'counted_as', used, 'source', g, 'copies', ...
        sum(used~=(1:numel(s)).'), ...
    'approximate', post.approx, 'totals', u*[A*x sums], 'scenarios', ...
        post.scenarios);
if isfield(o, 'reduced'), f.reduction = seed.reduction; end
if keep
    f.support = struct('tables', u*post.T, 'probability', w, 'changed', ...
        post.c, 'p_bad', post.bad);
end
end

function y = opt(o, key, default)
if isfield(o, key), y = o.(key); else, y = default; end
end

function y = nums(x, n, scalar)
assert(isnumeric(x) && isreal(x) && all(isfinite(x(:))), ...
    'Expected finite numbers');
if isscalar(x) && scalar, x = repmat(x, n, 1); end
assert(numel(x)==n, 'Wrong vector length');
y = double(x(:));
end

function y = field(x, nr, nc)
assert(isscalar(x) || isequal(size(x), [nr nc]), 'Invalid prior matrix');
y = nums(x.', nr*nc, true);
end

function g = labels(x, n, k)
g = -(1:n).';
if isempty(x), return; end
if numel(x)==k, g(n-k+1:n)=nums(x, k, false);
else, g = nums(x, n, false);
end
assert(all(x(:)>0 & x(:)==fix(x(:))), 'Use positive integer labels');
end

function [blocks, keys, used, g] = observations(o, A, b, s, k, u)
n = numel(s);
g = labels(opt(o, 'source', []), n, k);
r = labels(opt(o, 'report_id', []), n, k);
used = (1:n).';
for i=1:n
    for j=1:i-1
        if g(i)~=g(j) || (isfield(o, 'report_id') && r(i)~=r(j)), continue; end
        same = b(i)==b(j) && s(i)==s(j) && isequal(A(i, :), A(j, :));
        assert(~isfield(o, 'report_id') || same, 'Inconsistent copies');
        if same, used(i)=j; break; end
    end
end
ix = find(s>0 & used==(1:n).');
keys = unique(g(ix), 'stable');
N = numel(keys);
blocks = cell(1, N);
P = nums(opt(o, 'p_bad', .02), N, true);
Q = nums(opt(o, 'p_bad_change', P), N, true);
scale = nums(opt(o, 'bad_scale', 10), N, true);
rho = nums(opt(o, 'rho', 0), N, true);
custom = opt(o, 'correlation', {});
assert(all(P>=0 & P<=1 & Q>=0 & Q<=1 & scale>1 & abs(rho)<1) && ...
    iscell(custom) && numel(custom)<=N, 'Invalid source prior');
for j=1:N
    i = ix(g(ix)==keys(j));
    m = numel(i);
    C = rho(j)+(1-rho(j))*eye(m);
    if j<=numel(custom) && ~isempty(custom{j})
        assert(rho(j)==0, 'Use rho or a correlation matrix');
        C = custom{j};
    end
    assert(isequal(size(C), [m m]) && all(all(abs(C-C.')<1e-12)) && ...
        all(abs(diag(C)-1)<1e-12), 'Invalid correlation matrix');
    F = chol(C, 'lower');
    Z = F\([b(i)/u, A(i, :)]./(s(i)/u));
    blocks{j} = struct('p', [P(j), Q(j)], 'scale', scale(j), 'n', m, 'y', ...
        Z(:, 1), ...
        'A', Z(:, 2:end), 'mask', A(i, :), 'amount', b(i), 'se', s(i), 'F', F);
end
end

function ok = feasible(T, h, tol)
ok = all(T>=h.lo.'-tol & T<=h.hi.'+tol & (h.lo.'<=0 | T>0) & ...
    (h.hi.'>=0 | T<0) & (h.lo.'~=0 | h.hi.'~=0 | T==0), 2);
if ~isempty(h.C)
    ok = ok & all(abs(T*h.C.'-h.b.')<=tol*max(1, abs(h.b.')), 2);
end
end

function w = normalize(x)
w = exp(x-max(x));
assert(all(isfinite(w)), 'Likelihood out of range');
w = w/sum(w);
end

function y = lse(x)
m = max(x); y = m+log(sum(exp(x-m)));
end

function post = discrete(o, h, u, blocks)
T = o.tables/u; n = size(T, 1);
p = nums(o.prob, n, false); changed = double(o.changed(:));
assert(n>0 && all(isfinite(T(:))) && min(p)>=0 && max(p)>0 && ...
    numel(changed)==n && all(changed==0 | changed==1), 'Invalid scenarios');
p = p/max(p); p = p/sum(p);
ok = feasible(T, h, 1e-9);
q = p.*ok;
assert(sum(q)>0, 'No possible scenario');
q = q/sum(q);
i = q>0;
T = T(i, :); c = changed(i);
lw = log(q(i)); bad = zeros(numel(c), numel(blocks));
for j=1:numel(blocks)
    a = blocks{j}; e = a.F\((a.amount-a.mask*o.tables(i, :).')./a.se);
    z = reshape(a.p(1+c), [], 1);
    g = .5*sum(e.^2, 1).'; hbad = .5*sum((e/a.scale).^2, 1).';
    offset = min([g(z<1);hbad(z>0)]);
    l = log1p(-z)-(g-offset);
    d = log(z)-a.n*log(a.scale)-(hbad-offset);
    v = max(l, d)+log1p(exp(-abs(l-d)));
    bad(:, j) = exp(d-v);
    lw = lw+(v-max(v));
end
w = normalize(lw); out = zeros(n, 1); out(i) = w;
post = struct('w', w, 'T', T, 'c', c, 'bad', bad, 'prior', q.'*changed, ...
    'scenarios', [changed ok p q out], 'approx', false);
end

function [m, D] = condition(m, D, h)
fixed = h.lo==h.hi;
B = h.C*D;
B(abs(B)<=1e-13*(abs(h.C)*abs(D))) = 0;
B = [B;D(fixed, :)];
y = [h.b-h.C*m;h.lo(fixed)-m(fixed)];
i = any(B~=0, 2);
if any(i)
    mag = max(abs(B(i, :)), [], 2);
    [U, S, V] = svd(B(i, :)./mag);
    s = diag(S(1:min(size(S)), 1:min(size(S))));
    r = sum(s>1e-12*s(1));
    m = m+D*(V(:, 1:r)*((U(:, 1:r).'*(y(i)./mag))./s(1:r)));
    % Project the coordinate axes in a fixed order for reproducible quadrature.
    N = V(:, r+1:end);
    Q = zeros(size(N, 1), 0);
    for j=1:size(N, 1)
        if size(Q, 2)==size(N, 2), break; end
        z = N*N(j, :).';
        for rep=1:2, z = z-Q*(Q.'*z); end
        if norm(z)>1e-10, Q = [Q, z/norm(z)]; end
    end
    assert(isequal(size(Q), size(N)), 'Unstable null space');
    D = D*Q;
end
assert(size(D, 2)<=4, 'More than four dimensions');
assert(all(abs(h.C*m-h.b)<=1e-9*max(1, abs(h.b))) && ...
    all(abs(m(fixed)-h.lo(fixed))<=1e-9), 'Conflicting exact restrictions');
m(fixed) = h.lo(fixed); D(fixed, :) = 0;
end

function out = regions(m, D, h)
A = [D;-D]; r = [h.hi-m;m-h.lo];
i = isfinite(r); A = A(i, :); r = r(i);
out = cell(size(D, 2), 2);
for j=size(D, 2):-1:1
    mag = max(abs(A), [], 2);
    i = mag>1e-13*max(abs(D(:)));
    assert(all(r(~i)>=-1e-10), 'Infeasible determined cell');
    A = A(i, :)./mag(i); r = r(i)./mag(i);
    v = A(:, j);
    i = v>1e-13; up = [r(i), -A(i, 1:j-1)]./v(i);
    i = v< -1e-13; down = [r(i), -A(i, 1:j-1)]./v(i);
    out(j, :) = {up, down};
    if j>1
        n = size(up, 1)*size(down, 1);
        assert(n<=10000, 'Too many projected bounds');
        delta = zeros(n, j);
        for a=1:size(up, 1)
            delta((a-1)*size(down, 1)+(1:size(down, 1)), :) = up(a, :)-down;
        end
        i = abs(v)<=1e-13;
        A = [A(i, 1:j-1);-delta(:, 2:end)]; r = [r(i);delta(:, 1)];
    end
end
end

function y = logcdf(x)
y = log(.5*erfc(-x/sqrt(2)));
i = x< -5;
y(i) = log(.5*erfcx(-x(i)/sqrt(2)))-.5*x(i).^2;
end

function z = invlogcdf(p)
z = -sqrt(2)*erfcinv(2*exp(p));
i = p< -30;
if any(i(:))
    y = -sqrt(-2*p(i));
    for j=1:6, y = y-(logcdf(y)-p(i)).*erfcx(-y/sqrt(2))*sqrt(pi/2); end
    z(i) = y;
end
end

function [T, w] = gridfit(m, D, h, rule)
Z = zeros(1, 0); w = 0;
limits = regions(m, D, h);
for j=1:size(D, 2)
    hi = inf(numel(w), 1); lo = -hi;
    for a=limits{j, 1}.', hi = min(hi, a(1)+Z*a(2:end, 1)); end
    for a=limits{j, 2}.', lo = max(lo, a(1)+Z*a(2:end, 1)); end
    flip = lo>0;
    q = lo(flip); lo(flip) = -hi(flip); hi(flip) = -q;
    b = logcdf(hi); width = -expm1(logcdf(lo)-b);
    assert(all(isfinite(b) & width>0), 'Empty interval');
    w = w+b+log(width);
    if isempty(rule), T = []; return; end
    z = invlogcdf(b+log1p(-width*(1-rule(:, 1).')));
    z(flip, :) = -z(flip, :);
    Z = [Z(ceil((1:numel(z))/size(rule, 1)), :), reshape(z.', [], 1)];
    w = reshape((w+rule(:, 2).').', [], 1);
end
T = m.'+Z*D.';
assert(all(feasible(T, h, 1e-9)), 'Grid violates bounds');
end

function bases = orientgrid(m, D, h, blocks)
bases = {D};
if size(D, 2)<2, return; end
v = sqrt(sum(D.^2, 2)); i = v>0;
Z = [D;D(i, :)./hypot(v(i), m(i)-h.lo(i));D(i, :)./hypot(v(i), m(i)-h.hi(i))];
for j=1:numel(blocks), Z = [Z;blocks{j}.A*D]; end
if ~any(Z(:)), return; end
Z = Z/max(abs(Z(:)));
[V, S] = eig(Z.'*Z);
[w, k] = sort(diag(S), 'descend');
% Inside a tied eigenspace use projected cell axes. Average over
% tied choices, omitting opposite rays which produce the same grid.
group = cumsum([1;-diff(w)>1e-7*w(1)]);
bases = {D(:, [])};
for g=1:group(end)
    B = D*V(:, k(group==g)); d = size(B, 2);
    if d==1
        for j=1:numel(bases), bases{j} = [bases{j}, B]; end
        continue
    end
    scale = sqrt(sum(B.^2, 2));
    dirs = {zeros(d, 0)};
    for j=1:d
        more = {};
        for a=1:numel(dirs)
            R = dirs{a}; P = B-B*R*R.'; P = P-P*R*R.';
            len = sqrt(sum(P.^2, 2));
            use = len>=max(len)/4;
            use = use & scale<=min(scale(use))+1e-9*max(scale);
            rays = zeros(d, 0);
            for b=find(use & len>=(1-1e-9)*max(len(use))).'
                u = P(b, :).'/len(b);
                if any(abs(rays.'*u)>1-1e-12), continue; end
                rays = [rays, u];
                more{end+1} = [R, u];
                assert(numel(more)*numel(bases)<=64, 'Over 64 tied grids');
            end
        end
        dirs = more;
    end
    more = {};
    for j=1:numel(bases)
        for b=1:numel(dirs), more{end+1} = [bases{j}, B*dirs{b}]; end
    end
    bases = more;
end
end

function [v, D] = reduced_normal(m, sd, space)
i = space.i; E = space.E; v = space.v;
if isempty(i), D = zeros(numel(v), 0); return; end
assert(all(sd(i)>0), 'Nonpositive prior SD');
[~, j] = max(1-sum(E.^2, 1));
ray = -(E.'*E(:, j));
ray(j) = ray(j)+1;
ray = ray/norm(ray./sd(i));
a = E.'*space.y;
v(i) = a+ray*((ray./sd(i)).'*((m(i)-a)./sd(i)));
D = zeros(size(v)); D(i) = ray;
end

function post = normalfit(p, m, D0, sd, shift, infl, h, blocks, order, compact)
states = {}; count = 0; d = [];
for c=0:1
    if c, mass=p; scale=infl; else, mass=1-p; scale=ones(size(m)); end
    if mass==0, continue; end
    center = m+c*shift;
    if isfield(h, 'space')
        [v, U] = reduced_normal(center, sd.*scale, h.space);
    elseif isempty(D0)
        fix = h.lo==h.hi;
        center(fix) = h.lo(fix);
        free = find(~fix);
        assert(all(sd(free)>0) && numel(free)<=4+numel(h.b), ...
            'Check SD and dimension');
        D = zeros(numel(m), numel(free));
        D(free, :) = diag(sd(free).*scale(free));
    else, D = D0.*scale;
    end
    if ~isfield(h, 'space'), [v, U] = condition(center, D, h); end
    grids = orientgrid(v, U, h, blocks);
    if isempty(d), d = size(U, 2); end
    assert(d==size(U, 2), 'Unstable rank');
    probs = cellfun(@(b) b.p(c+1), blocks);
    flags = find(probs>0 & probs<1);
    assert(numel(flags)<=10, 'Too many uncertain sources');
    for j=1:numel(grids)
        states{end+1} = {c, mass/numel(grids), v, grids{j}, probs, flags};
    end
    count = count+numel(grids)*2^numel(flags);
end
default = [1 121 25 11 7];
if isempty(order), order = default(d+1); end
assert(d==0 || (isscalar(order) && order>=3 && order<=301 && ...
    order==floor(order)), 'Invalid order');
compact = compact && d==1;
n = count;
if ~compact, n = n*order^d; end
assert(n<=250000 && n*(numel(m)+numel(blocks))<=3000000, ...
    'Quadrature too large');
rule = [];
if d>0 && ~compact
    j = (1:order-1).'; J = diag(j./sqrt(4*j.^2-1), 1);
    [V, S] = eig(J+J.');
    [nodes, i] = sort(diag(S), 'descend');
    rule = [(1+nodes)/2, log(V(1, i).'.^2)];
end
if compact, T = []; else, T = zeros(n, numel(m)); end
lw = zeros(n, 1); bad = zeros(n, numel(blocks)); change = zeros(n, 1);
lines = {}; last = 0;
for j=1:numel(states)
    [c, mass, v, U, probs, flags] = states{j}{:};
    [X, w] = gridfit(v, U, h, rule);
    base = lse(w);
    design = cellfun(@(b) [b.y-b.A*v, b.A*U], blocks, 'UniformOutput', false);
    for mask=0:2^numel(flags)-1
        f = probs==1;
        if ~isempty(flags), f(flags) = bitget(mask, 1:numel(flags))~=0; end
        ll = log(mass)+sum(log(probs(f)))+sum(log1p(-probs(~f)));
        z = v; G = U;
        if ~isempty(blocks)
            a = design;
            for idx=find(f(:)).'
                ll = ll-blocks{idx}.n*log(blocks{idx}.scale);
                a{idx} = a{idx}/blocks{idx}.scale;
            end
            J = vertcat(a{:}); y = J(:, 1); W = J(:, 2:end);
            if d
                [Q, R] = qr([W;eye(d)], 0);
                t = R\(Q(1:numel(y), :).'*y);
                ll = ll-.5*(t.'*t)-sum(log(abs(diag(R))));
                y = y-W*t; z = v+U*t;
                G = U/(R.*sign(diag(R)));
            end
            ll = ll-.5*(y.'*y);
            [X, w] = gridfit(z, G, h, rule);
        end
        if d==1, lines(end+1, :) = {z, G, ll+lse(w)-base}; end
        i = last+(1:numel(w)); last = last+numel(w);
        if ~compact, T(i, :) = X; end
        lw(i) = ll+w-base;
        if ~isempty(f), bad(i, :) = repmat(f, numel(i), 1); end
        change(i) = c;
    end
end
post = struct('T', T, 'w', normalize(lw), 'bad', bad, 'c', change, 'prior', ...
    p, ...
    'lines', {lines}, 'scenarios', [], 'approx', d>0);
end

function line = oneline(lines, h, A, level)
line = [];
m = lines{1, 1}; D = lines{1, 2};
[~, j] = max(abs(D));
if D(j)==0, return; end
v = D/D(j); b = m-v*m(j);
W = horzcat(lines{:, 2}); Z = horzcat(lines{:, 1});
if any(W(j, :)==0) || any(any(abs(W./W(j, :)-v)>1e-11)) || ...
        any(any(abs(Z-v*Z(j, :)-b)>1e-11)), return; end
signs = double(h.lo>0)-double(h.hi<0);
g = signs.'*b; s = signs.'*v;
i = v~=0; ends = ([h.lo(i), h.hi(i)]-b(i))./v(i);
lo = max(min(ends, [], 2)); hi = min(max(ends, [], 2));
mu = Z(j, :).'; sd = abs(W(j, :).'); p = normalize(vertcat(lines{:, 3}));
a = (lo-mu)./sd; z = (hi-mu)./sd;
cdf = @(x) .5*erfc(-x/sqrt(2)); pdf = @(x) exp(-.5*x.^2)/sqrt(2*pi);
mass = cdf(z)-cdf(a);
if min(mass)<1e-5, return; end
F = @(x) (cdf((x-mu)./sd)-cdf(a))./mass;
r = (pdf(a)-pdf(z))./mass;
ap = a.*pdf(a); zp = z.*pdf(z);
ap(~isfinite(a)) = 0; zp(~isfinite(z)) = 0;
variance = 1+(ap-zp)./mass-r.^2;
% Centering the density on a narrow box avoids loss of variance.
for k = find(z-a<.1).'
    mid = (a(k)+z(k))/2; half = (z(k)-a(k))/2;
    prev = 0; cur = 1; m0 = 1; m1 = 0; m2 = 1/3;
    for n = 1:16
        step = -half*(mid*cur+half*prev)/n;
        prev = cur; cur = step;
        if mod(n, 2), m1 = m1+cur/(n+2);
        else, m0 = m0+cur/(n+1); m2 = m2+cur/(n+3); end
    end
    r(k) = mid+half*m1/m0;
    variance(k) = half^2*(m2/m0-(m1/m0)^2);
end
if min(variance)<1e-8, return; end
avg = mu+sd.*r; center = p.'*avg;
spread = sqrt(p.'*((avg-center).^2+sd.^2.*variance));
span = [max(lo, min(mu-12*sd)), min(hi, max(mu+12*sd))];
tail = (1-level)/2;
lower = root(@(x) p.'*F(x)-tail, span);
upper = root(@(x) tail-p.'*((cdf((mu-x)./sd)-cdf(-z))./mass), span);
stats = @(x, y) [x+y*center, abs(y)*spread, min(x+y*lower, x+y*upper), ...
    max(x+y*lower, x+y*upper)];
constant = isfinite(lo) && isfinite(hi) && abs(s)*max(abs(lo), ...
    abs(hi))<=1e-12*g;
if constant
    med = root(@(x) p.'*F(x)-.5, span);
    loss = @(t) p.'*(avg-t+2*partialmoment(t, mu, sd, a, z, mass, F, pdf))/g;
else
    area = @(t, absolute) gross(t, absolute, mu, sd, p./mass, a, z, g, s);
    denom = area(Inf, false);
    med = root(@(t) area(t, false)/denom-.5, span);
    loss = @(t) area(t, true);
end
risk = 100*sum(abs(v))*[loss(med);loss(center)];
if min(risk)<0 || risk(1)>risk(2)+1e-9 || ~feasible((b+v*med).', h, 1e-9), ...
    return; end
line = struct('risk', risk, 'x', b+v*med, 'approx', ~constant, ...
    'stats', stats(b, v), 'sums', stats(A*b, A*v));
end

function below = partialmoment(t, mu, sd, a, z, mass, F, pdf)
below = (t-mu).*F(t)+sd.*(pdf((t-mu)./sd)-pdf(a))./mass;
% Avoid cancellation in the lower partial moment.
for i=find(z-a < .1).'
    width = (t-mu(i))/sd(i)-a(i);
    prev = 0; cur = 1; value = .5;
    for k=1:16
        step = -width*(a(i)*cur+width*prev)/k;
        prev = cur; cur = step;
        value = value+cur/((k+1)*(k+2));
    end
    below(i) = sd(i)*pdf(a(i))*width^2*value/mass(i);
end
end

function x = root(f, span)
l = span(1); u = span(2);
for j=1:100
    x = (l+u)/2;
    if x==l || x==u, break; end
    if f(x)<0, l=x; else, u=x; end
end
end

function total = gross(t, absolute, mu, sd, weight, a, z, g, s)
total = 0;
for i=1:numel(mu)
    l = max(-12, a(i)); r = min(12, z(i));
    mid = max(l, min(r, (t-mu(i))/sd(i)));
    f = @(x) exp(-.5*x.^2)/sqrt(2*pi)./(g+s*(mu(i)+sd(i)*x));
    if absolute, f = @(x) f(x).*abs(t-(mu(i)+sd(i)*x)); end
    points = [l mid]; if absolute, points(3)=r; end
    for j=2:numel(points)
        if points(j)>points(j-1)
            total = total+weight(i)*quadgk(f, points(j-1), points(j), ...
                'AbsTol', 1e-18, 'RelTol', 1e-11);
        end
    end
end
end

function out = moments(T, w, level)
[~, j] = max(w); m = T(j, :).';
m = m+(T-m.').'*w;
sd = sqrt(((T-m.').^2).'*w);
q = zeros(numel(m), 2);
tail = (1-level)/2; tie = min(4e-15, tail/2);
for j=1:numel(m)
    [a, i] = sort(T(:, j));
    p = cumsum(w(i)); p(end)=1;
    q(j, :) = [a(find(p>=tail-tie, 1)), a(find(p>=1-tail-tie, 1))];
end
out = [m sd q];
end

% Each table has its own sum of absolute cell values. Divide its
% probability by this sum before minimizing the absolute errors.
% Among tied estimates choose the one closest to the posterior mean.
function [x, risk] = decide(T, w, mu, h)
g = sum(abs(T), 2); n = numel(mu);
assert(all(g>0), 'Zero gross');
i = w>0; w = w(i)./g(i); T = T(i, :);
loss = @(z) 100*w.'*sum(abs(T-z.'), 2);
lines = cell(n, 1);
for j=1:n
    [z, i] = sort(T(:, j)); p = w(i)/sum(w);
    lines{j} = struct('z', [-Inf;z;Inf], 'a', 2*[0;cumsum(p)]-1, ...
        'b', p.'*z-2*[0;cumsum(p.*z)]);
end
[lo, hi] = face(lines, h, zeros(n, 1));
x = min(hi, max(lo, mu));
if ~feasible(x.', h, 1e-10)
    [x, price, opt] = optimize(mu, mu, h.C, h.lo, h.hi, lines);
    [lo, hi] = face(lines, h, price);
    if any(hi>lo), x = optimize(x, mu, h.C, min(lo, x), max(hi, x), {}); end
    assert(abs(loss(x)/(100*sum(w))-opt)<=1e-8*max(1, opt), 'WAPE gap');
end
risk = [loss(x);loss(mu)];
end

function [lo, hi] = face(lines, h, price)
lo = h.lo; hi = h.hi;
for j=1:numel(lines)
    l = lines{j}; s = l.a-price(j);
    lo(j) = min(h.hi(j), max(h.lo(j), l.z(1+sum(s< -1e-11))));
    hi(j) = min(h.hi(j), max(h.lo(j), l.z(1+sum(s<=1e-11))));
end
end

function [x, price, opt] = optimize(x, mu, C, lo, hi, lines)
% Primal active-set method. First minimize the sum of absolute losses,
% then project the posterior mean on the face given by the dual prices.
n = numel(mu); lp = ~isempty(lines); k = n*(1+lp);
assert(k<=4096, 'Joint decision too large for the dense active set');
a = [ones(n, 1);-ones(n, 1)]; rhs = [hi;-lo]; ix = [(1:n)';(1:n)'];
active = [];
if lp
    x = [x;zeros(n, 1)];
    for j=1:n
        L = lines{j}; [x(n+j), p] = max(L.a*x(j)+L.b);
        active(j) = numel(rhs)+p;
        ix = [ix;j*ones(size(L.a))]; a = [a;L.a]; rhs = [rhs;-L.b];
    end
end
if isempty(C), eq = zeros(0, n); else, eq = orth(C.').'; end
l = size(eq, 1); F = [eq, zeros(l, k-n)];
pos = (2*n+1:numel(a)).';
for stepno=1:20000
    M = [F;zeros(numel(active), k)];
    for j=1:numel(active)
        i = active(j); M(l+j, ix(i)) = a(i);
        if i>2*n, M(l+j, n+ix(i)) = -1; end
    end
    if lp, down = [zeros(n, 1);-ones(n, 1)]; else, down = mu-x; end
    % With nearly parallel lines the multipliers can be large. Project
    % directly onto the orthogonal complement to avoid cancellation.
    if isempty(M), Q = zeros(k, 0); else, [Q, ~] = qr(M.', 0); end
    d = down-Q*(Q.'*down);
    d = d-Q*(Q.'*d);
    slack = rhs-a.*x(ix);
    if lp, slack(pos) = slack(pos)+x(n+ix(pos)); end
    if norm(d, Inf)<1e-10
        if isempty(M), mult = zeros(0, 1); else, mult = M.'\down; end
        leave = find(mult(l+1:end)< -1e-10);
        if isempty(leave)
            assert(min(slack)>=-1e-8, 'Decision infeasible');
            price = -eq.'*mult(1:l); opt = sum(x(n+1:end)); x = x(1:n);
            return
        end
        [~, p] = min(active(leave)); active(leave(p))=[];
        continue
    end
    speed = a.*d(ix);
    if lp, speed(pos) = speed(pos)-d(n+ix(pos)); end
    speed(active) = 0;
    ix2 = find(speed>1e-11);
    if isempty(ix2), step=Inf; else, [step, p]=min(slack(ix2)./speed(ix2)); end
    if ~lp && step>=1, x = x+d;
    else
        assert(isfinite(step), 'Unbounded decision');
        x = x+max(0, step)*d;
        active(end+1) = ix2(p);
    end
end
error('No active set convergence');
end
