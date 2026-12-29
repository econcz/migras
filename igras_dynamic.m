function f = igras_dynamic(o)
% IGRAS_DYNAMIC  Estimate a table and rank possible additional measurements.
%
%   f = igras_dynamic(o) takes a scalar structure with these fields:
%   ival, b_row, b_col
%       Latest complete table and exact current row and column totals.
%   history, groups
%       Give earlier complete tables from oldest to newest, one per row in row
%       order. Group labels identify cells whose changes share a common
%       component.
%   tables, prob
%       One balanced candidate per row in row order, with relative prior
%       weights. Omit both for the historical forecasts.
%   sub, b_sub, se_sub
%       One mask per row, the reported subtotals and their standard errors.
%       Use zero for an exact subtotal.
%   query, cost
%       One mask per proposed measurement and its cost. The calculation
%       considers each measurement separately.
%
%   x is the estimate and weights gives the candidate weights. The columns of
%   acquisition are the number of outcomes, remaining risk, gain in percentage
%   points of WAPE, gain per unit of cost and rank. See DYNAMIC.md for the
%   model.
%
%   Example
%     s = [100 100];
%     o = struct('ival',[60 40; 40 60],'b_row',s,'b_col',s, ...
%         'tables',[60 40 40 60; 70 30 30 70],'prob',[.6 .4], ...
%         'query',[1 0 0 0]);
%     f = igras_dynamic(o);
%     disp(f.acquisition(1,3))
%
%   Learning the first cell identifies the table. The expected gain is 8
%   percentage points.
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
keys = {'ival', 'b_row', 'b_col', 'history', 'groups', 'discount', ...
    'innovation', 'individual', 'pooled', 'robust', 'reserve', 'tables', ...
    'prob', 'mutable', 'moves', 'sub', 'b_sub', 'se_sub', 'source', 'p_bad', ...
    'bad_scale', 'rho', 'query', 'resolution', 'mistake', 'cost', 'level', ...
    'reduced'};
assert(isstruct(o) && isscalar(o) && isempty(setdiff(fieldnames(o), keys)), ...
    'Invalid options');
assert(ismatrix(o.ival) && ~isempty(o.ival), 'Invalid table');
[nr, nc] = size(o.ival); n = nr*nc;
mat = @(x) reshape(x, nc, nr).';
raw = num(o.ival, n, false);
unit = max(abs(raw));
assert(unit>0, 'Zero baseline');
v = raw/unit;
discount = num(getopt(o, 'discount', .9), 1, false);
robust = num(getopt(o, 'robust', .05), 1, false);
level = num(getopt(o, 'level', .95), 1, false);
reserve = num(getopt(o, 'reserve', 0), 1, false);
assert(discount>0 && discount<=1 && robust>=0 && robust<=1 && reserve>=0 && ...
    reserve<=1 && level>0 && level<1, 'Invalid controls');
r = num(o.b_row, nr, false); c = num(o.b_col, nc, false);
H = [rows_of(o, 'history', n)/unit;v.'];
groups = labels(getopt(o, 'groups', ones(n, 1)), n);
change = num(getopt(o, 'mutable', zeros(n, 1)), n, false);
assert(all(change==0 | change==1), 'Invalid mutable mask');
fit = learn(H, groups, discount, prior_sd(o, 'innovation', unit, true), ...
    prior_sd(o, 'individual', unit, false), prior_sd(o, 'pooled', unit, ...
        false), .1*mean(abs(v)));
if isfield(o, 'tables')
    assert(~isfield(o, 'reduced') && ~isfield(o, 'moves'), ...
        'Moves and reduced require automatic tables');
    T = rows_of(o, 'tables', n);
else
    T = candidates(o, r, c, v, unit, fit, mat);
end
k = size(T, 1);
S = rows_of(o, 'sub', n); j = size(S, 1);
assert(k*n<=3000000 && (nr+nc+j)*n<=32000000, 'Design too large');
assert(all(sum(abs(T), 2)>0), 'Zero candidate');
assert(all(all(sign(T)==sign(v).' | change.'==1)), ...
    'Undeclared structural change');
assert(all(S(:)==0 | S(:)==1) && all(sum(S, 2)>0), 'Invalid report mask');
b = num(getopt(o, 'b_sub', []), j, false);
se = num(getopt(o, 'se_sub', 0), j, true);
assert(all(se>=0), 'Invalid report error');
ids = labels(getopt(o, 'source', (1:j).'), j);
sources = unique(ids(se>0), 'stable'); l = numel(sources);
bad = num(getopt(o, 'p_bad', .02), l, true);
scale = num(getopt(o, 'bad_scale', 10), l, true);
rho = num(getopt(o, 'rho', 0), l, true);
assert(all(bad>=0 & bad<=1 & scale>=1), 'Invalid reliability');
C = [kron(eye(nr), ones(1, nc));repmat(eye(nc), 1, nr)];
Y = T/unit;
assert(all(all(abs(Y*C.'-[r;c].'/unit)<=1e-10)), 'Inconsistent margins');
C = [C;S(se==0, :)];
target = [r;c;b(se==0)]/unit;
ok = all(abs(Y*C.'-target.')<=1e-10, 2);
p = num(getopt(o, 'prob', ones(k, 1)), k, false);
assert(all(p>=0) && any(ok & p>0), 'No feasible prior');
% Keep support and log weights separate from displayed probabilities.
live = ok & p>0;
lp = log(p.*ok);
lp = lp-max(lp(live));
lp = lp-log(sum(exp(lp(live))));
p = exp(lp);
if size(H, 1)>1
    R = (T-raw.')/unit-fit.drift.';
    score = zeros(k, 1);
    for j=1:numel(fit.ids)
        X = R(:, fit.ids{j});
        avg = mean(X, 2); m = size(X, 2);
        score = score-.5*(sum((X-avg).^2, 2)/fit.v + m*avg.^2/(fit.v+m* ...
            fit.u(j)));
    end
else
    score = zeros(k, 1);
end
assert(all(isfinite(score)), 'History outside numerical range');
penalty = max(0, max(score(live))-score);
ml = lp-penalty;
ml = ml-max(ml(live));
ml = ml-log(sum(exp(ml(live))));
model = exp(ml);
if robust==0 && reserve==0
    prior = model;
else
    terms = [log1p(-reserve)+log1p(-robust)+ml(live), ...
             log1p(-reserve)+log(robust)+lp(live), repmat(log(reserve)- ...
                 log(nnz(live)), nnz(live), 1)];
    top = max(terms, [], 2);
    lp(live) = top+log(sum(exp(terms-top), 2));
    prior = exp(lp);
    penalty(:) = 0;
end
[w, info] = update(T, live, S, b, se, ids, sources, bad, scale, rho, lp, ...
    penalty);
h = struct('C', C, 'b', target, 'lo', -inf(n, 1), 'hi', inf(n, 1));
h.lo(~change & v>=0)=0; h.hi(~change & v<=0)=0;
[x, risk, stats] = ib_decision(Y, w, h, level);
f = struct('x', mat(unit*x), 'mean', mat(unit*stats(:, 1)), 'sd', ...
    mat(unit*stats(:, 2)), ...
    'lower', mat(unit*stats(:, 3)), 'upper', mat(unit*stats(:, 4)), ...
    'expected_wape', risk, 'drift', mat(unit*fit.drift), 'forecast_sd', ...
        mat(unit*fit.sd), ...
    'hyper', fit.hyper.*[unit;unit;unit;1;1], 'candidates', T, ...
    'weights', [p model prior w], 'sources', info, ...
    'opened', mat(w.'*(v.'==0 & T~=0)), 'closed', mat(w.'*(v.'~=0 & T==0)), ...
    'flipped', mat(w.'*(sign(v.').*sign(T)<0)));
Q = rows_of(o, 'query', n);
if ~isempty(Q), f.acquisition = acquire(o, Y, w, h, Q, unit, risk(1), ...
    level); end
end

function y = getopt(o, k, y)
if isfield(o, k), y = o.(k); end
end

function a = num(a, n, rep)
assert(isnumeric(a) && isreal(a) && all(isfinite(a(:))) && ...
    (numel(a)==n || (rep && isscalar(a))), 'Invalid number or length');
a = reshape(double(a.'), [], 1);
if isscalar(a), a = repmat(a, n, 1); end
end

function x = rows_of(o, key, n)
if ~isfield(o, key), x = zeros(0, n); return; end
x = o.(key);
assert(ismatrix(x) && isnumeric(x) && isreal(x) && size(x, 2)==n ...
    && size(x, 1)>0 && all(isfinite(x(:))), 'Invalid matrix');
x = double(x);
end

function x = labels(x, n)
x = num(x, n, false);
assert(all(x>=1 & x==floor(x)), 'Invalid group labels');
end

function s = prior_sd(o, key, unit, pos)
if ~isfield(o, key), s = []; return; end
s = num(o.(key), 1, false)/unit;
assert(s>0 || (~pos && s==0), 'Invalid prior scale');
end

% The cells of a group share one random effect. Compute its variance
% separately from that of the individual changes.
function f = learn(H, groups, discount, sigma, tau, kappa, fallback)
D = diff(H, 1, 1); [t, n] = size(D);
keys = unique(groups); ng = numel(keys);
ids = cell(ng, 1); m = zeros(ng, 1); z = m;
w = discount.^((t-1:-1:0).'); a = sum(w);
if t>0, d = (D.'*w)/a; last = D(end, :).';
else, d = zeros(n, 1); last = d; end
if isempty(sigma)
    sigma = 0;
    if t>1
        den = 2*sum(w(2:end).*cumsum(w(1:end-1)))/a;
        sigma = sqrt(sum(w.*sum((D-d.').^2, 2))/(n*den));
    end
    if ~(sigma>1e-10*fallback), sigma = fallback; end
end
ss = 0;
for j=1:ng
    idx = find(groups==keys(j)); ids{j} = idx;
    m(j) = numel(idx); z(j) = mean(d(idx));
    ss = ss+sum((d(idx)-z(j)).^2);
end
e = 0;
if t, e = sigma^2/a; end
if isempty(tau), tau = sqrt(max(0, ss/max(1, n-ng)-e)); end
r = e+tau^2;
if isempty(kappa), kappa = sqrt(max(0, mean(z.^2-r./m))); end
if t, alpha = tau^2/r; beta = m*kappa^2./(r+m*kappa^2);
else, alpha = 0; beta = zeros(ng, 1); end
if t, rest = e/r; left = r./(r+m*kappa^2);
else, rest = 1; left = ones(ng, 1); end
v = sigma^2+rest*tau^2;
u = rest^2*left*kappa^2;
drift = zeros(n, 1); sd = drift;
for j=1:ng
    drift(ids{j}) = alpha*d(ids{j})+rest*beta(j)*z(j);
    sd(ids{j}) = sqrt(v+u(j));
end
f = struct('ids', {ids}, 'drift', drift, 'sd', sd, 'v', v, 'u', u, 'last', ...
    last, ...
    'hyper', [sigma;tau;kappa;a;alpha]);
end

function T = candidates(o, r, c, v, unit, fit, mat)
opts = struct('b_row', r, 'b_col', c, 'reduced', getopt(o, 'reduced', [33, ...
    33]));
T = zeros(0, numel(v));
for d = [zeros(size(v)), fit.drift, fit.last]
    seed = sign(v).*max(.05*abs(v), sign(v).*(v+d));
    opts.ival = mat(unit*seed);
    z = igras_reduced(opts);
    y = reshape(z.x.', 1, []);
    if isempty(T) || all(max(abs(T-y), [], 2)>1e-10*unit), T = [T;y]; end
end
if ~isfield(o, 'moves'), return; end
M = o.moves;
assert(isnumeric(M) && isreal(M) && ismatrix(M) && size(M, 2)==5 && ...
    size(M, 1)>0 && all(isfinite(M(:))), 'Invalid move');
for i=1:size(M, 1)
    a = M(i, 1:2); b = M(i, 3:4); q = M(i, 5);
    assert(all([a b]==floor([a b])) && min([a b])>=1 && max(a)<=numel(r) ...
        && max(b)<=numel(c) && a(1)~=a(2) && b(1)~=b(2) && q~=0, ...
            'Invalid move');
    y = mat(T(1, :)); z = y(a, b)+[q -q;-q q];
    z(abs(z)<1e-13*abs(q))=0;
    y(a, b)=z;
    T = [T;reshape(y.', 1, [])];
end
end

% All reports from a source have the same error state. Take their
% joint density before averaging over the two states.
function [w, info] = update(T, p, S, b, se, ids, keys, bad, scale, rho, lp, ...
    penalty)
l = numel(keys); counts = zeros(l, 1); flag = zeros(size(T, 1), l);
lost = zeros(size(lp));
for j=1:l
    i = find(se>0 & ids==keys(j));
    [~, a] = unique([S(i, :) b(i) se(i)], 'rows', 'stable');
    i = i(a); m = length(i); counts(j) = m;
    r = rho(j);
    assert(abs(r)<1 && 1+(m-1)*r>0, 'Invalid source correlation');
    res = (b(i)-S(i, :)*T.')./se(i);
    avg = mean(res, 1);
    q = .5*(sum((res-avg).^2, 1)/(1-r)+m*avg.^2/(1+(m-1)*r)).';
    small = q;
    if bad(j)>0, small = q/scale(j)^2; end
    term = max(0, small-min(small(p>0)));
    total = penalty+term;
    assert(all(isfinite(total)), 'Source outside numerical range');
    lost = lost+((max(penalty, term)-total)+min(penalty, term));
    penalty = total;
    g = log1p(-bad(j))-(q-small);
    a = log(bad(j))-m*log(scale(j));
    peak = max(g, a);
    assert(all(isfinite(peak)), 'Source outside numerical range');
    f = exp(g-peak)+exp(a-peak);
    flag(:, j) = exp(a-peak)./f;
    lp = lp+(peak-max(peak(p>0)))+log(f);
end
lp = lp-((penalty-min(penalty(p>0)))+lost);
w = exp(lp-max(lp)); w = w/sum(w);
info = [keys(:) counts bad flag.'*w];
end

% For each possible reading, choose the table again. Weight the
% resulting losses by the probabilities of the readings.
function out = acquire(o, Y, w, h, Q, unit, risk, level)
m = size(Q, 1); out = zeros(m, 5);
assert(all(Q(:)==0 | Q(:)==1) && all(sum(Q, 2)>0), 'Invalid query mask');
width = num(getopt(o, 'resolution', 0), m, true)/unit;
err = num(getopt(o, 'mistake', 0), m, true);
price = num(getopt(o, 'cost', 1), m, true);
assert(all(width>=0 & err>=0 & err<=1 & price>0), 'Invalid query controls');
for i=1:m
    y = Y*Q(i, :).';
    if width(i)>0, y = floor(y/width(i)+.5+1e-12); end
    bins = zeros(size(w)); g = 0; loss = 0;
    [~, idx] = sort(y);
    for j = idx(:).'
        if w(j)<=0, continue; end
        if g==0 || y(j)>anchor+1e-10, g=g+1; anchor=y(j); end
        bins(j) = g;
    end
    for j=1:g
        q = w.*((1-err(i))*(bins==j)+err(i)/g);
        [~, r] = ib_decision(Y, q/sum(q), h, level);
        loss = loss+sum(q)*r(1);
    end
    gain = max(0, risk-loss);
    assert(loss<=risk+1e-8, 'Negative information value');
    out(i, 1:4) = [g, loss, gain, gain/price(i)];
end
for i=1:m, out(i, 5) = 1+sum(out(:, 4)>out(i, 4)+1e-10); end
end
