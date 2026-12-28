function q = doubt_(G, f, Y, on, h, share, d, s, S, settled)
% Option doubt of igras: which figure is wrong if a subtotal and the table
% disagree?
%
% A sum of cells with uncertain subtotals has several figures: its reports and
% the value of the table after step 3 (given the exact subtotals). Each of them
% can be wrong, with a small prior probability. A wrong figure has one more
% error. Its variance is 99 times that of the difference between report and
% table, g + s^2, so that a difference of ten standard errors is a usual one. If
% the difference is even larger, the error has its size.
%
% A report that says little cannot show that the table is wrong. If the standard
% error of the reports is more than ten times that of the table, sqrt(g), the
% prior odds of a wrong value of the table fall with the fourth power of this
% ratio. For several reports of a sum we use the harmonic mean of their
% variances, so even a very imprecise report can affect the ratio.
%
% Each figure has a flag, 1 if it is wrong. Reports of the same sum share the
% flag of the table. A report and the value of the table are not wrong at the
% same time, so a sum with one report has three states. A pattern is a state for
% every sum. It leads to a table as in step 4, and the result is the mean of
% these tables, weighted by the probabilities of the patterns.
%
% Y Y' is the inverse of the covariance matrix of the gaps of the subtotals if
% all figures are right, and K the gain. C shows what the errors of the flags
% (variance 1) add to the gaps. With h = Y'gap and the columns X of Y'C for the
% flags that are set, these errors have the covariance matrix
% O = (I + X'X)^-1 and the mean a = O X'h. The log weight of the pattern is
%     sum(log odds) - log|I + X'X|/2 - h'(I + X X')^-1 h/2,
% and the gaps change by coef*a: coef is minus the additional standard error
% for a report, and this standard error times s^2/g for the value of the table.
%   on      - numbers of the subtotals that can be judged
%   G       - covariance matrix of their sums
%   f       - standard errors of all reports in this calculation
%   Y, h    - Y as above (all subtotals), h = Y'gap
%   share   - prior probabilities of a wrong report and a wrong table value
%   d       - distances from the table of the reports that can be judged
%   s       - stated standard errors of all reports
%   S       - covariance matrices of the errors of all gaps, one per source;
%             the last one is that of the reports
%   settled - function that gives Y and h for other standard errors
% The result is that of average_(), with the gains T of all subtotals and the
% flags of model_().
D = model_(G, f(on), Y(on,:), share, d, s(on));
N = cell(size(S));
for i = 1:numel(S)
    N{i} = trim_(Y.'*S{i}*Y, abs(Y).'*abs(S{i})*abs(Y), 1e-12);
end
q = average_(D, h, N, S, @() rough_(D, G, f, on, settled));
q.T = q.T*Y.' + q.gain;
for name = {'at', 'coef', 'more', 'sum', 'reports', 'tables'}
    q.(name{1}) = D.(name{1});
end
end

function x = trim_(x, big, tol)
% x without the entries that are only rounding noise of their terms (big).
x(abs(x) <= tol*big) = 0;
end

function i = first_(x, step)
% The first one of the largest numbers. Equal values that differ only by
% rounding must not lead to different results in different programs.
i = find(x >= max(x) - step, 1);
end

function at = put_(at, sums, states)
% The states at with other states of some sums.
at(sums) = states;
end

function l = logs_(x)
l = cellfun(@(c) c.l, x(:));
end

function w = chance_(x)
% Probabilities of some patterns.
l = logs_(x);
w = exp(l - max(l));
w = w/sum(w);
end

function D = model_(G, f, Y, share, d, s)
% Flags and states. f: standard errors of these reports in this calculation, Y:
% their rows of Y, d: their distances from the table, s: their stated standard
% errors.
m = numel(f);
g = diag(G);
% The same sum, or sums that exact information ties together
[~, sums] = max(abs(G) > (1 - 1e-9)*(sqrt(g)*sqrt(g).'), [], 2);
[sums, ~, of] = unique(sums);
sums = sums(:);
of = of(:);
count = accumarray(of, 1);
if max(count) > 10
    error('migras:input', ['Doubt: more than 10 subtotals report the same ' ...
          'sum of cells, or sums that exact totals and subtotals tie ' ...
          'together.']);
end
% Additional standard errors of a wrong report (more) and of a wrong value of
% the table (jump). h: mean variance of the reports of a sum, far: what a
% distance of more than ten standard errors adds
h = 1./(accumarray(of, 1./f.^2)./count);
h = h(of);
far = max(0, d.^2 - 100*(g + f.^2));
most = accumarray(of, far, [], @max);
more = sqrt(99*(g + h) + far);
jump = sqrt(99*(g + h) + most(of));
% Logs of the factors of the prior odds for reports that say little
less = accumarray(of, 1./s.^2)./count;
less = 2*min(0, max(-500, log(100*g.*less(of))));
number = numel(sums);
reports = m*(share(1) > 0);
tables = number*(share(2) > 0);
own = reshape(1:reports, [], 1);
its = reshape(sums(1:tables), [], 1);
C = diag(more);
C = [C(:,own), G(:,its)./g(its).'.*jump(its).'];
flags = cell(number, 1);
states = flags;
sum_ = zeros(0, 1);
state = zeros(0, 1);
for j = 1:number
    i = zeros(0, 1);
    if reports, i = find(of == j); end
    % The flag of the first report runs fastest.
    x = mod(floor((0:2^numel(i)-1).'./2.^(0:numel(i)-1)), 2);
    if tables
        x = [x, zeros(size(x, 1), 1); zeros(1, size(x, 2)), 1]; %#ok<AGROW>
        i = [i; reports + j]; %#ok<AGROW>
    end
    flags{j} = i;
    states{j} = x;
    sum_ = [sum_; repmat(j, size(x, 1), 1)]; %#ok<AGROW>
    state = [state; (1:size(x, 1)).']; %#ok<AGROW>
end
% size: number of states of every sum, start: how many states of other sums
% stand before them in the list of all states; of, no: sum and number of every
% state in this list
n = cellfun(@(x) size(x, 1), states);
D = struct('X', trim_(Y.'*C, abs(Y).'*abs(C), 1e-12), 'C', C, ...
           'odds', [repmat(log(share(1)/(1 - share(1))), reports, 1); ...
                    log(share(2)/(1 - share(2))) + less(its)], ...
           'flags', {flags}, 'states', {states}, 'size', n, ...
           'start', cumsum(n) - n, 'of', sum_, 'no', state, ...
           'at', [own; its], 'coef', [-more(own); ...
           f(its).^2.*jump(its)./g(its)], 'more', more, 'jump', jump, ...
           'sum', of, 'reports', reports, 'tables', tables);
end

function x = weigh_(D, h, N, states)
% Averages over the patterns of the states (one matrix for every sum): the
% probability p of every flag, its mean error a, the mean gains T of the errors
% for the combinations h, and for every covariance matrix N of h the mean A of
% T N T'. The last one of N is that of the own errors of the reports; its A
% also holds the errors of the flags themselves and the covariances of their
% errors a between the patterns. lost: see patterns_().
%
% The flags are set one by one, first those that are always set (of sums with
% one state). The vectors of gaps (one row for every combination) are the
% columns of the later flags, h, and the units, which give the gains.
number = numel(D.odds);
k = numel(h);
last = numel(N);
x = struct('p', zeros(number, 1), 'a', zeros(number, 1), ...
           'T', zeros(number, k), 'A', {repmat({zeros(number)}, 1, last)}, ...
           'lost', 0);
count = cellfun(@(x) size(x, 1), states);
fixed = zeros(0, 1);
for j = find(count == 1).'
    fixed = [fixed; D.flags{j}(states{j}(1,:) == 1)]; %#ok<AGROW>
end
% Those that can change: sum by sum, the last flag of a sum first
free = find(count > 1);
other = cellfun(@flipud, D.flags(free), 'UniformOutput', false);
other = vertcat(zeros(0, 1), other{:});
flags = [fixed; other];
if isempty(flags), return; end
V = permute([D.X(:,flags), h, eye(k)], [3 2 1]);
N{last} = N{last} - eye(k);
steps = cell(numel(fixed), 1);
for j = 1:numel(fixed)
    steps{j} = set_(V, 2:size(V, 2));
    V = steps{j}.V;
end
if isempty(other)
    p = zeros(0, 1);
    M = zeros(1, k + 1, 0);
    B = zeros(1, last, 0, 0);
else
    [p, M, B, x.lost] = patterns_(permute(V, [3 2 1]), N, D.odds(other), ...
                                  count(free), ...
                                  cellfun(@numel, D.flags(free)));
end
for j = numel(fixed):-1:1
    y = behind_(steps{j}, M, B, N);
    f = size(M, 3);
    M = cat(3, y.new, M);
    A = zeros(1, last, f + 1, f + 1);
    A(:,:,2:end,2:end) = B;
    A(:,:,1,2:end) = y.cross;
    A(:,:,2:end,1) = y.cross;
    A(:,:,1,1) = y.own;
    B = A;
end
n = numel(flags);
x.p(flags) = [ones(numel(fixed), 1); p];
x.a(flags) = M(1,1,:);
x.T(flags,:) = reshape(M(1,2:end,:), k, n).';
for i = 1:last, x.A{i}(flags,flags) = reshape(B(1,i,:,:), n, n); end
end

function y = set_(V, keep)
% Sets the flag of the first column. V: nodes x vectors x combinations. The flag
% with the column x has d = 1 + |x|^2. It finds the error a = x'v/d in every
% vector v. Then the vectors keep are multiplied by (I + x x')^(-1/2): this is
% what the flag leaves of them. The gaps of precise subtotals are so large that
% differences of squares would lose all digits. So v is divided into the
% multiple r of x that meets the largest element of x, and the rest, which is
% exactly 0 there.
[nodes, n, m] = size(V);
x = reshape(V(:,1,:), nodes, m);
[~, i] = max(abs(x), [], 2);
top = x((1:nodes).' + (i - 1)*nodes);
% These elements of all vectors, one row for every node
place = (1:nodes).' + (0:n-1)*nodes + (i - 1)*(nodes*n);
r = reshape(V(place), nodes, n)./top;
r(top == 0,:) = 0;
big = sum(x.^2, 2);
d = 1 + big;
x = reshape(x, nodes, 1, m);
U = V - x.*r;
U(place) = 0;
q = sum(x.*U, 3);
f = r(:,keep)./sqrt(d) - q(:,keep)./(d + sqrt(d));
y = struct('a', (q + big.*r)./d, 'd', d, 'V', U(:,keep,:) + x.*f);
end

function out = behind_(y, M, A, N)
% A flag that is set (y: result of set_() for some nodes) with the averages M
% and A of the f later ones: its error and its gains (new), the products of its
% gains with each other (own) and with those of the later flags (cross) for
% every matrix of N.
nodes = numel(y.d);
last = numel(N);
m = size(N{1}, 1);
f = size(M, 3);
g = y.a(:,2:f+1);
new = y.a(:,f+2:f+m+2);
bN = cell(1, last);
for i = 1:last, bN{i} = new(:,2:end)*N{i}; end
own = products_(bN, new);
own(:,last) = own(:,last) + 1./y.d;
cross = zeros(nodes, last, f);
for v = 1:f
    z = M(:,:,v);
    new = new - g(:,v).*z;
    cross(:,:,v) = products_(bN, z);
    own = own - g(:,v).*cross(:,:,v);
end
for v = 1:f, cross = cross - g(:,v).*reshape(A(:,:,v,:), nodes, last, f); end
for v = 1:f, own = own - g(:,v).*cross(:,:,v); end
out = struct('new', new, 'own', own, 'cross', cross);
end

function p = products_(bN, z)
% Products of the gains in z with each of bN, one column for each.
p = zeros(size(z, 1), numel(bN));
for i = 1:numel(bN), p(:,i) = sum(bN{i}.*z(:,2:end), 2); end
end

function [p, M, A, lost] = patterns_(V, N, odds, count, bits)
% The averages for the flags of the first columns of V. odds: their log odds,
% count: number of states of the sums, bits: number of their flags, N:
% covariance matrices of the units. The log weight of a pattern is the sum of
% odds - log(d)/2 over its flags minus |v|^2/2 for what they leave of the gaps
% h. The patterns form a tree with one level for every flag: a node has one way
% without the flag and one with it. All nodes of a level are calculated at the
% same time, and the averages on the way back. The number of a pattern has one
% binary digit for each flag.
%
% Up to 3^13 patterns are all weighed, of more only the probable ones: see
% probable_(). Average the 3^11 largest weights at most, except for ties at
% the maximum. Omit log weights more than 20 below the best. lost: share of
% the weight that is not averaged or not followed.
n = numel(odds);
k = size(N{1}, 1);
last = numel(N);
% What no flag can change is the same in all patterns
V = compact_(V, n);
turn = V(:,n+2:n+k+1);
for i = 1:last, N{i} = turn*N{i}*turn.'; end
m = size(V, 1);
V = permute([V(:,1:n+1), eye(m)], [3 2 1]);
weights = @(no) weights_(V(:,1:n+1,:), odds, no);
unit = 2.^(sum(bits) - cumsum(bits));
total = prod(count);
lost = 0;
if total <= 3^13 + .5
    no = 0;
    for j = 1:numel(count)
        no = reshape((0:count(j)-1).'*unit(j) + no(:).', [], 1);
    end
end
if total > 3^11 + .5
    if total <= 3^13 + .5
        l = weights(no);
        done = true(size(l));
    else
        [no, l, done] = probable_(count, bits, unit, weights);
    end
    least = max(l) - 20;
    if sum(l >= least) > 3^11
        least = sort(l, 'descend');
        least = min(max(l) - 1e-6, least(3^11 + 1) + 1e-6);
    end
    w = exp(l - max(l));
    lost = sum(w(l < least | ~done))/sum(w);
    no = sort(no(l >= least));
end
x = walk_(struct('way', {ways_(no, n)}, 'odds', odds, 'N', {N}), V, 1, 1);
p = x.p(:);
M = zeros(1, k + 1, n);
M(1,1,:) = x.M(1,1,:);
M(1,2:end,:) = turn.'*reshape(x.M(1,2:end,:), m, n);
A = x.A;
end

function way = ways_(no, n)
% The tree of the patterns no (in ascending order): for every flag a matrix with
% a row for every node. It holds the node to which the way without the flag
% leads, and the one with it, or 0 if no pattern takes this way.
way = cell(n, 1);
for j = n:-1:1
    up = floor(no/2);
    new = [true; diff(up) > 0];
    at = cumsum(new);
    to = zeros(at(end), 2);
    to(at + mod(no, 2)*at(end)) = 1:numel(no);
    way{j} = to;
    no = up(new);
end
end

function step = portion_(V)
% Number of nodes that are calculated at the same time.
step = max(1, floor(2^18/(size(V, 2)*size(V, 3))));
end

function l = weights_(V, odds, no)
% Log weights of the patterns no (in ascending order).
x = scan_(ways_(no, numel(odds)), V, odds, 1, 1, 0);
l = zeros(numel(no), 1);
l(x(:,1)) = x(:,2);
end

function x = scan_(way, V, odds, j, i, s)
% Log weights of the patterns of a tree after the nodes i of the flag j, which
% have the log weights s before it: a row (pattern, log weight) for each.
if j > numel(odds)
    x = [i, s - sum(V(:,1,:).^2, 3)/2];
    return
end
nodes = numel(i);
step = portion_(V);
if nodes > step
    x = cell(ceil(nodes/step), 1);
    for k = 1:numel(x)
        on = (k - 1)*step+1:min(k*step, nodes);
        x{k} = scan_(way, V(on,:,:), odds, j, i(on), s(on));
    end
    x = vertcat(x{:});
    return
end
to = way{j}(i,:);
off = find(to(:,1));
on = find(to(:,2));
keep = 2:size(V, 2);
y = set_(V(on,:,:), keep);
x = scan_(way, [V(off,keep,:); y.V], odds, j + 1, [to(off,1); to(on,2)], ...
          [s(off); s(on) + odds(j) - log(y.d)/2]);
end

function x = walk_(tree, V, j, i)
% Averages over the patterns after the nodes i of the flag j: log weight l of
% every node, probabilities p of the later flags, their errors and gains M, and
% the products A of the gains.
nodes = numel(i);
m = size(V, 3);
last = numel(tree.N);
f = numel(tree.odds) - j;
if f < 0
    x = struct('l', -sum(V(:,1,:).^2, 3)/2, 'p', zeros(nodes, 0), ...
               'M', zeros(nodes, m + 1, 0), 'A', zeros(nodes, last, 0, 0));
    return
end
p = zeros(nodes, f + 1);
M = zeros(nodes, m + 1, f + 1);
A = zeros(nodes, last, f + 1, f + 1);
step = portion_(V);
if nodes > step
    l = zeros(nodes, 1);
    for start = 1:step:nodes
        on = start:min(start + step - 1, nodes);
        x = walk_(tree, V(on,:,:), j, i(on));
        l(on) = x.l;
        p(on,:) = x.p;
        M(on,:,:) = x.M;
        A(on,:,:,:) = x.A;
    end
    x = struct('l', l, 'p', p, 'M', M, 'A', A);
    return
end
to = tree.way{j}(i,:);
off = find(to(:,1));
on = find(to(:,2));
% Behind the flag stand the f later ones, h and the units.
keep = 2;
if f, keep = 2:size(V, 2); end
y = set_(V(on,:,:), keep);
x = walk_(tree, [V(off,keep,:); y.V], j + 1, [to(off,1); to(on,2)]);
% Weights of the two ways
without = (1:numel(off)).';
with = numel(off) + (1:numel(on)).';
l = -Inf(nodes, 2);
l(off,1) = x.l(without);
l(on,2) = x.l(with) + tree.odds(j) - log(y.d)/2;
top = max(l, [], 2);
w = exp(l - top);
total = w(:,1) + w(:,2);
w = w./total;
% Averages of both ways
flag = behind_(y, x.M(with,:,:), x.A(with,:,:,:), tree.N);
u = w(off,1);
v = w(on,2);
p(:,1) = w(:,2);
M(on,:,1) = v.*flag.new;
A(on,:,1,1) = v.*flag.own;
% Difference between the errors of the two ways
e = zeros(nodes, f + 1);
e(on,1) = flag.new(:,1);
if f
    p(off,2:end) = u.*x.p(without,:);
    p(on,2:end) = p(on,2:end) + v.*x.p(with,:);
    M(off,:,2:end) = u.*x.M(without,:,:);
    M(on,:,2:end) = M(on,:,2:end) + v.*x.M(with,:,:);
    A(off,:,2:end,2:end) = u.*x.A(without,:,:,:);
    A(on,:,2:end,2:end) = A(on,:,2:end,2:end) + v.*x.A(with,:,:,:);
    A(on,:,1,2:end) = v.*flag.cross;
    A(on,:,2:end,1) = v.*flag.cross;
    e(off,2:end) = -reshape(x.M(without,1,:), numel(off), f);
    e(on,2:end) = e(on,2:end) + reshape(x.M(with,1,:), numel(on), f);
end
e(w(:,1) == 0 | w(:,2) == 0,:) = 0;
for k = 1:f+1
    A(:,last,:,k) = A(:,last,:,k) + ...
                    reshape(w(:,1).*w(:,2).*e(:,k).*e, nodes, 1, f + 1);
end
x = struct('l', top + log(total), 'p', p, 'M', M, 'A', A);
end

function x = near_(n)
% States that are near to a state of a sum with n states, a row for each state
% (see model_() for their order). Up to five: all other states. More: those
% that change the flag of one report, and the one in which the table is wrong,
% which has no reports wrong or all of them as near states.
k = (1:n).';
if n <= 5
    x = mod(k + (1:n-1) - 1, n) + 1;
    return
end
r = floor(log2(n));
bit = 2.^(0:r-1);
x = (k - 1) + bit - 2*bit.*mod(floor((k - 1)./bit), 2) + 1;
if n > 2^r
    x = [x, repmat(n, n, 1)];
    x(n,:) = [1, repmat(n - 1, 1, r)];
end
end

function [no, l, done] = probable_(count, bits, unit, weights)
% The probable ones of too many patterns. count: number of states of the sums,
% bits: number of their flags, unit: what a state adds to the number of a
% pattern, weights: function with the log weights of patterns.
%
% A near pattern changes one sum to a near state. The search starts from the
% pattern without a wrong figure and follows good patterns: it weighs all that
% are near to them, first those of the best pattern, then of all patterns
% within 5, 10, 15 and 20 of the best one. A pattern that is better than all
% near ones is a peak. Other peaks can differ in many sums, and all patterns in
% between can be improbable. So the search also takes all states of one sum in
% every peak, and climbs: it changes one sum, and then others, as long as this
% makes the pattern better. At most 3^13 patterns are weighed, the best ones
% are followed first, and patterns with equal weights together: their order
% would depend on rounding. Returns the numbers no of the patterns, their log
% weights l, and which ones have been followed (done).
most = 3^13;
near = cell(numel(count), 1);
for j = 1:numel(count), near{j} = near_(count(j)); end
of = repelem((1:numel(count)).', cellfun(@(x) size(x, 2), near)).';
sums = struct('count', count, 'bits', bits, 'unit', unit, 'near', {near}, ...
              'of', of, 'most', most, 'weights', weights);
% list, place: the numbers of the patterns in ascending order and their places
known = struct('no', zeros(0, 1), 'l', zeros(0, 1), 'done', false(0, 1), ...
               'peak', false(0, 1), 'list', zeros(0, 1), 'place', zeros(0, 1));
known = look_(sums, known, 0);
for window = [1e-6 5 10 15 20]
    while true
        good = known.l >= max(known.l) - window;
        now = find(good & ~known.done);
        if ~isempty(now)
            room = floor((most - numel(known.no))/numel(of));
            if numel(now) > room
                stop = room < most/1000;
                if ~stop
                    least = sort(known.l(now), 'descend');
                    now = now(known.l(now) > least(room + 1) + 1e-6);
                    stop = isempty(now);
                end
                if stop
                    [no, l, done] = deal(known.no, known.l, known.done);
                    return
                end
            end
            [known, y] = look_(sums, known, around_(sums, known.no(now)));
            known.done(now) = true;
            l = known.l(now);
            known.peak(now) = max(y, [], 2) <= l + step_(l);
            continue
        end
        now = find(good & known.peak);
        if isempty(now), break; end
        portion = max(1, floor(most/numel(of)^2));
        if numel(now) > portion
            [~, order] = sortrows([-round(1e6*known.l(now)), known.no(now)]);
            now = now(order(1:portion));
        end
        known.peak(now) = false;
        [known, room] = rise_(sums, known, known.no(now));
        if ~room
            known.done(now) = false;
            [no, l, done] = deal(known.no, known.l, known.done);
            return
        end
    end
end
[no, l, done] = deal(known.no, known.l, known.done);
end

function s = step_(l)
s = 1e-9*max(1, abs(l));
end

function k = state_(sums, no, j)
% State of the sum j in the patterns no, less 1.
k = mod(floor(no/sums.unit(j)), 2^sums.bits(j));
end

function x = around_(sums, no)
% The patterns near to the patterns no, a row for each.
x = zeros(numel(no), numel(sums.of));
for j = 1:numel(sums.count)
    k = state_(sums, no, j);
    x(:,sums.of == j) = no + (sums.near{j}(k + 1,:) - 1 - k)*sums.unit(j);
end
end

function [known, l] = look_(sums, known, x)
% Log weights l of the patterns x. New ones are weighed if there is room for
% them; otherwise l is empty.
[no, ~, which] = unique(x(:));
[old, at] = ismember(no, known.list);
new = no(~old);
l = [];
n = numel(known.no);
if n + numel(new) > sums.most, return; end
w = zeros(size(no));
w(old) = known.l(known.place(at(old)));
if ~isempty(new)
    w(~old) = sums.weights(new);
    known.no = [known.no; new];
    known.l = [known.l; w(~old)];
    known.done = [known.done; false(size(new))];
    known.peak = [known.peak; false(size(new))];
    [known.list, order] = sort([known.list; new]);
    known.place = [known.place; n + (1:numel(new)).'];
    known.place = known.place(order);
end
l = reshape(w(which), size(x));
end

function [known, room] = rise_(sums, known, at)
% Climbs from the peaks at; room is false if there is no room for new patterns.
room = false;
x = around_(sums, at);
other = zeros(0, 1);
for j = find(sums.count > 5).'
    k = at - state_(sums, at, j)*sums.unit(j);
    k = k + (0:sums.count(j)-1)*sums.unit(j);
    other = [other; k(:)]; %#ok<AGROW>
end
[known, l] = look_(sums, known, [x(:); other]);
if isempty(l), return; end
fixed = reshape(repmat(sums.of, numel(at), 1), [], 1);
at = x(:);
l = l(1:numel(at));
while ~isempty(at)
    x = around_(sums, at);
    stay = fixed == sums.of;
    same = repmat(at, 1, numel(sums.of));
    x(stay) = same(stay);
    [known, y] = look_(sums, known, x);
    if isempty(y), return; end
    top = max(y, [], 2);
    on = find(top > l + step_(l));
    [~, i] = max(y >= top - step_(top), [], 2);
    at = x(on + (i(on) - 1)*size(x, 1));
    l = top(on);
    fixed = fixed(on);
end
room = true;
end

function V = compact_(V, n)
% Orthogonal steps (Householder) after which only the rows that are returned
% have values in the first n columns of V. With the largest column and the
% largest element of it first, rows of very different size keep their digits.
% A power of two, which changes no digit, keeps the squares within the range of
% the computer.
open = (1:size(V, 1)).';
left = 1:n;
done = zeros(0, 1);
while ~isempty(open) && ~isempty(left)
    now = V(open,:);
    top = max(max(abs(now(:,left))));
    if top == 0, break; end
    part = now(:,left)/2^floor(log2(top));
    [~, j] = max(sum(part.^2, 1));
    x = part(:,j);
    [~, i] = max(abs(x));
    x(i) = x(i) + sign(x(i))*sqrt(sum(x.^2));
    c = 2/sum(x.^2);
    whole = abs(now) + (abs(x)*(abs(x).'*abs(now)))*c;
    V(open,:) = trim_(now - (x*(x.'*now))*c, whole, 1e-10);
    done = [done; open(i)]; %#ok<AGROW>
    open(i,:) = [];
    V(open,left(j)) = 0;
    left(j) = [];
end
V = V(done,:);
end

% ---- More patterns than can be added up ----------------------------------

function R = rough_(D, G, f, on, settled)
% The search for the most probable pattern and the comparison of the sums with
% each other use M = X'X and v = X'h, which are quick to change but lose digits
% if subtotals are very precise. So here their standard errors are at least
% 1/100 of that of the table. effect: change of the sums by the errors of the
% flags, rest: variances of the sums if all figures are right.
g = diag(G);
f(on) = max(f(on), 1e-2*sqrt(g));
[Y, h] = settled(f);
f = f(on);
own = Y(on,:);
X = own.'*D.C;
hat = G*(own*own.');
tables = D.reports + (1:D.tables).';
its = D.at(tables);
coef = D.coef;
coef(tables) = f(its).^2.*D.jump(its)./g(its);
member = zeros(numel(D.at), numel(D.flags));
for j = 1:numel(D.flags), member(D.flags{j},j) = 1; end
R = struct('M', X.'*X, 'v', X.'*h, 'member', member, ...
           'effect', hat(:,D.at).*coef.', 'rest', f.^2.*diag(hat), ...
           'R', X.'*Y.', 'odds', D.odds, 'flags', {D.flags}, ...
           'states', {D.states}, 'size', D.size, 'start', D.start, ...
           'of', D.of, 'no', D.no);
end

function base = base_(D, at)
% One pattern as the base (state at(j) of the sum j). The others are described
% by the flags U that they change. With O and a of the base, J is I + M - M O M
% for flags that are not set there, -O for those that are and O M between the
% two kinds, and w is v - M a or a: see changed_(). sets: the flags that every
% state of a sum changes; effect, rest: as in D, for changes of the base.
n = numel(D.v);
z = zeros(n, 1);
for j = 1:numel(at), z(D.flags{j}) = D.states{j}(at(j),:); end
on = find(z);
off = find(~z);
J = D.M + eye(n);
w = D.v;
a = zeros(n, 1);
O = zeros(n);
back = eye(n);
l = 0;
if ~isempty(on)
    root = chol(J(on,on));
    P = inv(root);
    P = P*P.';
    part = J(on,off);
    X = P*part;
    a(on) = P*w(on);
    l = sum(D.odds(on)) - sum(log(diag(root))) + sum(a.*w)/2;
    J(off,off) = J(off,off) - part.'*X;
    J(on,off) = X;
    J(off,on) = X.';
    J(on,on) = -P;
    w(off) = w(off) - part.'*a(on);
    w(on) = a(on);
    O(on,on) = P;
    back(on,on) = P;
    back(on,off) = -X;
end
cost = D.odds;
cost(on) = -cost(on);
sets = cell(numel(D.of), 1);
for k = 1:numel(sets)
    j = D.of(k);
    i = D.flags{j};
    sets{k} = i(D.states{j}(D.no(k),:).' ~= z(i));
end
base = struct('at', at, 'z', z, 'l', l, 'a', a, 'O', O, 'J', J, 'w', w, ...
              'cost', cost, 'back', back, 'sets', {sets}, ...
              'effect', D.effect*back, ...
              'rest', D.rest + sum((D.effect*O).*D.effect, 2));
end

function c = changed_(base, U)
% The pattern that changes the flags U of the base, l: its log weight against
% the base. The errors of all flags change by back N w (mean, b = N w) and by
% back N back' (covariance matrix).
J = base.J(U,U);
w = base.w(U);
switch numel(U)
    case 0
        N = J;
        large = 0;
    case 1
        N = 1/J;
        large = log(abs(J));
    case 2
        d = J(1,1)*J(2,2) - J(2,1)*J(1,2);
        N = [J(2,2), -J(1,2); -J(2,1), J(1,1)]/d;
        large = log(abs(d));
    otherwise
        q = 1./sqrt(abs(diag(J)));
        J = J.*(q*q.');
        N = inv(J).*(q*q.');
        [~, up] = lu(J);
        large = sum(log(abs(diag(up)))) - 2*sum(log(q));
end
b = N*w;
c = struct('l', sum(base.cost(U)) - large/2 + sum(b.*w)/2, 'U', U, 'b', b, ...
           'N', N);
end

function c = pattern_(D, base, to)
% The pattern with the states to.
c = changed_(base, vertcat(base.sets{D.start + to}));
end

function linked = coupled_(D, base)
% Which sums are not independent of each other? The log weight of two flags
% that change together differs from the sum of the two by more than 0.001.
m = diag(base.J);
a = base.w./m;
c = base.w.*a;
q = base.J.^2./(m*m.');
r = max(1 - q, 0);
more = ((c + c.').*q - 2*(a*a.').*base.J)./r - log(r);
linked = D.member.'*double(~(abs(more) <= .002))*D.member > 0;
end

function e = moved_(base, x, p)
% Some patterns x with the probabilities p: change of the mean of every sum and
% of its variance against the base.
center = zeros(size(base.effect, 1), 1);
square = center;
for k = 1:numel(x)
    c = x{k};
    if isempty(c.U), continue; end
    W = base.effect(:,c.U);
    e = W*c.b;
    center = center + p(k)*e;
    square = square + p(k)*(sum((W*c.N).*W, 2) + e.^2);
end
e = [center, square - center.^2];
end

function [to, l] = climb_(D, base, linked, step, to, stay)
% From the pattern to on, the sum that gains most goes to its best state, until
% no sum gains. Only sums that are linked with changed ones move, stay does
% not.
c = pattern_(D, base, to);
l = c.l;
while true
    moved = to ~= base.at;
    near = moved | any(linked(:,moved), 2);
    new = -Inf(numel(D.of), 1);
    for i = find(near(D.of) & D.of ~= stay & D.no ~= to(D.of)).'
        c = pattern_(D, base, put_(to, D.of(i), D.no(i)));
        new(i) = c.l;
    end
    i = first_(new, step);
    if new(i) <= l + step, return; end
    to(D.of(i)) = D.no(i);
    l = new(i);
end
end

function x = both_(D, base, one, pair)
% All changes of two sums; the state of the first one runs faster.
x = cell(D.size(pair(1)), D.size(pair(2)));
for j = 1:size(x, 2)
    for i = 1:size(x, 1)
        a = D.start(pair(1)) + i;
        b = D.start(pair(2)) + j;
        if isempty(base.sets{a})
            x{i,j} = one{b};
        elseif isempty(base.sets{b})
            x{i,j} = one{a};
        else
            x{i,j} = changed_(base, [base.sets{a}; base.sets{b}]);
        end
    end
end
x = x(:);
end

function found = search_(D)
% Search for the most probable pattern, the base. The sum that gains most goes
% to its best state. If no single sum gains, two sums change together; if no
% two sums gain, every sum is put into each of its other states and the others
% follow it, one by one. The patterns where this ends are kept (ends). one,
% two: patterns that change one sum (all states of all sums) and two sums
% (pairs, see both_()).
number = numel(D.size);
base = base_(D, ones(number, 1));
while true
    step = 1e-9*max(1, abs(base.l));
    one = cellfun(@(U) changed_(base, U), base.sets, 'UniformOutput', false);
    l1 = logs_(one);
    i = first_(l1, step);
    if l1(i) > step
        base = base_(D, put_(base.at, D.of(i), D.no(i)));
        continue
    end
    linked = coupled_(D, base);
    [j, i] = find(tril(linked, -1));
    pairs = [i(:), j(:)];
    two = cell(size(pairs, 1), 1);
    for q = 1:numel(two), two{q} = both_(D, base, one, pairs(q,:)); end
    ends = {};
    if isempty(two), break; end
    top = cellfun(@(x) max(logs_(x)), two);
    q = first_(top, step);
    if top(q) > step
        [i, j] = ind2sub(D.size(pairs(q,:)).', first_(logs_(two{q}), step));
        base = base_(D, put_(base.at, pairs(q,:), [i j]));
        continue
    end
    % Three or more sums. pair: log weights of all changes of two sums
    pair = -Inf(numel(D.of));
    for q = 1:numel(two)
        i = D.start(pairs(q,1)) + (1:D.size(pairs(q,1)));
        j = D.start(pairs(q,2)) + (1:D.size(pairs(q,2)));
        pair(i,j) = reshape(logs_(two{q}), numel(i), numel(j));
        pair(j,i) = pair(i,j).';
    end
    seen = zeros(0, number);
    higher = [];
    for i = find(D.no ~= base.at(D.of)).'
        % Does another sum follow?
        if max(pair(i,:)) <= l1(i) + step, continue; end
        ij = [i, first_(pair(i,:), step)];
        to = put_(base.at, D.of(ij), D.no(ij));
        if any(all(seen == to.', 2)), continue; end
        seen(end+1,:) = to; %#ok<AGROW>
        [to, l] = climb_(D, base, linked, step, to, D.of(i));
        if l > step
            higher = to;
            break
        end
        if sum(to ~= base.at) > 2, ends{end+1} = to; end %#ok<AGROW>
    end
    if isempty(higher), break; end
    base = base_(D, climb_(D, base, linked, step, higher, 0));
end
found = struct('base', base, 'one', {one}, 'two', {two}, 'pairs', pairs, ...
               'ends', {ends});
end

function m = most_(e, v)
% Largest change e of a sum: v is its variance.
m = max(max(abs(e(:,1))./sqrt(v)), max(abs(e(:,2))./(2*v)));
end

function group = groups_(link, count, most)
% Links above 0.001 lead to one group, the largest ones first and equal ones
% together, as long as the group has at most exp(most) patterns. count: number
% of states of the sums.
group = (1:numel(count)).';
[j, i] = find(tril(link, -1) > .001);
large = link(j(:) + (i(:) - 1)*numel(count));
open = [j(:), i(:)];
while ~isempty(large)
    now = large >= max(large)*(1 - 1e-6);
    new = group;
    for q = find(now).'
        k = sort(new(open(q,:)));
        new(new == k(2)) = k(1);
    end
    for k = unique(new).'
        on = new == k;
        if sum(log(count(on))) <= most, group(on) = k; end
    end
    open = open(~now,:);
    large = large(~now);
end
end

function q = average_(D, h, N, S, rough)
% Averages over the patterns as in weigh_(), which does all of it for up to
% 3^13 patterns. With at most 50 flags (the number of a pattern has a binary
% digit for each) it takes the probable patterns if they hold all but 0.001 of
% the weight. Otherwise the sums are divided into groups. The link of two sums
% is the largest difference between their joint result, the others as in the
% base, and that of the two one by one: probability, mean of a sum (in standard
% errors), standard error (relative). Some patterns with two or more changed
% sums are more probable than their parts: their sums are linked by the
% probability of the pattern, and with every other sum by what the pattern
% changes for it. All patterns of a group (see groups_()) are added up, the
% other sums as in the base. The changes that the groups bring are added; two
% sums of different groups add what they change together beyond the two one by
% one. The groups are not used if one of their probabilities differs from that
% of the probable patterns by more than twice the weight that these have lost.
% rough: function with the result of rough_(), S: covariance matrices of the
% gaps. Returns also the change (gain) of the gains by the pairs of sums, and
% near: the averages are only approximate. More than 0.001 of the weight is
% lost then, or two groups have a link above 0.001 or sums that change the
% weights of each other (coupled_()).
most = 13*log(3) + 1e-9;
whole = [];
if numel(D.odds) <= 50
    whole = weigh_(D, h, N, D.states);
    whole.gain = 0;
    whole.near = whole.lost > .001;
    if ~whole.near || sum(log(D.size)) <= most
        q = whole;
        return
    end
end
R = rough();
found = search_(R);
base = found.base;
pairs = found.pairs;
two = found.two;
number = numel(D.size);
one = cell(number, 1);
p1 = one;
e1 = one;
for j = 1:number
    one{j} = found.one(D.start(j) + (1:D.size(j)));
    p1{j} = chance_(one{j});
    e1{j} = moved_(base, one{j}, p1{j});
end
p2 = cellfun(@chance_, two, 'UniformOutput', false);
link = zeros(number);
l1 = logs_(found.one);
step = 1e-9*max(1, abs(base.l));
joint = found.ends;
for q = 1:numel(two)
    i = pairs(q,1);
    j = pairs(q,2);
    e = moved_(base, two{q}, p2{q});
    p = p1{i}*p1{j}.';
    link(i,j) = max(sum(abs(p2{q} - p(:)))/2, ...
                    most_(e - e1{i} - e1{j}, base.rest + e(:,2)));
    l2 = logs_(two{q});
    for r = find(l2 > log(.001)).'
        at = [D.start(i) + mod(r - 1, D.size(i)), ...
              D.start(j) + floor((r - 1)/D.size(i))] + 1;
        if l2(r) > max(l1(at)) + step
            joint{end+1} = put_(base.at, [i j], D.no(at)); %#ok<AGROW>
        end
    end
end
for to = joint
    x = pattern_(R, base, to{1});
    p = 1/(1 + exp(-x.l));
    if p <= .001, continue; end
    on = to{1} ~= base.at;
    e = moved_(base, {x}, p);
    link(on,on) = max(link(on,on), max(p, most_(e, base.rest + e(:,2))));
    there = base_(R, to{1});
    for k = find(~on).'
        x = cellfun(@(U) changed_(there, U), ...
                    there.sets(D.start(k) + (1:D.size(k))), ...
                    'UniformOutput', false);
        c = chance_(x);
        e = moved_(there, x, c) - e1{k};
        link(k,on) = max(link(k,on), p*max(sum(abs(c - p1{k}))/2, ...
                         most_(e, base.rest + e1{k}(:,2))));
    end
end
link = max(link, link.');
group = groups_(link, D.size, most);
apart = group ~= group.';
% The base, and what every group changes
still = cell(number, 1);
for j = 1:number, still{j} = D.states{j}(base.at(j),:); end
start = weigh_(D, h, N, still);
q = start;
lost = max(max(link.*apart));
for k = unique(group).'
    states = still;
    states(group == k) = D.states(group == k);
    x = weigh_(D, h, N, states);
    lost = max(lost, x.lost);
    q.p = q.p + x.p - start.p;
    q.a = q.a + x.a - start.a;
    q.T = q.T + x.T - start.T;
    for i = 1:numel(N), q.A{i} = q.A{i} + x.A{i} - start.A{i}; end
end
% Patterns x of two sums and of one with their probabilities c, counted
% several times: probabilities p of the flags, their errors center with the
% covariance matrices O, differences between the patterns
use = cell(0, 3);
often = zeros(number, 1);
at = pairs(:,1) + (pairs(:,2) - 1)*number;
for r = find(link(at) > 1e-6 & apart(at)).'
    use(end+1,:) = {two{r}, p2{r}, 1}; %#ok<AGROW>
    often(pairs(r,:)) = often(pairs(r,:)) + 1;
end
for j = find(often).'
    use(end+1,:) = {one{j}, p1{j}, -often(j)}; %#ok<AGROW>
end
n = numel(D.odds);
last = numel(N);
back = base.back;
H = cell(1, last);
near = H;
for i = 1:last
    H{i} = R.R*S{i}*R.R.';
    if i == last, H{i} = H{i} + eye(n); end
    near{i} = back.'*(H{i}*back);
end
p = zeros(n, 1);
center = p;
O = zeros(n);
between = O;
A = repmat({O}, 1, last);
for r = 1:size(use, 1)
    [x, c, times] = use{r,:};
    first = zeros(n, 1);
    for k = find(c > 1e-12).'
        U = x{k}.U;
        if isempty(U), continue; end
        w = times*c(k);
        b = x{k}.b;
        W = x{k}.N;
        p(U) = p(U) + w;
        center(U) = center(U) + w*b;
        first(U) = first(U) + c(k)*b;
        O(U,U) = O(U,U) + w*W;
        between(U,U) = between(U,U) + w*(b*b.');
        for i = 1:last
            A{i}(U,U) = A{i}(U,U) + w*(W*near{i}(U,U)*W);
        end
    end
    U = find(first);
    between(U,U) = between(U,U) - times*(first(U)*first(U).');
end
A{last} = A{last} + between;
for i = 1:last
    side = base.O*H{i}*back*(O*back.');
    q.A{i} = q.A{i} + (side + side.' + back*(A{i}*back.'));
end
p(base.z == 1) = -p(base.z == 1);
p = min(max(q.p + p, 0), 1);
if ~isempty(whole) && max(abs(whole.p - p)) > 2*whole.lost
    q = whole;
    return
end
q.p = p;
q.a = q.a + back*center;
q.gain = back*(O*back.')*R.R;
apart = apart & coupled_(R, base);
q.near = lost > .001 || any(apart(:));
end
