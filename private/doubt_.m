function q = doubt_(G, s, Y, on, h, share, N)
% Option doubt of igras: which figure is wrong if a subtotal and the table
% disagree?
%
% A sum of cells with uncertain subtotals has several figures: its reports and
% the value of the table after step 3 (given the exact subtotals). Each of them
% can be wrong, with a small prior probability. A wrong figure has one more
% error; its variance is 99 times that of the difference between report and
% table, g + s^2. Each figure has a flag, 1 if it is wrong. Reports of the same
% sum share the flag of the table. A report and the value of the table are not
% wrong at the same time, so a sum with one report has three states. A pattern
% is a state for every sum. It leads to a table as in step 4, and the result is
% the mean of these tables, weighted by the probabilities of the patterns.
%
% Y Y' is the inverse of the covariance matrix of the gaps of the subtotals if
% all figures are right, and K the gain. C shows what the errors of the flags
% (variance 1) add to the gaps. With M = C'Y Y'C and v = C'Y Y'gap, rows and
% columns of the flags that are set, these errors have the covariance matrix
% O = (I + M)^-1 and the mean a = O v. The log weight of the pattern is
%     sum(log odds) - log|I + M|/2 + v'a/2,
% and the gaps change by coef*a: coef is minus the additional standard error
% for a report, and this standard error times s^2/g for the value of the table.
%   on     - numbers of the subtotals that can be judged
%   G, s   - covariance matrix of their sums, standard errors of their reports
%   Y, h   - Y as above (all subtotals), h = Y'gap
%   share  - prior probabilities of a wrong report and a wrong table value
%   N      - covariance matrices of the errors of all gaps, one per source; the
%            last one is that of the reports
% The result is that of average_() and R = C'Y Y' with the flags of model_().
D = model_(G, s, Y(on,:), h, share);
R = (Y*D.X).';
for i = 1:numel(N), N{i} = R*N{i}*R.'; end
N{end} = N{end} + eye(size(R, 1));
q = average_(D, N);
q.R = R;
for name = {'at', 'coef', 'more', 'sum', 'reports', 'tables'}
    q.(name{1}) = D.(name{1});
end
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

function D = model_(G, s, Y, h, share)
% Flags and states. Y: rows of these subtotals.
m = numel(s);
g = diag(G);
% The same sum, or sums that exact information ties together
[~, sums] = max(abs(G) > (1 - 1e-9)*sqrt(g*g.'), [], 2);
[sums, ~, of] = unique(sums);
sums = sums(:);
of = of(:);
count = accumarray(of, 1);
if max(count) > 10
    error('migras:input', ['doubt: more than 10 subtotals report the same ' ...
          'sum of cells.']);
end
% Additional standard error of a wrong figure: the same for the reports of a
% sum and for its value in the table
count = count./accumarray(of, g./s.^2);
more = sqrt(99*g.*(1 + count(of)));
number = numel(sums);
reports = m*(share(1) > 0);
tables = number*(share(2) > 0);
own = reshape(1:reports, [], 1);
its = reshape(sums(1:tables), [], 1);
at = [own; its];
X = diag(more);
X = Y.'*[X(:,own), G(:,its).*(more(its)./g(its)).'];
hat = G*(Y*Y.');
flags = cell(number, 1);
states = flags;
member = zeros(numel(at), number);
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
    member(i,j) = 1;
    sum_ = [sum_; repmat(j, size(x, 1), 1)]; %#ok<AGROW>
    state = [state; (1:size(x, 1)).']; %#ok<AGROW>
end
n = cellfun(@(x) size(x, 1), states);
% size, start: number of states of a sum and place of the first one but one in
% the list of all states, whose sums and numbers are of and no. effect: change
% of the sums by the errors of the flags, rest: variances of the sums if all
% figures are right
D = struct('M', X.'*X, 'v', X.'*h, ...
           'odds', [repmat(log(share(1)/(1 - share(1))), reports, 1); ...
                    repmat(log(share(2)/(1 - share(2))), tables, 1)], ...
           'flags', {flags}, 'states', {states}, 'size', n, ...
           'start', cumsum(n) - n, 'of', sum_, 'no', state, ...
           'member', member, 'effect', hat(:,at).*[-more(own); ...
           s(its).^2.*more(its)./g(its)].', 'rest', s.^2.*diag(hat), ...
           'X', X, 'at', at, 'coef', [-more(own); ...
           s(its).^2.*more(its)./g(its)], 'more', more, 'sum', of, ...
           'reports', reports, 'tables', tables);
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

function c = pattern_(D, base, to, on)
% The pattern with the states to of the sums on, the others as in base.
if nargin < 4, on = (1:numel(to)).'; end
c = changed_(base, vertcat(base.sets{D.start(on) + to}));
end

function x = every_(D, base, on)
% All patterns of the sums on; the state of the first one runs fastest.
n = D.size(on);
step = cumprod([1; n(1:end-1)]);
x = cell(prod(n), 1);
for i = 1:numel(x)
    x{i} = pattern_(D, base, mod(floor((i - 1)./step), n) + 1, on);
end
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
    [j, i] = find(tril(linked.', -1));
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

function out = window_(D, found, on)
% Patterns of the sums on that count, the other sums as in the base. From the
% known ones all changes of one sum are looked at, first from patterns with at
% least 1/10 of the largest weight, then 1/100 and so on, until there are 4096.
base = found.base;
inside = false(numel(D.size), 1);
inside(on) = true;
known = base.at(on).';
for to = found.ends
    if all(inside(to{1} ~= base.at))
        known(end+1,:) = to{1}(on); %#ok<AGROW>
    end
end
for q = 1:numel(found.two)
    ij = found.pairs(q,:);
    if ~all(inside(ij)), continue; end
    for r = find(logs_(found.two{q}) >= log(1e-8)).'
        [i, j] = ind2sub(D.size(ij).', r);
        to = put_(base.at, ij, [i j]);
        known(end+1,:) = to(on); %#ok<AGROW>
    end
end
known = once_(known);
out = cell(size(known, 1), 1);
for r = 1:numel(out), out{r} = pattern_(D, base, known(r,:).', on); end
l = logs_(out);
new = true(size(l));
% All changes of one sum: column by column in a list of patterns, one per row
[here, which] = ismember(D.of, on);
no = D.no(here);
place = (1:numel(no)).' + (which(here) - 1)*numel(no);
for cut = 1:8
    while true
        now = find(new & l >= max(l) + log(10^-cut));
        if isempty(now), break; end
        new(now) = false;
        more = cell(numel(now), 1);
        for r = 1:numel(now)
            more{r} = put_(repmat(known(now(r),:), numel(no), 1), place, no);
        end
        more = once_(vertcat(more{:}));
        more = more(~ismember(more, known, 'rows'),:);
        if size(known, 1) + size(more, 1) > 4096, return; end
        next = cell(size(more, 1), 1);
        for r = 1:numel(next)
            next{r} = pattern_(D, base, more(r,:).', on);
        end
        known = [known; more]; %#ok<AGROW>
        out = [out; next]; %#ok<AGROW>
        l = [l; logs_(next)]; %#ok<AGROW>
        new = [new; true(numel(next), 1)]; %#ok<AGROW>
    end
end
end

function x = once_(x)
% The different rows of x in their order.
[~, i] = unique(x, 'rows', 'first');
x = x(sort(i),:);
end

function m = most_(e, v)
% Largest change e of a sum: v is its variance.
m = max(max(abs(e(:,1))./sqrt(v)), max(abs(e(:,2))./(2*v)));
end

function [base, use] = groups_(D)
% Patterns for the averages with their probabilities, counted several times.
% Up to 4096 patterns are all added up. Otherwise the sums are divided into
% groups. The link of two sums is the largest difference between their joint
% result, the others as in the base, and that of the two one by one:
% probability, mean of a sum (in standard errors), standard error (relative).
% Links above 0.01 lead to one group. Within a group the patterns are added up,
% all of them (up to 256) or those that count. The changes that the groups
% bring are added; two sums of different groups add what they change together
% beyond the two one by one.
number = numel(D.size);
if sum(log(D.size)) <= log(4096) + 1e-9
    base = base_(D, ones(number, 1));
    x = every_(D, base, (1:number).');
    use = {x, chance_(x), 1};
    return
end
found = search_(D);
base = found.base;
pairs = found.pairs;
two = found.two;
one = cell(number, 1);
p1 = one;
e1 = one;
for j = 1:number
    one{j} = found.one(D.start(j) + (1:D.size(j)));
    p1{j} = chance_(one{j});
    e1{j} = moved_(base, one{j}, p1{j});
end
p2 = cellfun(@chance_, two, 'UniformOutput', false);
link = zeros(numel(two), 1);
for q = 1:numel(two)
    i = pairs(q,1);
    j = pairs(q,2);
    e = moved_(base, two{q}, p2{q});
    p = p1{i}*p1{j}.';
    link(q) = max(sum(abs(p2{q} - p(:)))/2, ...
                  most_(e - e1{i} - e1{j}, base.rest + e(:,2)));
end
for to = found.ends
    x = pattern_(D, base, to{1});
    p = 1/(1 + exp(-x.l));
    e = moved_(base, {x}, p);
    on = to{1} ~= base.at;
    q = on(pairs(:,1)) & on(pairs(:,2));
    link(q) = max(link(q), max(p, most_(e, base.rest + e(:,2))));
end
group = (1:number).';
room = log(D.size);
for q = find(link > .01).'
    ij = sort(group(pairs(q,:)));
    if ij(1) ~= ij(2)
        group(group == ij(2)) = ij(1);
        room(ij(1)) = room(ij(1)) + room(ij(2));
    end
end
use = cell(0, 3);
for k = unique(group).'
    on = find(group == k);
    if numel(on) == 1
        x = one{k};
    elseif room(k) <= log(256) + 1e-9
        x = every_(D, base, on);
    else
        x = window_(D, found, on);
    end
    use(end+1,:) = {x, chance_(x), 1}; %#ok<AGROW>
end
times = zeros(number, 1);
for q = find(link > 1e-6 & group(pairs(:,1)) ~= group(pairs(:,2))).'
    use(end+1,:) = {two{q}, p2{q}, 1}; %#ok<AGROW>
    times(pairs(q,:)) = times(pairs(q,:)) + 1;
end
for j = find(times).'
    use(end+1,:) = {one{j}, p1{j}, -times(j)}; %#ok<AGROW>
end
end

function q = average_(D, H)
% Averages over the patterns: probability p and mean error a of every flag,
% mean O of the covariance matrices, and for every matrix h of H the mean A of
% O h O, to the last one of which the covariance matrix of a between the
% patterns is added.
[base, use] = groups_(D);
n = numel(D.v);
O = base.O;
back = base.back;
p = zeros(n, 1);
center = p;
N = zeros(n);
between = N;
A = repmat({N}, size(H));
near = cellfun(@(h) back.'*h*back, H, 'UniformOutput', false);
for k = 1:size(use, 1)
    [x, chance, times] = use{k,:};
    first = zeros(n, 1);
    for r = find(chance > 1e-12).'
        c = x{r};
        U = c.U;
        if isempty(U), continue; end
        w = times*chance(r);
        p(U) = p(U) + w;
        center(U) = center(U) + w*c.b;
        first(U) = first(U) + chance(r)*c.b;
        N(U,U) = N(U,U) + w*c.N;
        between(U,U) = between(U,U) + w*(c.b*c.b.');
        for i = 1:numel(H)
            A{i}(U,U) = A{i}(U,U) + w*(c.N*near{i}(U,U)*c.N);
        end
    end
    between = between - times*(first*first.');
end
for i = 1:numel(H)
    side = O*H{i}*back*N*back.';
    A{i} = O*H{i}*O + side + side.' + back*A{i}*back.';
end
A{end} = A{end} + back*between*back.';
p(base.z == 1) = 1 - p(base.z == 1);
q = struct('p', min(max(p, 0), 1), 'a', base.a + back*center, ...
           'O', O + back*N*back.', 'A', {A});
end
