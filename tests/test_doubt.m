function test_doubt()
%TEST_DOUBT Version 2.1: doubt, bounded weights, message, cut intervals.
% cases3.csv is shared by all ports: inputs and results of 71 calls, one value
% per line (k: earlier table, i: row, j: column). Called by TEST_MIGRAS.
old = path;
cleanup = onCleanup(@() path(old)); %#ok<NASGU>
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
addpath(fileparts(here), fullfile(root, 'mtmpinvi'), ...
        fullfile(root, 'mtmpinvl2'), fullfile(root, 'mclspl2'));
saved = read_(fullfile(here, 'cases3.csv'));
assert(numel(saved) == 71);
cases_(saved);
average_();
errors_(saved);
shares_();
inputs_(saved);
bounded_();
message_();
intervals_();
fprintf('migras: version 2.1 reproduces %d saved cases.\n', numel(saved));
end

function saved = read_(file)
fid = fopen(file);
fgetl(fid);
d = textscan(fid, '%s %s %f %f %f %f', 'Delimiter', ',', ...
             'TreatAsEmpty', {'NaN'});
fclose(fid);
names = unique(d{1}, 'stable');
saved = struct('name', names, 'args', [], 'out', []);
for q = 1:numel(names)
    at = strcmp(d{1}, names{q});
    a = {'gras_tolerance', 1e-12, 'gras_iterations', 20000};
    out = struct();
    for name = unique(d{2}(at), 'stable').'
        i = find(at & strcmp(d{2}, name{1}));
        if strncmp(name{1}, 'out_', 4)
            out.(name{1}(5:end)) = table_(d, i);
        elseif strncmp(name{1}, 'note_', 5)
            out.(name{1}) = table_(d, i);
        elseif any(strcmp(name{1}, {'gls', 'bounded'}))
            a = [a, {'reports', name{1}}]; %#ok<AGROW>
        elseif strcmp(name{1}, 'history')
            v = {};
            for k = unique(d{3}(i)).'
                v{end+1} = table_(d, i(d{3}(i) == k)); %#ok<AGROW>
            end
            a = [a, {'history', v}]; %#ok<AGROW>
        else
            a = [a, {name{1}, table_(d, i)}]; %#ok<AGROW>
        end
    end
    saved(q).args = a;
    saved(q).out = out;
end
end

function m = table_(d, i)
m = NaN(max(d{4}(i)), max(d{5}(i)));
m(sub2ind(size(m), d{4}(i), d{5}(i))) = d{6}(i);
end

function a = args_(saved, name)
% Arguments of a saved case without doubt.
a = saved(strcmp({saved.name}, name)).args;
k = find(strcmp(a(1:2:end), 'doubt'));
a(2*k-1:2*k) = [];
end

function near_(a, b, tol, text)
a = double(a(:));
b = double(b(:));
k = ~isnan(b);
assert(isequal(isnan(a), ~k), '%s: other cells are missing.', text);
gap = max([abs(a(k) - b(k)); 0])/max([abs(b(k)); 1e-3]);
assert(gap <= tol, '%s: relative difference %g.', text, gap);
end

function same_(f, g)
% Exactly the same results.
for name = {'x', 'se', 'lower', 'upper'}
    a = f.(name{1});
    b = g.(name{1});
    assert(isequal(isnan(a), isnan(b)) && isequal(a(~isnan(a)), b(~isnan(b))));
end
end

function k = named_(f, text)
% The numbers of the subtotals in the note with this text, 0 without it. A note
% has to name a subtotal: there is no subtotal 0.
k = 0;
for note = reshape(f.reconcile.notes, 1, [])
    if ~isempty(strfind(note{1}, text)) %#ok<STREMP>
        part = regexp(note{1}, ['(for subtotal |above 50%\): )' ...
                                '([1-9][0-9, ]*)'], 'tokens', 'once');
        k = sscanf(part{end}, '%d,').';
        return
    end
end
end

function k = far_(f)
k = named_(f, 'disagree more than the standard errors allow');
end

function k = doubtful_(f)
k = named_(f, 'doubtful subtotals');
end

function cases_(saved)
for s = saved.'
    f = igras(s.args{:});
    for name = fieldnames(s.out).'
        text = [s.name ' ' name{1}];
        v = s.out.(name{1});
        k = [find(name{1} == '_', 1), 0];
        if strcmp(name{1}, 'x')
            near_(f.x, v, 1e-9, text);
        elseif strcmp(name{1}, 'seed')
            near_(f.x_seed, v, 1e-9, text);
        elseif strcmp(name{1}, 'note_far')
            assert(isequal(far_(f), v(:).'), '%s: another note.', text);
        elseif strcmp(name{1}, 'note_doubtful')
            assert(isequal(doubtful_(f), v(:).'), '%s: another note.', text);
        elseif any(strcmp(name{1}, {'se', 'lower', 'upper'}))
            near_(f.(name{1}), v, 1e-6, text);
        elseif k(1)
            near_(f.reconcile.(name{1}(1:k(1)-1)).(name{1}(k(1)+1:end)), ...
                  v, 1e-6, text);
        else
            near_(f.reconcile.(name{1}), v, 1e-6, text);
        end
    end
end
end

function f = hand_(value, se, varargin)
% A 4 x 4 table of 100, one earlier table, and the sum of a block of 2 x 2 cells
% reported once or several times with the standard errors se.
sub = zeros(numel(value), 16);
sub(:,[1 2 5 6]) = 1;
f = square_(sub, value, se, varargin{:});
end

function f = square_(sub, value, se, varargin)
A = 100*ones(4);
P = [1; -1; 1; -1]*[1 -1 -1 1] + [1; 1; -1; -1]*[1 1 -1 -1];
f = igras('b_row', 400*ones(4, 1), 'b_col', 400*ones(1, 4), 'ival', A, ...
          'history', {A + 6*P}, 'sub', sub, 'b_sub', value, 'se_sub', se, ...
          varargin{:});
end

function s = subtotals_(varargin)
f = hand_(varargin{:});
s = f.reconcile.subtotals;
end

function g = before_()
% Variance of the sum before its subtotal is used, from a precise report.
s = subtotals_(401, 1, 'reports', 'gls');
z = s.estimate - 400;
g = z/(1 - z);
end

function average_()
% The option is the average of its explanations. g: variance of the sum for the
% weights, wide: that of its errors, from a useless report.
g = before_();
s = subtotals_(401, 1e7);
wide = s.se^2;
for value = {410, 420, 430, 440, 460, 500, [430 430], [440 440], ...
             [440 400], [440 360], [420 430 460]}
    v = value{1}(:);
    for se = {4, 1, [2; 5; 9]}
        e = se{1}(1:min(end, numel(v)));
        old = subtotals_(v, e);
        e = e.*ones(numel(v), 1);
        for share = [.02 .2 .05; .02 .2 .3]
            [p, center, spread] = by_hand_(v, e, share, g, wide);
            new = subtotals_(v, e, 'doubt', share);
            % The table is that of the choice, only the errors change.
            assert(isequal(new.estimate, old.estimate));
            near_(new.se, sqrt(spread + (400 + center - old.estimate).^2), ...
                  1e-9, 'average, se');
            near_(new.p_report, p(1:end-1), 1e-9, 'average, p_report');
            near_(new.p_table, repmat(p(end), numel(v), 1), 1e-9, ...
                  'average, p_table');
        end
    end
end
end

function [p, center, spread] = by_hand_(value, se, share, g, wide)
n = numel(value);
d = value - 400;
jump = 99*(g + 1/mean(1./se.^2));
% Table and report of the same sum are never both wrong.
flags = mod(floor((0:2^(n + 1)-1).'./2.^(0:n)), 2);
flags = flags(~(flags(:,end) & any(flags(:,1:n), 2)),:);
prior = [repmat(share(1), 1, n), share(2)];
l = zeros(size(flags, 1), 1);
m = l;
v = l;
for i = 1:numel(l)
    own = se.^2 + jump*flags(i,1:n).';
    more = jump*flags(i,end);
    S = g + more + diag(own);
    K = (g + more)*sum(inv(S), 1);
    q = prior;
    q(flags(i,:) == 0) = 1 - prior(flags(i,:) == 0);
    l(i) = sum(log(q)) - (log(det(S)) + d.'*(S\d))/2;
    m(i) = K*d;
    v(i) = (1 - sum(K))^2*(wide + more) + K.^2*own;
end
w = exp(l - max(l)).';
w = w/sum(w);
p = (w*flags).';
center = w*m;
spread = w*(v + m.^2) - center^2;
end

function errors_(saved)
% doubt changes only the standard errors.
a = args_(saved, 'gross');
f = igras(a{:}, 'doubt', true);
g = igras(a{:});
assert(isequal(f.x, g.x) && isempty(g.reconcile.doubt));
assert(isequal(f.reconcile.doubt, [.02 .02]) && ~isequal(f.se, g.se));
assert(~isfield(g.reconcile.subtotals, 'p_report'));
for name = {'estimate', 'change', 'weight'}
    near_(f.reconcile.subtotals.(name{1}), ...
          g.reconcile.subtotals.(name{1}), 0, name{1});
end
for doubt = {.02, [.02 .02], [.02; .02]}
    same_(igras(a{:}, 'doubt', doubt{1}), f);
end
for doubt = {false, 0, [0 0], []}
    same_(igras(a{:}, 'doubt', doubt{1}), g);
end
end

function shares_()
% A prior share of zero rules an explanation out.
s = subtotals_(500, 4, 'doubt', [.05 0]);
assert(s.p_table == 0 && s.p_report > .99);
s = subtotals_(500, 4, 'doubt', [0 .05]);
assert(s.p_report == 0 && s.p_table > .99);
% Both zero: the option is off.
f = hand_(500, 4, 'doubt', [0 0]);
g = hand_(500, 4);
same_(f, g);
assert(isequal(f.reconcile.notes, g.reconcile.notes));
assert(isequal(fieldnames(f.reconcile.subtotals), ...
               fieldnames(g.reconcile.subtotals)));
end

function inputs_(saved)
% Wrong values are explained.
a = args_(saved, 'usual');
for bad = {NaN, 'yes', '0.02', [true false], -.1, .51, 1, [.1 .1 .1], {.1}, ...
           struct('a', .1), Inf, 1i, [.1 NaN]}
    fails_(@() igras(a{:}, 'doubt', bad{1}), ['doubt must be true, false, ' ...
           'or one or two numbers from 0 to 0.5']);
end
fails_(@() igras(a{:}, 'reports', 'best'), ...
       'reports must be ''huber'', ''gls'' or ''bounded''');
fails_(@() hand_(repmat(410, 1, 11), 4, 'doubt', true), ...
       'more than 10 subtotals report the same sum');
hand_(repmat(410, 1, 10), 4, 'doubt', true);
% ... also beside the reports of other sums
for name = {'sub', 'b_sub', 'se_sub'}
    k = 2*find(strcmp(a(1:2:end), name{1}));
    a{k} = a{k}([ones(1, 11) 2 3],:);
end
fails_(@() igras(a{:}, 'doubt', true), ...
       'more than 10 subtotals report the same sum');
% The largest share that is allowed
f = hand_(410, 4, 'doubt', .5);
assert(isequal(f.reconcile.doubt, [.5 .5]));
% Without an uncertain subtotal there is nothing to doubt.
for name = {'no_subtotal', 'only_exact'}
    a = args_(saved, name{1});
    f = igras(a{:}, 'doubt', [.05 0]);
    assert(any(~cellfun('isempty', strfind(f.reconcile.notes, ...
                                           'nothing was changed'))));
    assert(isequal(f.reconcile.doubt, [.05 0]));
end
end

function bounded_()
% The force of a subtotal is at most limit/s with limit = min(1.345,
% 1.96 s sqrt(h)), where h is its own element of the inverse of all variances.
% All cells are equal, so that the covariance matrix V of the table is known.
C = eye(4) - 1/4;
V = 72*kron(C, C);
factors = [1 1.02 .9 1.1 .97];
errors = [1 3 8 20 .5];
smaller = 0;
for k = 1:40
    L = zeros(5, 16);
    s = zeros(5, 1);
    b = s;
    for m = 1:5
        L(m,:) = bitget(mod(7919*k + 20011*m, 65535) + 1, 1:16);
        s(m) = errors(1 + mod(k + 3*m, 5));
        b(m) = 100*sum(L(m,:))*factors(1 + mod(k*m + m, 5));
    end
    f = square_(L, b, s, 'reports', 'bounded');
    assert(abs(f.reconcile.phi/.72 - 1) < 1e-12 && f.reconcile.held == 0);
    x = reshape(f.x.', [], 1);
    limit = min(1.345, 1.96*s.*sqrt(diag(inv(L*V*L.' + diag(s.^2)))));
    smaller = smaller + sum(limit < 1.344);
    r = (b - L*x)./s;
    near_(x, 100 + V*(L.'*(min(max(r, -limit), limit)./s)), 1e-7, 'bounded');
    near_(f.reconcile.subtotals.weight, min(1, limit./abs(r)), 1e-7, ...
          'bounded, weights');
end
assert(smaller > 40);
end

function message_()
% One subtotal: the limit of the message is d^2/(g + s^2) = 3.84.
g = before_();
edge = sqrt(3.84*(g + 16));
assert(isequal(far_(hand_(400 + .999*edge, 4)), 0));
assert(isequal(far_(hand_(400 + 1.001*edge, 4)), 1));
assert(isequal(far_(hand_(400 - 1.001*edge, 4)), 1));
for reports = {'huber', 'gls', 'bounded'}
    assert(isequal(far_(hand_([400 480], 4, 'reports', reports{1})), 2));
end
% An exact subtotal counts, too.
assert(isequal(far_(hand_(400 + 1.001*sqrt(3.84*g), 0)), 1));
end

function intervals_()
% Intervals of the cells do not cross a known sign. A table that changed a lot
% since the earlier one has wide intervals.
x = [20 90 -40; 10 -45 100; -4 12 15];
change = [.4 1.6 1.5; 1.9 .5 .7; 1.8 .6 1.7];
a = {'b_row', 1.1*sum(x, 2), 'b_col', 1.1*sum(x, 1), 'ival', x, ...
     'history', {change.*x}, 'level', .9};
f = igras(a{:});
wide = sqrt(2)*erfinv(.9)*f.se;
up = f.x > 0;
assert(any(up(:) & f.x(:) < wide(:)) && any(~up(:) & -f.x(:) < wide(:)));
assert(any(abs(f.x(:)) > wide(:)));
low = f.x - wide;
low(up) = max(low(up), 0);
high = f.x + wide;
high(~up) = min(high(~up), 0);
near_(f.lower, low, 1e-12, 'lower');
near_(f.upper, high, 1e-12, 'upper');
% Totals and subtotals can be of either sign.
q = f.reconcile.rows;
near_(q.upper - q.estimate, q.estimate - q.lower, 1e-12, 'interval, rows');
% The bounds of the user hold as well (row by row, a pair per cell).
low = f.x - .5*wide;
high = f.x + .7*wide;
g = igras(a{:}, 'bounds', [reshape(low.', [], 1), reshape(high.', [], 1)]);
near_(g.x, f.x, 1e-9, 'inside the bounds');
near_(g.lower, max(f.lower, low), 1e-9, 'lower, bounds');
near_(g.upper, min(f.upper, high), 1e-9, 'upper, bounds');
end

function fails_(fn, text)
try
    fn();
catch err
    if ~strcmp(err.identifier, 'migras:input') || ...
            isempty(strfind(err.message, text)) %#ok<STREMP>
        rethrow(err);
    end
    return
end
error('Expected migras:input (%s).', text);
end
