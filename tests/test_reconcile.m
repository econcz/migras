function test_reconcile()
%TEST_RECONCILE Version 2.0: older totals, uncertain totals, subtotals, errors.
% reconciliation.csv contains the inputs and results of 28 calls, one value
% per line (k: earlier table, i: row, j: column). Called by TEST_MIGRAS.
old = path;
cleanup = onCleanup(@() path(old)); %#ok<NASGU>
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
addpath(fileparts(here), fullfile(root, 'mtmpinvi'), ...
        fullfile(root, 'mtmpinvl2'), fullfile(root, 'mclspl2'));
saved = read_(fullfile(here, 'reconciliation.csv'));
cases_(saved);
versions_(saved);
noise_(saved);
information_(saved);
rounding_(saved);
invariance_(saved);
one_law_();
weights_(saved);
sides_(saved);
inputs_(saved);
fprintf('migras: version 2.0 reproduces %d saved cases.\n', numel(saved));
end

function saved = read_(file)
fid = fopen(file);
fgetl(fid);
d = textscan(fid, '%s %s %f %f %f %f', 'Delimiter', ',', ...
             'TreatAsEmpty', {'NaN'});
fclose(fid);
flags = {'gls', {'reports', 'gls'}; 'rescale', {'conflict', 'rescale'}; ...
         'no_impute', {'impute', false}; ...
         'exact_diagonal', {'zero_diagonal', 'exact'}; ...
         'tmpinvi_r1_alpha1', {'r', 1, 'alpha', 1}};
names = unique(d{1}, 'stable');
saved = struct('name', names, 'args', [], 'out', []);
for q = 1:numel(names)
    at = strcmp(d{1}, names{q});
    a = {'gras_tolerance', 1e-12, 'gras_iterations', 20000};
    out = struct();
    for name = unique(d{2}(at), 'stable').'
        i = find(at & strcmp(d{2}, name{1}));
        v = table_(d, i);
        flag = strcmp(flags(:,1), name{1});
        if strncmp(name{1}, 'out_', 4)
            out.(name{1}(5:end)) = v;
        elseif any(flag)
            a = [a, flags{flag,2}]; %#ok<AGROW>
        elseif strcmp(name{1}, 'history')
            v = {};
            for k = unique(d{3}(i)).'
                v{end+1} = table_(d, i(d{3}(i) == k)); %#ok<AGROW>
            end
            a = [a, {'history', v}]; %#ok<AGROW>
        else
            a = [a, {name{1}, v}]; %#ok<AGROW>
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

function a = args_(saved, name, varargin)
% Arguments of a saved case with some of them replaced.
a = saved(strcmp({saved.name}, name)).args;
for k = 1:2:numel(varargin)
    at = find(strcmp(a(1:2:end), varargin{k}));
    if isempty(at)
        a = [a, varargin(k:k+1)]; %#ok<AGROW>
    else
        a{2*at} = varargin{k+1};
    end
end
end

function v = value_(a, name)
v = a{2*find(strcmp(a(1:2:end), name))};
end

function near_(a, b, tol, text)
a = double(a(:));
b = double(b(:));
k = ~isnan(b);
assert(isequal(isnan(a), ~k), '%s: other cells are missing.', text);
gap = max([abs(a(k) - b(k)); 0])/max([abs(b(k)); 1e-3]);
assert(gap <= tol, '%s: relative difference %g.', text, gap);
end

function cases_(saved)
for s = saved.'
    f = igras(s.args{:});
    near_(f.x, s.out.x, 1e-9, [s.name ' x']);
    near_(f.x_seed, s.out.seed, 1e-9, [s.name ' x_seed']);
    if strncmp(s.name, 'version1', 8)
        assert(~isfield(f, 'reconcile') && ~isfield(f, 'se'));
        continue
    end
    assert(isequal(f.x == 0, s.out.x == 0), '%s: other zero cells.', s.name);
    for name = fieldnames(s.out).'
        part = strsplit(name{1}, '_');
        if any(strcmp(name{1}, {'x', 'seed'}))
            continue
        elseif any(strcmp(name{1}, {'se', 'lower', 'upper'}))
            v = f.(name{1});
        elseif numel(part) == 2
            v = f.reconcile.(part{1}).(part{2});
        else
            v = f.reconcile.(name{1});
        end
        near_(v, s.out.(name{1}), 1e-8, [s.name ' ' name{1}]);
    end
end
end

function versions_(saved)
% Without a new option the results and fields are those of version 1.0.
a = args_(saved, 'version1_tmpinvi');
f = igras(a{:});
g = igras(a{:}, 'reports', 'gls', 'level', .5, 'doubt', true);
assert(isequal(g.x, f.x) && isequal(fieldnames(g), fieldnames(f)));
end

function noise_(saved)
% Rounding noise of the first stage is zero. Before, its sign decided
% whether this call was solved.
a = args_(saved, 'version1_rounding_noise');
f = igras(a{:});
zero = value_(a, 'ival') == 0;
assert(isequal(f.x_seed == 0, zero) && isequal(f.x == 0, zero));
end

function information_(saved)
% Signs, zeros and exact information are kept.
for name = {'negative_cells', 'empty_lines', 'zero_diagonal', 'cell_limit'}
    a = args_(saved, name{1});
    f = igras(a{:});
    assert(isequal(sign(f.x), sign(f.x_seed)));
end
a = args_(saved, 'exact_subtotals');
f = igras(a{:});
near_(sum(f.x, 2), value_(a, 'b_row'), 1e-10, 'exact rows');
near_(sum(f.x, 1), value_(a, 'b_col'), 1e-10, 'exact columns');
near_(value_(a, 'sub')*reshape(f.x.', [], 1), value_(a, 'b_sub'), 1e-10, ...
      'exact subtotals');
b = args_(saved, 'user_bounds');
a = args_(saved, 'exact_totals');
f = igras(a{:}, 'b_sub', value_(b, 'b_sub'), 'se_sub', ...
          value_(b, 'se_sub'), 'sub', value_(b, 'sub'));
near_(sum(f.x, 2), value_(a, 'b_row'), 1e-10, 'exact rows, subtotals');
assert(all(f.reconcile.rows.se == 0) && all(f.reconcile.cols.se == 0));
end

function rounding_(saved)
% Rounding noise decides nothing. Small errors are kept beside large cells.
a = args_(saved, 'rounded_totals');
f = igras(a{:});
r = f.reconcile;
v = [r.rows.se(:); r.cols.se(:); r.subtotals.se(:)];
assert(all(v > .2 & v < .3));
b = args_(saved, 'rounded_totals', 'se_row', [], 'se_col', []);
f = igras(b{:});
r = f.reconcile;
assert(all(r.rows.se == 0) && all(r.cols.se == 0));
% The first two of these subtotals determine each other.
near_(r.subtotals.se, .29./sqrt([2 2 1]), 1e-5, 'rounded subtotals');
% Earlier tables may predict the older one without error.
a = args_(saved, 'exact_history');
f = igras(a{:});
r = f.reconcile;
assert(r.a == 0 && r.b == 0);
assert(any(~cellfun('isempty', strfind(r.notes, ...
                    'phi was set to its lower limit'))));
% Contradictions of exact information are found.
a = args_(saved, 'exact_subtotals');
sub = value_(a, 'sub');
sub(2,:) = [zeros(1, 15) ones(1, 5)];
v = value_(a, 'b_sub');
rows = value_(a, 'b_row');
v(2) = 1.1*rows(4);
b = args_(saved, 'exact_subtotals', 'sub', sub, 'b_sub', v);
fails_(@() igras(b{:}), 'bounds', ['Exact subtotal 2 contradicts the ' ...
                                   'totals or the other exact subtotals']);
fails_(@() igras('b_row', [10 20 30], 'b_col', 61, 'ival', [9; 21; 29], ...
                 'se_col', 1, 'history', {[8; 20; 30]}, ...
                 'bounds', [NaN 5; NaN NaN; NaN NaN]), 'bounds', ...
       'No table meets the exact totals, exact subtotals and bounds');
end

function invariance_(saved)
% The order of the rows and columns and the units do not matter.
a = args_(saved, 'gross_error_huber');
f = igras(a{:});
p = [3 1 4 2];
q = [5 2 1 4 3];
cell_ = reshape(1:20, 5, 4).';
cell_ = reshape(cell_(p,q).', 1, []);
b = a;
for k = 1:2:numel(a)
    v = a{k+1};
    switch a{k}
        case 'ival', v = v(p,q);
        case 'history', v = cellfun(@(x) x(p,q), v, 'UniformOutput', false);
        case {'b_row', 'se_row', 'a_row'}, v = v(p);
        case {'b_col', 'se_col', 'a_col'}, v = v(q);
        case 'sub', v = v(:,cell_);
    end
    b{k+1} = v;
end
g = igras(b{:});
near_(g.x, f.x(p,q), 1e-9, 'order, x');
near_(g.se, f.se(p,q), 1e-9, 'order, se');
b = a;
for k = 1:2:numel(a)
    if strcmp(a{k}, 'history')
        b{k+1} = cellfun(@(x) 1000*x, a{k+1}, 'UniformOutput', false);
    elseif ~any(strcmp(a{k}, {'sub', 'gras_tolerance', 'gras_iterations'}))
        b{k+1} = 1000*a{k+1};
    end
end
g = igras(b{:});
near_(g.x/1000, f.x, 1e-9, 'units, x');
near_(g.se/1000, f.se, 1e-9, 'units, se');
end

function one_law_()
% More information never increases a standard error under 'gls' if both
% variance laws agree. All cells of F have the same size, so b = 0, and only
% the second of the two updates has an error, so a = phi.
F = 100*[1 1 -1 1; 1 1 1 1; 1 -1 1 1];
E = 10*[0 0 1 -1; -1 1 -1 1; 1 -1 0 0];
a = {'b_row', [200 400 200], 'b_col', [300 100 100 300], 'ival', F + E, ...
     'history', {F, F}, 'se_row', [5 8 6], 'se_col', [6 4 5 7], ...
     'reports', 'gls'};
f = igras(a{:});
q = f.reconcile;
assert(abs(q.a/q.phi - 1) < 1e-12 && q.b == 0, 'The two laws disagree.');
x = reshape(f.x.', [], 1);
s = [10 5 20];
for k = 1:20
    L = zeros(3, 12);
    for m = 1:3
        L(m,:) = bitget(mod(7919*k + 20011*m, 4095) + 1, 1:12);
    end
    before = errors_(f);
    for m = 1:3
        g = igras(a{:}, 'b_sub', L(1:m,:)*x, 'se_sub', s(1:m), ...
                  'sub', L(1:m,:));
        after = errors_(g);
        assert(all(after <= before + 1e-9), 'problem %d, subtotal %d.', k, m);
        before = after;
    end
end
end

function v = errors_(f)
v = [f.se(:); f.reconcile.rows.se(:); f.reconcile.cols.se(:)];
end

function weights_(saved)
% Final weights of the subtotals: min(1, 1.345/|e|).
a = args_(saved, 'gross_error_huber');
f = igras(a{:});
s = f.reconcile.subtotals;
assert(any(s.weight < 1) && f.reconcile.rounds > 1);
near_(s.weight, min(1, 1.345./abs(s.change)), 1e-5, 'weights');
f = igras(a{:}, 'reports', 'gls');
assert(all(f.reconcile.subtotals.weight == 1) && f.reconcile.rounds == 1);
end

function sides_(saved)
% A complete older table has its own totals.
a = args_(saved, 'noisy_totals');
f = igras(a{:});
v = value_(a, 'ival');
g = igras(a{:}, 'a_row', sum(v, 2), 'a_col', sum(v, 1));
assert(isequal(g.x, f.x));
fails_(@() igras(a{:}, 'a_row', 1.1*sum(v, 2), 'a_col', sum(v, 1)), ...
       'input', 'its sums differ');
% A cell that a total determines takes its sign from the total.
a = args_(saved, 'missing_cells');
tables = value_(a, 'history');
A = tables{3};
A(2,3) = -A(2,3);
v = A;
v(2,3) = NaN;
f = igras('b_row', sum(A, 2), 'b_col', sum(A, 1), 'ival', v, 'a_row', ...
          sum(A, 2), 'a_col', sum(A, 1), 'history', tables);
near_(f.x_seed, A, 1e-10, 'sign of a cell');
% One earlier table as a plain matrix; the notes name what is missing.
a = args_(saved, 'one_earlier_table');
f = igras(a{:});
b = args_(saved, 'one_earlier_table', 'history', tables{3});
g = igras(b{:});
assert(isequal(g.x, f.x) && f.reconcile.updates == 1);
assert(any(~cellfun('isempty', strfind(f.reconcile.notes, 'instead of 3'))));
end

function inputs_(saved)
% Wrong inputs are explained.
a = args_(saved, 'gross_error_huber');
tables = value_(a, 'history');
sub = value_(a, 'sub');
fails_(@() igras('b_row', [1 1], 'b_col', [1 1], 'ival', ones(2), ...
       'impute', false, 'level', 1.5), 'input', 'between 0 and 1');
for bad = {{'input', 'Subtotals need b_sub', 'sub', []}, ...
           {'input', 'need at least one earlier table', 'history', {}, ...
            'r', 1, 'alpha', 1}, ...
           {'input', 'nconsistent grand totals', 'se_row', 0, 'se_col', 0}, ...
           {'input', 'se_sub must not be negative', 'se_sub', -1}, ...
           {'input', 'one row per subtotal', 'sub', sub(:,2:end)}, ...
           {'input', 'between 0 and 1', 'level', 95}, ...
           {'input', 'between 0 and 1', 'level', [.9 .95]}, ...
           {'input', 'history{1} must be a complete', 'history', ...
            {tables{1}(2:end,:)}}, ...
           {'input', 'TMPinvi is not used here', 'alpha', 1}, ...
           {'input', 'a_col must hold 5 finite numbers', 'a_col', []}, ...
           {'support', 'cannot be updated to the older totals', 'a_row', ...
            1.01*value_(a, 'a_row')}, ...
           {'input', 'must have the same sign', 'b_row', ...
            -value_(a, 'b_row'), 'b_col', -value_(a, 'b_col')}, ...
           {'input', 'must be complete', 'impute', false}, ...
           {'bounds', 'contradict the sign', 'bounds', [NaN 0]}, ...
           {'input', 'needs missing cells', 'ival', tables{3}, ...
            'a_row', [], 'a_col', [], 'update', true}, ...
           {'input', 'reports must be', 'reports', 'ols'}, ...
           {'input', 'conflict must be', 'conflict', 'mean'}}
    b = args_(saved, 'gross_error_huber', bad{1}{3:end});
    fails_(@() igras(b{:}), bad{1}{1:2});
end
end

function fails_(fn, id, text)
try
    fn();
catch err
    if ~strcmp(err.identifier, ['migras:' id]) || ...
            isempty(strfind(err.message, text)) %#ok<STREMP>
        rethrow(err);
    end
    return
end
error('Expected migras:%s (%s).', id, text);
end
