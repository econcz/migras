function test_corrections()
%TEST_CORRECTIONS Version 2.0.2: corrections, rules cases.csv does not reach.
% cases2.csv is shared by all ports: inputs and results of 97 calls, one value
% per line (k: earlier table, i: row, j: column). Called by TEST_MIGRAS.
old = path;
cleanup = onCleanup(@() path(old)); %#ok<NASGU>
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
addpath(fileparts(here), fullfile(root, 'mtmpinvi'), ...
        fullfile(root, 'mtmpinvl2'), fullfile(root, 'mclspl2'));
saved = read_(fullfile(here, 'cases2.csv'));
assert(numel(saved) == 97);
cases_(saved);
balance_();
inputs_();
rules_();
precise_();
fprintf('migras: version 2.0.2 reproduces %d more cases.\n', numel(saved));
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
        elseif strcmp(name{1}, 'gls')
            a = [a, {'reports', 'gls'}]; %#ok<AGROW>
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

function near_(a, b, tol, text, least)
if nargin < 5, least = 1e-3; end
a = double(a(:));
b = double(b(:));
k = ~isnan(b);
assert(isequal(isnan(a), ~k), '%s: other cells are missing.', text);
gap = max([abs(a(k) - b(k)); 0])/max([abs(b(k)); least]);
assert(gap <= tol, '%s: relative difference %g.', text, gap);
end

function cases_(saved)
% The first stage warns if the lines of a table differ by many orders.
state = warning('off', 'all');
restore = onCleanup(@() warning(state)); %#ok<NASGU>
for s = saved.'
    f = igras(s.args{:});
    assert(isfield(f, 'reconcile') == ~strncmp(s.name, 'version1', 8));
    for name = fieldnames(s.out).'
        text = [s.name ' ' name{1}];
        part = strsplit(name{1}, '_');
        v = s.out.(name{1});
        if any(strcmp(name{1}, {'x', 'seed'}))
            if strcmp(name{1}, 'x'), w = f.x; else, w = f.x_seed; end
            near_(w, v, 1e-9, text);
            % The same cells are zero, and very small cells are not lost.
            assert(all(abs(w(:) - v(:)) <= .01*abs(v(:))), ...
                   '%s: other small cells.', text);
        elseif strcmp(name{1}, 'se')
            near_(f.se, v, 1e-6, text);
        elseif any(strcmp(name{1}, {'lower', 'upper'}))
            % The ends of the intervals are as exact as the standard errors.
            near_(f.(name{1}), v, 1e-6, text, max([s.out.se(:); 1e-3]));
        elseif numel(part) == 2
            near_(f.reconcile.(part{1}).(part{2}), v, 1e-6, text);
        else
            near_(f.reconcile.(name{1}), v, 1e-6, text);
        end
    end
end
end

function balance_()
% A total that is missed by its own size gets a warning, by half of it none.
state = warning('off', 'backtrace');
restore = onCleanup(@() warning(state)); %#ok<NASGU>
for small = [-1000 -999.5]
    x = [1000 small];
    for turned = [false true]
        lastwarn('');
        if turned
            igras_balance(x.', x, 1, 'tolerance', .01);
        else
            igras_balance(x, 1, x, 'tolerance', .01);
        end
        warned = ~isempty(strfind(lastwarn, ...
                                  'misses its target')); %#ok<STREMP>
        assert(warned == (small == -1000));
    end
end
% The warning names the line, here the first column.
lastwarn('');
igras_balance([1e-20 2e-20], 3e-20, [4e-21 2.6e-20]);
assert(~isempty(strfind(lastwarn, ...
                        'column 1 misses its target'))); %#ok<STREMP>
% Fixed cells do not count in the tolerance of their row and column.
x = [1e6 3 4; -1e6 6 5; 5.5 7 8];
r = [1e6+7.5 -1e6+11 20.5];
c = [6 16 17];
b = NaN(9, 2);
b([1 4],:) = [1e6 1e6; -1e6 -1e6];
g = igras_balance(x, r, c, 'tolerance', 1e-6, 'bounds', b);
assert(g.iterations >= 1 && g.col_error < 2e-5);
b = NaN(9, 2);
b([1 2],:) = [1e6 1e6; -1e6 -1e6];
g = igras_balance(x.', c, r, 'tolerance', 1e-6, 'bounds', b);
assert(g.iterations >= 1 && g.row_error < 2e-5);
% The errors of the rows and of the columns have their own names.
x = [10 20; 30 40];
r = [30.5 69.5];
c = [40.2 59.8];
g = igras_balance(x, r, c, 'tolerance', .05);
near_([g.row_error g.col_error], [.5 .2], 1e-9, 'errors');
f = igras('b_row', r, 'b_col', c, 'ival', x, 'impute', false, ...
          'gras_tolerance', .05);
near_([f.gras.row_error f.gras.col_error], [.5 .2], 1e-9, 'errors, igras');
end

function inputs_()
% Unusual inputs of the new options are used or explained.
x = reshape([10 20 30 40 15 25 35 5 12 22 32 42 9 19 29 39], 4, 4);
r = 1.1*sum(x, 2);
c = 1.1*sum(x, 1);
a = struct('b_row', r, 'b_col', c, 'ival', x, 'se_row', 1, 'se_col', 1);
a.history = {diag([.9 1 1.1 1])*x};
f = run_(a);
% One row or one column is a vector. In a matrix with several rows and columns
% the order of the cells would decide.
g = run_(a, 'b_row', r.', 'b_col', c.');
assert(isequal(g.x, f.x));
g = run_(a, 'update', 0, 'zero_diagonal', 0);
assert(isequal(g.x, f.x));
% The squares of the standard errors have to be numbers.
for s = [1e-100 1e100]
    g = run_(a, 'se_row', s);
    assert(all(isfinite(g.se(:))));
end
for bad = {{'b_row must be a vector', 'b_row', reshape(r, 2, 2)}, ...
           {'b_col must be a vector', 'b_col', reshape(c, 2, 2)}, ...
           {'se_row must be a vector', 'se_row', ones(2)}, ...
           {'a_row must be a vector', 'a_row', ...
            reshape(sum(x, 2), 2, 2), 'a_col', sum(x, 1)}, ...
           {'must not be empty', 'b_row', [], 'b_col', [], 'ival', [], ...
            'history', {}}, ...
           {'ero_diagonal must be', 'zero_diagonal', 'Exact'}, ...
           {'pdate must be true or false', 'update', 'yes'}, ...
           {'pdate must be true or false', 'update', 2}, ...
           {'pdate must be true or false', 'update', [true false]}, ...
           {'eports must be', 'reports', 'hub'}, ...
           {'onflict must be', 'conflict', 'rescal'}, ...
           {'b_sub must hold', 'b_sub', true, 'sub', ones(1, 16)}, ...
           {'must be 0 or between 1e-100 and 1e+100', 'se_row', 1e-101}, ...
           {'must be 0 or between 1e-100 and 1e+100', 'se_row', 1e101}}
    fails_(@() run_(a, bad{1}{2:end}), 'input', bad{1}{1});
end
for b = [-1e201 1e201]
    fails_(@() run_(a, 'b_sub', b, 'sub', ones(1, 16), 'se_sub', 1), ...
           'input', 'b_sub must be between -1e+200 and 1e+200');
end
% A very precise but wrong report cannot change an exact cell.
g = igras('b_row', [200 200], 'b_col', [200 200], 'ival', 100*ones(2), ...
          'history', {[106 94; 94 106]}, 'sub', [1 0 0 0; 1 0 0 0], ...
          'b_sub', [1e160 100], 'se_sub', [1e-100 0], 'reports', 'gls');
assert(abs(g.x(1,1) - 100) < 1e-8);
notes_(g, 'most of all for subtotal 1:');
% A trial outside the range of the computer cannot meet the bounds.
tiny = 1e-106*ones(2);
fails_(@() igras('b_row', sum(tiny, 2), 'b_col', sum(tiny, 1), ...
                 'ival', tiny, 'history', {tiny}, 'sub', [1 0 0 0], ...
                 'b_sub', 1e200, 'se_sub', 0), 'bounds', ...
       'No table meets the exact totals, exact subtotals and bounds');
% A zero row total fixes the other cell when one cell is at its bound.
mask = [1 0 1 1 0 1 0 0 0 0];
g = igras('b_row', [0 200 200 0 0], 'b_col', [500 -100], ...
          'ival', [100 -100; 100 100; 100 100; 100 -100; 100 -100], ...
          'history', {[105 -95; 95 105; 105 95; 105 -95; 95 -105]}, ...
          'se_row', [4 0 4 0 0], 'sub', [mask; mask; 1-mask], ...
          'b_sub', [412 367 65], 'se_sub', 1e-12, 'reports', 'bounded');
want = [83.5 -83.5; 100 100; 116.5 83.5; 100 -100; 100 -100];
assert(max(abs(g.x(:)-want(:))) < 1e-8);
% A redundant exact subtotal must not cost the small block its digits.
for p = [39 40 41 48 200]
    u = 2^-p;
    blocks = kron(diag([1 u]), ones(2));
    L = eye(16);
    L = L([1 1 11],:);
    L(1,11) = 1;
    b = 1.125*[1+u 1 u];
    for ix = {1:3, [3 1 2], [1 2 3 3]}
        g = igras('b_row', sum(blocks, 2), 'b_col', sum(blocks, 1), ...
                  'ival', blocks, 'history', {blocks}, 'sub', L(ix{1},:), ...
                  'b_sub', b(ix{1}), 'se_sub', 0, 'level', .9);
        assert(abs(g.x(1,1) - 1.125) < 1e-8);
        assert(abs(g.x(3,3)/u - 1.125) < 1e-8);
    end
end
% With update the known cells of data stay as they are in ival.
z = x;
z(2,3) = NaN;
older = {'ival', z, 'a_row', sum(x, 2), 'a_col', sum(x, 1)};
whole = run_(a, older{:});
kept = run_(a, older{:}, 'update', true);
assert(isequal(kept.x, whole.x) && isequal(whole.data, whole.x));
z(2,3) = whole.x(2,3);
assert(isequal(kept.data, z));
% The messages name the row or the column.
z = x;
z(3,:) = 0;
fails_(@() run_(a, 'ival', z, 'history', {z}, 'se_row', [1 1 0 1]), ...
       'support', 'row 3 has no free cell but a nonzero exact total');
z = x;
z(:,2) = 0;
fails_(@() run_(a, 'ival', z, 'history', {z}, 'se_col', [1 0 1 1]), ...
       'support', 'column 2 has no free cell but a nonzero exact total');
fails_(@() run_(a, 'b_row', r + (r(3) + 1)*[0; 0; -1; 1], ...
                'se_row', [1 1 0 1]), ...
       'support', 'row 3 cannot reach the total');
fails_(@() run_(a, 'b_col', c + (c(2) + 1)*[0 -1 1 0], ...
                'se_row', 0, 'se_col', [1 0 1 1]), ...
       'support', 'column 2 cannot reach the total');
z = x;
z(2,4) = 0;
for limits = [1 NaN; NaN -1]
    b = NaN(16, 2);
    b(8,:) = limits.';
    fails_(@() run_(a, 'ival', z, 'history', {z}, 'bounds', b), ...
           'bounds', 'ounds contradict the sign of a cell');
end
fails_(@() run_(a, 'history', {}, 'b_sub', 30, 'se_sub', 1, ...
                'sub', [1 1 zeros(1, 14)]), ...
       'input', 'need at least one earlier table');
% A total that is lost in the rounding of much larger ones is named.
x = 1e-3*ones(3);
x(1,1) = 1e13;
a = struct('b_row', sum(x, 2), 'b_col', sum(x, 1), 'ival', x, ...
           'se_row', 1e-4, 'se_col', 1e-4);
fails_(@() run_(a), '', 'is lost in the rounding of much larger totals');
end

function rules_()
% Rules of the manual that no saved case reaches.
x = reshape([10 20 30 40 15 25 35 5 12 22 32 42 9 19 29 39], 4, 4);
by = diag([.9 1 1.1 1]);
r = 1.1*sum(x, 2);
c = 1.1*sum(x, 1);
a = struct('b_row', r, 'b_col', c, 'ival', x, 'se_row', 1, 'se_col', 1);
a.history = {by*x};
% A bound of zero on the wrong side of a cell leaves no room for it.
z = x;
z(2,4) = -19;
signs = {'b_row', 1.1*sum(z, 2), 'b_col', 1.1*sum(z, 1), 'ival', z, ...
         'history', {by*z}};
f = run_(a, signs{:});
g = run_(a, signs{:}, 'bounds', limits_([1 0 NaN; 8 NaN 0]));
assert(max(abs(g.x(:)./f.x(:) - 1)) < 1e-12);
for wrong = [8 1; 0 NaN; NaN 0]
    fails_(@() run_(a, signs{:}, 'bounds', limits_(wrong.')), 'bounds', ...
           'ounds contradict the sign of a cell');
end
% Without an earlier table the size of the update errors is unknown: a subtotal
% or a bound that changes cells needs exact numbers.
sure = {'history', {}, 'se_row', 0, 'se_col', 0, 'b_sub', 30, ...
        'sub', [1 1 zeros(1, 14)]};
half = {'history', {}, 'se_row', .5, 'se_col', .5};
for bad = {[sure, {'se_sub', .5}], [sure, half], ...
           [half, {'bounds', limits_([1 NaN 9])}]}
    fails_(@() run_(a, bad{1}{:}), 'input', ...
           'need at least one earlier table');
end
f = run_(a, sure{:});
assert(abs(sum(f.x(1,1:2)) - 30) < 1e-9);
f = run_(a, half{:}, 'bounds', limits_([1 NaN 90]));
assert(f.reconcile.held == 0);
% A complete row or column must have its older total.
z = x;
z([1 3],1:2) = NaN;
part = {'ival', z, 'a_row', sum(x, 2), 'a_col', sum(x, 1)};
f = run_(a, part{:});
assert(all(isfinite(f.x(:))));
fails_(@() run_(a, part{:}, 'a_row', sum(x, 2) + [0; 5; 0; 0], ...
                'a_col', sum(x, 1) + [0 0 5 0]), ...
       '', 'disagree with the known cells of ival');
% The units of a table do not matter, also if the totals are rescaled.
unit = [1 1e-3];
for old = {a.history, {}}
    y = cell(1, 2);
    for k = 1:2
        older = cellfun(@(h) unit(k)*h, old{1}, 'UniformOutput', false);
        f = run_(a, 'b_row', unit(k)*r, 'b_col', 1.02*unit(k)*c, ...
                 'ival', unit(k)*x, 'history', older, 'se_row', 0, ...
                 'se_col', 0, 'conflict', 'rescale');
        y{k} = f.x/unit(k);
    end
    assert(max(abs(y{2}(:)./y{1}(:) - 1)) < 1e-12);
end
for k = 1:2
    f = run_(a, 'b_row', unit(k)*r, 'b_col', 1.02*unit(k)*c, ...
             'ival', unit(k)*z, 'history', {}, 'se_row', 0, ...
             'se_col', 0, 'conflict', 'rescale');
    y{k} = f.x/unit(k);
end
assert(max(abs(y{2}(:)./y{1}(:) - 1)) < 1e-6);
% The balancing step ends at 1e-10, after at most 1000 sweeps, if nothing else
% is said.
turned = {'b_row', sum(x, 1), 'b_col', sum(x, 2)};
f = run_(a, turned{:});
g = run_(a, turned{:}, 'gras_tolerance', 1e-10, 'gras_iterations', 1000);
assert(isequal(g.x, f.x));
g = run_(a, turned{:}, 'gras_tolerance', 1e-6);
assert(~isequal(g.x, f.x));
% Cells of one sign cannot add up to zero or to a total of the other sign.
fails_(@() run_(a, 'b_row', r + r(3)*[0; 0; -1; 1], 'se_row', [1 1 0 1]), ...
       'support', 'row 3 cannot reach the total 0 with');
z = diag([1 1 -1 1])*x;
gap = .5 - 1.1*sum(z(3,:));
fails_(@() run_(a, 'b_row', 1.1*sum(z, 2) + [0; 0; gap; 0], ...
                'b_col', 1.1*sum(z, 1) + gap/4, 'ival', z, ...
                'history', {by*z}, 'se_row', [1 1 0 1]), ...
       'support', 'row 3 cannot reach the total 0.5 with');
% The notes count the updates and the cells at a limit.
notes_(run_(a), 'rest on 1 earlier update instead of 3');
notes_(run_(a, 'history', {1.02*by*x, by*x}), ...
       'rest on 2 earlier updates instead of 3');
% Three are enough, and a table of zeros has no errors to learn from.
f = run_(a, 'history', {x, 1.02*by*x, by*x});
assert(f.reconcile.updates == 3);
assert(all(cellfun(@isempty, ...
                   strfind(f.reconcile.notes, 'instead of 3')))); %#ok<STRCL1>
f = igras('b_row', [0 0], 'b_col', [0 0], 'ival', zeros(2), ...
          'history', {zeros(2)});
assert(f.reconcile.phi == 0);
assert(isequal(f.reconcile.notes, ...
               {'no earlier update can be judged: no standard errors'}));
% The first column is called column 1.
fails_(@() igras('b_row', [3 3], 'b_col', [-1 7], 'ival', [1 2; 3 4], ...
                 'history', {[1 2; 3 4]}), ...
       'support', 'column 1 cannot reach the total -1 with');
% Grand totals of zero have no sign to compare.
pairs = {[1 -1], [2 -2], [3 -1; 1 2]; [2 3], [3 2], [3 -1; 1 -3]};
for i = 1:2
    fails_(@() igras('b_row', pairs{i,1}, 'b_col', pairs{i,2}, ...
                     'ival', pairs{i,3}, 'se_row', .1, 'se_col', .1, ...
                     'history', pairs(i,3)), ...
           'input', ['he grand totals of the older table and of the new ' ...
                     'totals must have the same sign']);
end
% Totals that differ by less than the tolerance of GRAS are not rescaled.
for gap = [5e-9 2e-8]
    f = igras('b_row', [4 96], 'b_col', [4 96+gap], ...
              'ival', [NaN 3; 3 93], 'conflict', 'rescale');
    told = strfind(f.reconcile.notes, '(rescaled to their mean)');
    assert(any(~cellfun(@isempty, told)) == (gap > 1e-8));
end
notes_(run_(a, 'bounds', limits_([1 NaN 9])), '1 cell is at a limit');
notes_(run_(a, 'bounds', limits_([1 NaN 9; 11 NaN 31])), ...
       '2 cells are at a limit');
end

function precise_()
% Very precise information: rules that no saved case can hold.
% A cell that exact totals determine can miss its limit only by rounding. Then
% it is put there, and the total is missed by as much.
a = struct('b_row', 1, 'b_col', 1, 'ival', 1, 'se_row', 0);
f = run_(a, 'bounds', [1 + 5e-10, NaN]);
assert(abs(f.x - 1 - 5e-10) < 1e-13);
fails_(@() run_(a, 'bounds', [1 + 5e-7, NaN]), 'bounds', ...
       'o table meets the exact totals, exact subtotals and bounds');
% If no cell of the older table is known, the update before it tells the size
% of the errors; without one it is unknown.
before = [8 12; 12 8];
a = struct('b_row', [20 20], 'b_col', [20 20], 'ival', NaN(2), ...
           'a_row', [20 20], 'a_col', [20 20]);
f = run_(a, 'history', {before, 10*ones(2)});
assert(abs(f.reconcile.phi - .4) < 1e-12);
f = run_(a, 'history', {before});
assert(isnan(f.reconcile.phi));
notes_(f, 'phi is unknown');
fails_(@() run_(a, 'history', {before}, 'b_sub', 12, 'se_sub', .1, ...
                'sub', [1 0 0 0]), ...
       'input', 'need a known older cell or one more earlier table');
notes_(run_(a, 'history', {before, before}), ...
       ['an earlier table predicts the next one without error: phi was ' ...
        'set to its lower limit']);
% The interval of a level next to 1 is finite.
a = struct('b_row', [20 20], 'b_col', [20 20], 'ival', 10*ones(2));
f = run_(a, 'history', {before}, 'level', 1 - 2^-53);
assert(all(abs((f.upper(:) - f.x(:))./f.se(:) - 8.292361075814) < 1e-8));
end

function b = limits_(cells)
% Bounds of single cells: number of the cell (row by row), lower, upper.
b = NaN(16, 2);
b(cells(:,1),:) = cells(:,2:3);
end

function notes_(f, text)
assert(any(~cellfun(@isempty, strfind(f.reconcile.notes, text)))); %#ok<STRCL1>
end

function f = run_(a, varargin)
% A call with the fields of a as options, some of them replaced.
for k = 1:2:numel(varargin)
    a.(varargin{k}) = varargin{k+1};
end
v = [fieldnames(a), struct2cell(a)].';
f = igras(v{:});
end

function fails_(fn, id, text)
try
    fn();
catch err
    if ~strncmp(err.identifier, ['migras:' id], 7 + numel(id)) || ...
            isempty(strfind(err.message, text)) %#ok<STREMP>
        rethrow(err);
    end
    return
end
error('Expected migras:%s (%s).', id, text);
end
