function test_migras()
%TEST_MIGRAS Run from a clean MATLAB or Octave session with sibling packages.
old = path;
cleanup = onCleanup(@() path(old)); %#ok<NASGU>
pkg = fileparts(fileparts(mfilename('fullpath')));
root = fileparts(pkg);
addpath(pkg);
standalone_();
cancellation_();
projection_();
boundary_();
addpath(fullfile(root, 'mtmpinvi'), fullfile(root, 'mtmpinvl2'), ...
        fullfile(root, 'mclspl2'));
octave = exist('OCTAVE_VERSION', 'builtin') == 5;
if ~octave
    addpath(fullfile(root, 'mtmpinv'), fullfile(root, 'mclsp'));
end
integration_(true);
if ~octave, integration_(false); end
test_reconcile();
test_corrections();
test_doubt();
test_bayes();
test_dynamic();
fprintf('migras: all tests passed (%s).\n', version);
end

function standalone_()
a = [4 -1 3; 1 -5 -2];
r = [13.75 -8.5];
c = [8.5 -5.25 2];
x = [8 -.25 6; .5 -5 -4];
cases = {a, r, c, x; ...
         [4 -1 3; 1 5 -2], [13.75 1.5], [8.5 4.75 2], [8 -.25 6; .5 5 -4]; ...
         [1 0 2; 3 4 0], [4 15], [5 12 2], [2 0 2; 3 12 0]; ...
         a.', c, r, x.'};
worst = zeros(1,3);
for k = 1:size(cases,1)
    seed = cases{k,1};
    g = igras_balance(seed, cases{k,2:3}, 'tolerance', 1e-12);
    worst = max(worst, check_(g, cases{k,2:4}));
    assert(isequal(seed, cases{k,1}));
    g = igras_balance(cases{k,4}, cases{k,2:3});
    assert(g.iterations == 0 && g.seed_error == 0);
end
fprintf('Standalone max cell, margin, scaled: %.15g %.15g %.15g\n', worst);
g = igras_balance([1 -2; -3 4], [0 0], [0 0], 'tolerance', 1e-12);
check_(g, [0 0], [0 0], 24^.25 * [1 -1; -1 1]);
b = NaN(6,2);
b(3,:) = 5;
g = igras_balance(ones(2,3), [9 5], [3 3 8], 'bounds', b, 'tolerance', 1e-12);
check_(g, [9 5], [3 3 8], [2 2 5; 1 1 3]);
g = igras_balance([1 2; 3 4], [4 6], [6 4], 'zero_diagonal', 'exact');
check_(g, [4 6], [6 4], [0 4; 6 0]);
g = igras_balance([1e200 -1e200], -1.5e200, [5e199 -2e200]);
assert(max(abs(g.x ./ [5e199 -2e200] - 1)) < 1e-14);
for bad = {{NaN,1,1}, {Inf,1,1}, {1,NaN,1}, {1,1,2}, {1,[1 2],3}, ...
           {1,1,1,'tolerance',0}, {1,1,1,'iterations',0}, ...
           {1,1,1,'iterations',1.5}, {1,1,1,'replaced',true}, ...
           {1,1,1,'bounds',[2 1]}, {1,1,1,'bad',0}}
    args = bad{1};
    fails_(@() igras_balance(args{:}), 'input');
end
fails_(@() igras_balance(-1,1,1), 'support');
fails_(@() igras_balance(1e-14,0,0), 'support');
fails_(@() igras_balance(0,1,1), 'support');
fails_(@() igras_balance(1,2,2,'bounds',[0 1]), 'bounds');
fails_(@() igras_balance(cases{3,1:3},'iterations',1), 'convergence', ...
       'in 1 sweeps at tolerance 1e-10');
end

function cancellation_()
for L = [2^55, 2^200]
    a = [L 5 -L; -L -5 L];
    b = [L NaN -L -L NaN L].';
    g = igras_balance(a, [8 -8], zeros(1,3), 'bounds', [b b]);
    assert(g.iterations == 1 && g.seed_error == .375 && g.error <= 1e-12);
    assert(max(abs(g.x(:,2) - [8;-8])) < 1e-13);
    a(:,2) = [1;-1];
    b = [L NaN -L NaN -L NaN L NaN].';
    g = igras_balance([a [-.5;.5]], [-.5 .5], zeros(1,4), 'bounds', [b b]);
    assert(g.iterations == 1 && g.seed_error == 1);
    assert(max(max(abs(g.x(:,[2 4]) - [.5 -1; -.5 1]))) < 1e-14);
    g = igras_balance(a.', zeros(1,3), [1 -1]);
    assert(g.iterations == 0 && g.error == 0);
    g = igras_balance([L 1 -1], L, [L 1 -1], 'bounds', [L L; 1 1; NaN NaN]);
    assert(g.iterations == 0 && g.error == 0);
    g = igras_balance([L 1], L, [L 1]);
    assert(g.row_error == 1 && g.error == 1/L);
end
fails_(@() igras_balance([2^55 1], 2^55, [2^55 1], ...
                         'tolerance', 2^-60), 'input');
end

function projection_()
% Rescaling a balanced column used to undo the exact row solution.
for ab = [150000 524288; 300000 2^20-2^-33]
    b = [ab(2); -ab(2)];
    g = igras_balance([ab(1); -ab(1)], b, 0, 'iterations', 1);
    assert(g.iterations == 1 && g.error == 0 && isequal(g.x, b));
end
% The positive mass and a naive partial sum both overflow.
v = 3 * 2^1021;
x = [v v v -v -v];
for a = [x; fliplr(x)].'
    g = igras_balance(a.', v, a);
    assert(g.iterations == 0);
    g = igras_balance(a.', v/2, a/2, 'iterations', 1);
    assert(isequal(g.x, a.'/2));
end
% Ratios larger than realmax, with finite projected cells.
t = 2^-1023;
g = igras_balance(t*ones(2), [8 8], [8 8], 'iterations', 1);
assert(isequal(g.x, 4*ones(2)));
g = igras_balance(-4*ones(2), [-2*t -2*t], [-2*t -2*t], 'iterations', 1);
assert(isequal(g.x, -t*ones(2)));
% A redundant 1/4 multiplier would erase the smallest positive cell.
t = 2^-1074;
g = igras_balance([4 t -t 0; 0 0 0 1; 0 0 0 2], [1 2 3], ...
                  [1 t -t 5], 'iterations', 1);
assert(isequal(g.x, [1 t -t 0; 0 0 0 2; 0 0 0 3]));
% Shared zero margin, transpose and a cycle with no singleton edges.
A = [300000 -1200000; -600000 0];
b = [0 -600000];
for seed = {A, A.'}
    % Below the spacing of the cells only the exact table passes.
    g = igras_balance(seed{1}, b, b, 'tolerance', 1e-17);
    assert(g.error == 0 && isequal(g.x, [600000 -600000; -600000 0]));
    h = igras_balance(seed{1}, b, b);
    assert(max(abs(h.x(:) - g.x(:))) <= 6e-4);
end
g = igras_balance(A, b, b, 'tolerance', 1e-17, 'iterations', 1);
assert(g.iterations == 1);
% The tolerance is relative to the free cells of a margin, at any scale.
A = [.5 -.5; .5 14];
scales = [1 2^21 2^25 -2^21];
runs = cell(1, 4);
for k = 1:4
    s = scales(k);
    runs{k} = igras_balance(s*A, [0 8*s], [2*s 6*s]);
    assert(max(max(abs(runs{k}.x/s - [1 -1; 1 7]))) <= 7e-9);
    assert(runs{k}.error <= 1e-10 && runs{k}.iterations == runs{1}.iterations);
end
assert(isequal(runs{2}.x/2^21, runs{3}.x/2^25));
% Fixed cells are constants and do not loosen the test.
big = 2^40;
g = igras_balance([big 5 -big], 8, [big 8 -big], ...
                  'bounds', [big big; NaN NaN; -big -big]);
assert(g.iterations == 1 && g.seed_error == .375 && g.x(2) == 8);
g = igras_balance([74954.5 74954.5 -599636; 74954 74954 -599632], ...
    [0 0], [299817 299817 -599634], 'iterations', 1);
assert(isequal(g.x, [149909 149909 -299818; 149908 149908 -299816]));
for s = [t -t]
    g = igras_balance([4*sign(s) s; s 0], [2*s s], [2*s s], 'iterations', 1);
    assert(isequal(g.x, [s s; s 0]));
end
g = igras_balance([4 t -t; 0 -t t], [1 0], [1 0 0], 'iterations', 1);
assert(isequal(g.x, [1 t -t; 0 -t t]));
end

function boundary_()
% The exact gap exceeds t by 2^-87, even though its double rounds to t.
t = 2^-33;
x = t + 2^-85;
b = 3 * 2^-87;
g = igras_balance(x, b, b, 'tolerance', t);
assert(g.seed_error == t && g.iterations == 1 && g.error == 0);
fails_(@() igras_balance(x, x, b, 'tolerance', t), 'input');
fails_(@() igras_balance(x, b, b, 'bounds', [x x], 'tolerance', t), 'support');
g = igras_balance(-3.5, -5, -5, 'tolerance', .3);
assert(g.iterations == 1);
g = igras_balance(5.5, 5, 5, 'tolerance', .1);
assert(g.iterations == 0);
t = 2^-46;
a = 65 * (1+t);
g = igras_balance([a; -a], [65 -65], 0, 'tolerance', t);
assert(g.iterations == 0);
end

function integration_(l2)
% Omitting alpha with l2=false uses the general backend at its default
% alpha=1. Explicit alpha=1 always dispatches to tmpinvl2 in mtmpinvi.
opts = {'l2', l2, 'r', 1};
if l2, opts = [opts, {'alpha', 1}]; end
r = [8.9 -6.2];
c = [5.4 -6 3.3];
v = [2.59 -2.53 3.59; NaN -4.91 NaN];
args = [opts, {'b_row', r, 'b_col', c, 'ival', v}];
base = tmpinvi(args{:});
pure = {'b_row',[13.75 -8.5], 'b_col',[8.5 -5.25 2], 'impute',false};
full_ = [4 -1 3; 1 -5 -2];
q = igras(pure{:}, 'ival',full_, 'gras_tolerance',1e-12);
w = igras_balance(full_, [13.75 -8.5], [8.5 -5.25 2], 'tolerance',1e-12);
assert(isequal(q.x, w.x) && isequal(q.data, w.x) && isequal(q.x_seed, full_));
assert(max(max(abs(q.x - [8 -.25 6; .5 -5 -4]))) < 1e-10);
assert(isempty(q.fit) && isempty(q.model) && isempty(q.converged));
q = igras('b_row',[1 1], 'b_col',[1 1], 'ival',[5 1; 1 5], 'impute',false, ...
          'zero_diagonal','exact', 'ibounds',@(v) [0 2]);
assert(isequal(q.x, [0 1; 1 0]));
fails_(@() igras(pure{:}, 'ival',full_, 'alpha',1), 'input');
fails_(@() igras(pure{:}, 'ival',full_, 'i',1), 'input');
fails_(@() igras(pure{:}, 'ival',full_, 'j',1), 'input');
small = [1e9 -1e9+.0625; -1e9 1e9-.0625];
lastwarn('', '');
q = igras_balance(small, [-.01 .01], [0 0]);
[txt, id] = lastwarn;
assert(strcmp(id, 'migras:precision') && ~isempty(strfind(txt, ...
       'row 1 misses its target -0.01 by 0.0725')));
assert(isequal(q.x, small) && q.iterations == 0);
lastwarn('', '');
q = igras_balance(small, [-.01 .01], [0 0], 'tolerance',1e-12);
igras_balance(small, [0 0], [0 0]);
[~, id] = lastwarn;
assert(isempty(id) && q.row_error < 1e-6);
fails_(@() igras(pure{:}, 'ival',full_, 'update',true), 'input');
fails_(@() igras(pure{:}, 'ival',full_, 'zero_diagonal',true), 'input');
fails_(@() igras(pure{:}, 'ival',full_, 'postestimation',@disp), 'input');
fails_(@() igras(pure{:}, 'ival',[4 NaN 3; 1 -5 -2]), 'input');
fails_(@() igras(pure{:}), 'input');
f = igras(args{:}, 'update', true, 'gras_tolerance', 1e-12);
assert(isfield(f.model,'solver_args') == ~l2);
assert(f.full && f.gras.seed_error > .1 && f.gras.iterations > 0);
seed = [4 -1.21 5; 1.1 -5 -2];
se = max(abs(f.x_seed(:) - seed(:)));
assert(se <= 1e-10 && max(abs(f.x_seed(:)-base.x(:))) <= 1e-10);
g = igras_balance(base.x,r,c,'tolerance',1e-12);
assert(max(abs(g.x(:)-f.x(:))) <= 1e-10);
gaps = check_(f.gras, r, c, [4.4 -1 5.5; 1 -5 -2.2]);
fprintf(['Analytic l2=%d seed, cell, margin, scaled: ' ...
         '%.15g %.15g %.15g %.15g\n'], ...
        l2, se, gaps);
assert(isequal(f.data(~isnan(v)), v(~isnan(v))));
assert(isequal(f.data(isnan(v)), f.x(isnan(v))));
for bad = {{'i',2},{'j',2},{'symmetric',true},{'S',eye(5)},{'Z',eye(6)}, ...
           {'gras_iterations',0}}
    extra = bad{1};
    fails_(@() igras(args{:}, extra{:}), 'input');
end

v = NaN(4);
v(1,:) = .4;
t = ones(4,1);
args = [opts, {'b_row',t, 'b_col',t, 'ival',v, 'reduced',[3 3]}];
% Conflicting soft priors intentionally produce an unmet seed check.
base = tmpinvi(args{:});
seen = [];
f = igras(args{:}, 'postestimation', @block);
assert(isequal(seen,1:numel(base.model)) && ~f.full);
assert(f.check.residual > 1 && f.sweeps == base.sweeps);
assert(max(abs(base.x(:)-f.x_seed(:))) < 1e-10);
g = igras_balance(base.x, t, t);
assert(f.gras.iterations > 0 && max(abs(f.x(:)-g.x(:))) < 1e-10);
assert(isequal(f.data,f.x));

seen = [];
f = igras(opts{:}, 'b_row',[1 1], 'b_col',[1 1], 'ival',.2*ones(2), ...
          'preestimation',@pre, 'ibounds',@limits, 'bounds',[5 6], ...
          'postestimation',@post, 'update',true);
assert(isequal(seen,[1 .4 3]) && f.x(1,2) == .3 && f.data(1,1) == .4);
z = igras(opts{:}, 'b_row',ones(3,1), 'b_col',ones(3,1), ...
          'zero_diagonal','exact');
assert(all(diag(z.x) == 0));

    function block(~, i)
        seen(end+1) = i;
    end
    function out = pre(in)
        seen(end+1) = 1;
        out = in;
        out(1,1) = .4;
    end
    function b = limits(in)
        seen(end+1) = in(1,1);
        b = NaN(4,2);
        b(2,:) = .3;
    end
    function post(~)
        seen(end+1) = 3;
    end
end

function gaps = check_(g, r, c, expected)
dr = abs(sum(g.x,2)-r(:));
dc = abs(sum(g.x,1).'-c(:));
% No fixed cell in these examples exceeds its targets or free cells.
scaled = max([dr; dc] ./ max(max(1,abs([r(:); c(:)])), ...
    [max(abs(g.x),[],2); max(abs(g.x),[],1).']));
cellerr = max(abs(g.x(:)-expected(:)));
assert(g.converged && cellerr <= 1e-10 && scaled <= 1e-12);
% These small ordinary fixtures use plain sums as an independent check.
roundoff = max(size(g.x)) * eps(max(1, max(abs(g.x(:)))));
assert(max(abs([g.error g.row_error g.col_error] - ...
    [scaled max(dr) max(dc)])) <= roundoff);
gaps = [cellerr, max([dr;dc]), scaled];
end

function fails_(fn, id, text)
try
    fn();
catch err
    if ~strcmp(err.identifier, ['migras:' id]), rethrow(err); end
    if nargin > 2 && isempty(strfind(err.message, text)), rethrow(err); end
    return
end
error('Expected migras:%s.',id);
end
