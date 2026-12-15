function result = igras(varargin)
%IGRAS Imputation-Initialized Generalized RAS for a signed table.
%   F = IGRAS('b_row', R, 'b_col', C, 'ival', V, ...) fits the whole
%   table once with TMPINVI and then balances its fitted X once. NaN in
%   V denotes an unknown, not a structural zero. Observations are soft.
%
%   'gras_tolerance' (1e-10) and 'gras_iterations' (1000) control only
%   the signed sweeps. The tolerance is relative to the size of each row
%   or column, so a small net total of large cells can be missed; see
%   IGRAS_BALANCE. For other options see TMPINVI, including 'r',
%   'alpha', 'reduced', 'preestimation', 'postestimation', 'ibounds',
%   'bounds', 'update' and 'zero_diagonal'. Only 'exact' fixes the diagonal.
%   Grouped and inequality margins, Z, symmetric and replaced cells are
%   incompatible with balancing. 'l2', true or 'alpha', 1 selects the
%   toolbox-free backend. GNU Octave supports this L2 path.
%
%   F.x_seed is the original fitted matrix; F.x is the balanced result.
%   F.data = F.x unless 'update', true restores observed values there,
%   possibly changing its margins. F.fit, F.model, F.converged, F.sweeps
%   and F.check describe the seed fit. F.gras reports final balance.
%
%   'impute', false skips TMPINVI and balances V itself (pure GRAS). V
%   must then be complete, and its zeros are structural. Bounds and
%   'zero_diagonal', 'exact' still apply. Solver options, hooks, 'update'
%   and a soft 'zero_diagonal', true belong to the first stage and are
%   errors. F.fit and the fields taken from it are empty.
%
%   v = [2.59 -2.53 3.59; NaN -4.91 NaN];
%   f = igras('b_row',[8.9 -6.2],'b_col',[5.4 -6 3.3],'ival',v, ...
%             'r',1,'alpha',1,'gras_tolerance',1e-12,'update',true);
%   disp(f.x_seed); disp(f.x); disp(f.data);
%   See also IGRAS_BALANCE, TMPINVI.
o = struct('b_row', [], 'b_col', [], 'bounds', [], 'ibounds', [], ...
           'zero_diagonal', false, 'update', false, ...
           'gras_tolerance', 1e-10, 'gras_iterations', 1000, 'impute', true);
pass = {};
if mod(nargin, 2)
    error('migras:input', 'Expected name-value pairs.');
end
for k = 1:2:nargin
    key = varargin{k};
    if isa(key, 'string') && isscalar(key), key = char(key); end
    if ~ischar(key) || size(key, 1) ~= 1
        error('migras:input', 'Option names must be strings.');
    end
    val = varargin{k+1};
    name = lower(key);
    if isfield(o, name)
        o.(name) = val;
    else
        if (any(strcmp(name, {'i','j'})) && ~isequal(val, 1)) || ...
                (strcmp(name, 'symmetric') && ~isequal(val, false)) || ...
                (strcmp(name, 'z') && ~isempty(val)) || ...
                (strcmp(name, 's') && any(val(:) ~= 0))
            error('migras:input', ['Require ungrouped equality margins ' ...
                  'without Z or symmetric.']);
        end
        pass = [pass, {key, val}];                     %#ok<AGROW>
    end
end
[r, c, tol, it] = controls_(o.b_row, o.b_col, o.gras_tolerance, o.gras_iterations);
prior = [];
limits = [];
if isa(o.zero_diagonal, 'string') && isscalar(o.zero_diagonal)
    o.zero_diagonal = char(o.zero_diagonal);
end
if ~((islogical(o.impute) || isnumeric(o.impute)) && isscalar(o.impute) && ...
        any(o.impute == [0 1]))
    error('migras:input', 'Impute must be true or false.');
end
if ~o.impute
    seed = [];
    other = {};
    for k = 1:2:numel(pass)
        if strcmpi(pass{k}, 'ival')
            seed = pass{k+1};
        else
            other = [other, pass(k)];                  %#ok<AGROW>
        end
    end
    if ~isempty(other) || ~isequal(o.update, false) || ...
            ~(isequal(o.zero_diagonal, false) || isequal(o.zero_diagonal, 'exact'))
        error('migras:input', ['With impute false, solver options, hooks, ' ...
              'update and a soft zero_diagonal are not accepted.']);
    end
    if ~((isnumeric(seed) || islogical(seed)) && ~isempty(seed) && all(isfinite(seed(:))))
        error('migras:input', 'With impute false, ival must be complete and finite.');
    end
    g = igras_balance(seed, r, c, 'tolerance', tol, 'iterations', it, ...
                      'bounds', resolve(full(double(seed))), ...
                      'zero_diagonal', o.zero_diagonal);
    result = struct('x', g.x, 'full', [], 'model', [], 'replaced', [], ...
                    'sweeps', [], 'converged', [], 'check', [], 'fit', [], ...
                    'gras', g, 'x_seed', full(double(seed)), 'data', g.x);
    return
end
fit = tmpinvi('b_row', r, 'b_col', c, 'ibounds', @resolve, ...
              'zero_diagonal', o.zero_diagonal, 'update', o.update, pass{:});
diagonal = false;
if isequal(o.zero_diagonal, 'exact'), diagonal = 'exact'; end
g = igras_balance(fit.x, r, c, 'tolerance', tol, 'iterations', it, ...
                  'bounds', limits, 'zero_diagonal', diagonal, ...
                  'replaced', fit.replaced);
result = fit;
result.fit = fit;
result.gras = g;
result.x_seed = fit.x;
result.x = g.x;
result.data = g.x;
if o.update && ~isempty(prior)
    known = ~isnan(prior);
    result.data(known) = prior(known);
end

    function b = resolve(v)
        % Called by TMPinvi after its preestimation hook, before fitting.
        prior = v;
        if isempty(o.ibounds)
            b = o.bounds;
        elseif isa(o.ibounds, 'function_handle')
            b = o.ibounds(v);
        else
            b = o.ibounds;
        end
        limits = b;
    end
end
