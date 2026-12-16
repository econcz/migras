function result = igras(varargin)
%IGRAS Imputation-Initialized Generalized RAS (iGRAS) estimator.
%   F = IGRAS('b_row', R, 'b_col', C, 'ival', V, 'Name', Value, ...)
%   completes the table V (NaN for unknown cells) with one fit of TMPINVI
%   and balances the whole fitted table to the row totals R and the column
%   totals C by generalized RAS (GRAS; Temurshoev, Miller and Bouwmeester,
%   2013), keeping its zeros and the signs of its cells. migras 1.0.2
%   implements the methodology of pyigras 1.0.2 and rigras 1.0.2.
%
%   In plain terms: stage 1 (imputation) guesses the missing cells from
%   the totals and the known cells; the result, the seed F.x_seed, is a
%   complete table whose totals are close to, but not exactly, the
%   targets. Stage 2 (GRAS) makes the totals exact: in each row the
%   positive cells are multiplied by one factor and the negative cells
%   divided by it so that the row meets its total, then the same is done
%   for the columns, and these sweeps repeat until every row and column
%   is within the tolerance. Zeros stay zero, no cell changes its sign
%   and fixed cells are not touched. For example, with
%   V = [2.59 -2.53 3.59; NaN -4.91 NaN], R = [8.9 -6.2] and
%   C = [5.4 -6 3.3], the TMPinvi seed ('r', 1, 'alpha', 1) is
%   [4 -1.21 5; 1.1 -5 -2], whose first row adds up to 7.79 instead of
%   8.9; GRAS returns [4.4 -1 5.5; 1 -5 -2.2], which meets every total.
%
%   Applications
%
%     Typical applications are the updating of input-output tables and
%     social accounting matrices to new totals (pure GRAS with the base-year
%     table as the seed), the completion of partially observed supply and
%     use tables, regional tables and trade matrices, and the raking of
%     contingency tables. For a nonnegative seed GRAS is classical RAS, i.e.
%     iterative proportional fitting.
%
%   Syntax
%
%     f = igras('b_row', R, 'b_col', C, 'ival', V, ...
%               'bounds', [], 'ibounds', [], 'update', false, ...
%               'zero_diagonal', false, 'gras_tolerance', 1e-10, ...
%               'gras_iterations', 1000, 'impute', true, ...)
%
%   Option names are matched case-insensitively. Options not listed below
%   are passed unchanged to TMPINVI.
%
%   Options
%
%     'b_row', 'b_col' : numeric vectors
%       Row and column totals (ungrouped equality totals with the same
%       grand total).
%
%     'ival' : numeric matrix
%       Prior table with numel(R) rows and numel(C) columns. NaN denotes
%       an unknown cell, not a structural zero; observed cells are soft
%       in TMPinvi. With 'impute', false it is the seed itself.
%
%     'bounds', 'ibounds' : [low high] or one pair per cell, default = []
%       Cell bounds as in TMPINVI, one pair per cell in row-major order,
%       NaN for an open end. 'ibounds' overrides 'bounds' and may be a
%       function handle of the processed prior. The same bounds are used
%       by GRAS: equal finite ends fix a cell, and the balanced table must
%       satisfy them (they are checked, not imposed).
%
%     'update' : logical, default = false
%       If true, F.data takes the observed cells of the prior and the
%       imputed cells of F.x; its totals then generally no longer hold.
%
%     'zero_diagonal' : logical or 'exact', default = false
%       true is a soft prior of TMPinvi only; 'exact' fixes the diagonal
%       at zero in both stages.
%
%     'gras_tolerance' : double, default = 1e-10
%       Stopping tolerance of GRAS in (0, 1), relative to the size of each
%       row or column; see IGRAS_BALANCE for the precision rule.
%
%     'gras_iterations' : integer, default = 1000
%       Maximum number of GRAS sweeps.
%
%     'impute' : logical, default = true
%       If false, TMPinvi is not called and 'ival' is balanced directly
%       (pure GRAS; only this package is needed). 'ival' must then be
%       complete and finite, and its zeros are structural. Bounds,
%       'ibounds' and 'zero_diagonal', 'exact' still apply; solver
%       options, hooks, 'update' and a soft 'zero_diagonal', true belong
%       to the first stage and are errors.
%
%     Other options (e.g. 'r', 'alpha', 'l2', 'reduced', 'preestimation',
%     'postestimation') go to TMPINVI. 'l2', true or 'alpha', 1 selects
%     the toolbox-free L2 backend (mtmpinvl2, mclspl2), which is also the
%     one supported by GNU Octave. Grouped margins ('i', 'j' > 1, 'S'),
%     'Z', 'symmetric', true and fits with replaced cells are
%     incompatible with balancing (migras:input).
%
%   Output
%
%     F is the TMPINVI result with the fields
%       x       - balanced table
%       x_seed  - seed passed to GRAS (the fitted table, or 'ival')
%       data    - completed data: a copy of x, or with 'update', true the
%                 observed cells restored
%       gras    - balancing diagnostics (see IGRAS_BALANCE)
%       fit, model, full, replaced, check, sweeps, converged
%               - the TMPinvi fit and its diagnostics (empty with
%                 'impute', false)
%
%   Errors use the identifiers migras:input, :support, :numeric, :bounds
%   and :convergence; errors of TMPinvi and of the hooks propagate.
%
%   Example
%
%     v = [2.59 -2.53 3.59; NaN -4.91 NaN];      % NaN = unknown cell
%     f = igras('b_row', [8.9 -6.2], 'b_col', [5.4 -6 3.3], 'ival', v, ...
%               'r', 1, 'alpha', 1, 'gras_tolerance', 1e-12);
%     disp(f.x)                                  % [4.4 -1 5.5; 1 -5 -2.2]
%     h = igras('b_row', [13.75 -8.5], 'b_col', [8.5 -5.25 2], ...
%               'ival', [4 -1 3; 1 -5 -2], 'impute', false);
%     disp(h.x)                                  % [8 -0.25 6; 0.5 -5 -4]
%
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
[r, c, tol, it] = controls_(o.b_row, o.b_col, o.gras_tolerance, ...
                            o.gras_iterations);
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
            ~(isequal(o.zero_diagonal, false) || ...
              isequal(o.zero_diagonal, 'exact'))
        error('migras:input', ['With impute false, solver options, hooks, ' ...
              'update and a soft zero_diagonal are not accepted.']);
    end
    if ~((isnumeric(seed) || islogical(seed)) && ~isempty(seed) && ...
            all(isfinite(seed(:))))
        error('migras:input', ['With impute false, ival must be ' ...
              'complete and finite.']);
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
