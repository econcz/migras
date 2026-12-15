function [r, c, tol, it] = controls_(b_row, b_col, tol, it)
% Validate the controls before invoking either stage.
if ~(isnumeric(tol) && isreal(tol) && isscalar(tol) && tol > 0 && tol < 1)
    error('migras:input', 'Tolerance must be in (0, 1).');
end
if ~(isnumeric(it) && isreal(it) && isscalar(it) && it >= 1 && ...
        it <= 2^31 - 1 && it == fix(it))
    error('migras:input', 'Iterations must be a positive integer.');
end
tol = double(tol);
it = double(it);
r = target_(b_row);
c = target_(b_col);
[~, compatible] = rowsum_([r; -c].', tol, max([1; abs(r); abs(c)]));
if ~compatible
    error('migras:input', 'Inconsistent or nonfinite grand totals.');
end
end

function x = target_(x)
if ~((isnumeric(x) || islogical(x)) && isreal(x) && isvector(x) && ...
        ~isempty(x) && all(isfinite(x(:))))
    error('migras:input', ['Row and column targets must be finite ' ...
          'real vectors.']);
end
x = full(double(x(:)));
end
