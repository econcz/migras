function [lo, hi] = limits_(bounds, m, n, diagonal)
% Lower and upper bounds of every cell, with a fixed zero diagonal if asked.
if isequal(bounds, []), bounds = [-Inf Inf]; end
if ~((isnumeric(bounds) || islogical(bounds)) && isreal(bounds) && ...
        ismatrix(bounds) && size(bounds, 2) == 2 && ...
        (size(bounds, 1) == 1 || size(bounds, 1) == m*n))
    error('migras:input', 'Supply one [low high] pair or one per cell.');
end
b = full(double(bounds));
if size(b, 1) == 1, b = repmat(b, m*n, 1); end
lo = reshape(b(:,1), n, m).';
hi = reshape(b(:,2), n, m).';
lo(isnan(lo)) = -Inf;
hi(isnan(hi)) = Inf;
if any(lo(:) > hi(:) | lo(:) == Inf | hi(:) == -Inf)
    error('migras:input', 'Invalid lower or upper bounds.');
end
if strcmp(diagonal, 'exact')
    d = 1:m+1:(m+1)*(min(m,n)-1)+1;
    if any(lo(d) > 0 | hi(d) < 0)
        error('migras:input', 'Diagonal bounds must admit zero.');
    end
    lo(d) = 0;
    hi(d) = 0;
elseif ~isequal(diagonal, false)
    error('migras:input', 'Use false or ''exact'' for the diagonal.');
end
end
