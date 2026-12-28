function share = shares_(x)
% Option doubt: prior probabilities of a wrong report and of a wrong value of
% the table, [0 0] if the option is off.
if islogical(x) && isscalar(x)
    share = [.02 .02]*x;
elseif isnumeric(x) && isempty(x)
    share = [0 0];
elseif isnumeric(x) && isreal(x) && numel(x) <= 2 && ...
        all(x(:) >= 0 & x(:) <= .5)
    share = full(double([x(1) x(end)]));
else
    error('migras:input', ['Doubt must be true, false, or one or two ' ...
          'numbers from 0 to 0.5.']);
end
end
