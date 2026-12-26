function x = denoised_(x, prior)
% The fit of TMPinvi without rounding noise: a cell of at most 1e-12 of the
% largest one is zero, unless its known value (prior) is itself that small.
none = 1e-12*max(abs(x(:)));
noise = abs(x) <= none;
if ~isempty(prior)
    noise = noise & (isnan(prior) | prior == 0 | abs(prior) > none);
end
x(noise) = 0;
end
