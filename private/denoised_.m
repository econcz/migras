function x = denoised_(x, prior)
% The fit of TMPinvi without rounding noise: a cell of at most 1e-12 of the
% largest one gets its known value (prior), if the fit has not changed it, and
% is zero otherwise.
none = 1e-12*max(abs(x(:)));
noise = abs(x) <= none;
if isempty(prior), prior = zeros(size(x)); end
known = noise & (abs(x - prior) <= none);
x(noise) = 0;
x(known) = prior(known);
end
