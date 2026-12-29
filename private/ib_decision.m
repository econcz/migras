function [x, risk, stats] = ib_decision(T, w, h, level)
% Choose a balanced table for the given posterior weights.
if nargout>2
    stats = moments(T, w, level);
    mu = stats(:, 1);
else
    mu = T.'*w;
end
[x, risk] = decide(T, w, mu, h);
end

function ok = feasible(T, h, tol)
ok = all(T>=h.lo.'-tol & T<=h.hi.'+tol & (h.lo.'<=0 | T>0) & ...
    (h.hi.'>=0 | T<0) & (h.lo.'~=0 | h.hi.'~=0 | T==0), 2);
if ~isempty(h.C)
    ok = ok & all(abs(T*h.C.'-h.b.')<=tol*max(1, abs(h.b.')), 2);
end
end

function out = moments(T, w, level)
[~, j] = max(w); m = T(j, :).';
m = m+(T-m.').'*w;
sd = sqrt(((T-m.').^2).'*w);
q = zeros(numel(m), 2);
tail = (1-level)/2; tie = min(4e-15, tail/2);
for j=1:numel(m)
    [a, i] = sort(T(:, j));
    p = cumsum(w(i)); p(end)=1;
    q(j, :) = [a(find(p>=tail-tie, 1)), a(find(p>=1-tail-tie, 1))];
end
out = [m sd q];
end

% Each table has its own sum of absolute cell values. Divide its
% probability by this sum before minimizing the absolute errors.
% Among tied estimates choose the one closest to the posterior mean.
function [x, risk] = decide(T, w, mu, h)
g = sum(abs(T), 2); n = numel(mu);
assert(all(g>0), 'Zero gross');
i = w>0; w = w(i)./g(i); T = T(i, :);
loss = @(z) 100*w.'*sum(abs(T-z.'), 2);
lines = cell(n, 1);
for j=1:n
    [z, i] = sort(T(:, j)); p = w(i)/sum(w);
    lines{j} = struct('z', [-Inf;z;Inf], 'a', 2*[0;cumsum(p)]-1, ...
        'b', p.'*z-2*[0;cumsum(p.*z)]);
end
[lo, hi] = face(lines, h, zeros(n, 1));
x = min(hi, max(lo, mu));
if ~feasible(x.', h, 1e-10)
    [x, price, opt] = optimize(mu, mu, h.C, h.lo, h.hi, lines);
    [lo, hi] = face(lines, h, price);
    if any(hi>lo), x = optimize(x, mu, h.C, min(lo, x), max(hi, x), {}); end
    assert(abs(loss(x)/(100*sum(w))-opt)<=1e-8*max(1, opt), 'WAPE gap');
end
risk = [loss(x);loss(mu)];
end

function [lo, hi] = face(lines, h, price)
lo = h.lo; hi = h.hi;
for j=1:numel(lines)
    l = lines{j}; s = l.a-price(j);
    lo(j) = min(h.hi(j), max(h.lo(j), l.z(1+sum(s< -1e-11))));
    hi(j) = min(h.hi(j), max(h.lo(j), l.z(1+sum(s<=1e-11))));
end
end

function [x, price, opt] = optimize(x, mu, C, lo, hi, lines)
% Primal active-set method. First minimize the sum of absolute losses,
% then project the posterior mean on the face given by the dual prices.
n = numel(mu); lp = ~isempty(lines); k = n*(1+lp);
assert(k<=4096, 'Joint decision too large for the dense active set');
a = [ones(n, 1);-ones(n, 1)]; rhs = [hi;-lo]; ix = [(1:n)';(1:n)'];
active = [];
if lp
    x = [x;zeros(n, 1)];
    for j=1:n
        L = lines{j}; [x(n+j), p] = max(L.a*x(j)+L.b);
        active(j) = numel(rhs)+p;
        ix = [ix;j*ones(size(L.a))]; a = [a;L.a]; rhs = [rhs;-L.b];
    end
end
if isempty(C), eq = zeros(0, n); else, eq = orth(C.').'; end
l = size(eq, 1); F = [eq, zeros(l, k-n)];
pos = (2*n+1:numel(a)).';
for stepno=1:20000
    M = [F;zeros(numel(active), k)];
    for j=1:numel(active)
        i = active(j); M(l+j, ix(i)) = a(i);
        if i>2*n, M(l+j, n+ix(i)) = -1; end
    end
    if lp, down = [zeros(n, 1);-ones(n, 1)]; else, down = mu-x; end
    % With nearly parallel lines the multipliers can be large. Project
    % directly onto the orthogonal complement to avoid cancellation.
    if isempty(M), Q = zeros(k, 0); else, [Q, ~] = qr(M.', 0); end
    d = down-Q*(Q.'*down);
    d = d-Q*(Q.'*d);
    slack = rhs-a.*x(ix);
    if lp, slack(pos) = slack(pos)+x(n+ix(pos)); end
    if norm(d, Inf)<1e-10
        if isempty(M), mult = zeros(0, 1); else, mult = M.'\down; end
        leave = find(mult(l+1:end)< -1e-10);
        if isempty(leave)
            assert(min(slack)>=-1e-8, 'Decision infeasible');
            price = -eq.'*mult(1:l); opt = sum(x(n+1:end)); x = x(1:n);
            return
        end
        [~, p] = min(active(leave)); active(leave(p))=[];
        continue
    end
    speed = a.*d(ix);
    if lp, speed(pos) = speed(pos)-d(n+ix(pos)); end
    speed(active) = 0;
    ix2 = find(speed>1e-11);
    if isempty(ix2), step=Inf; else, [step, p]=min(slack(ix2)./speed(ix2)); end
    if ~lp && step>=1, x = x+d;
    else
        assert(isfinite(step), 'Unbounded decision');
        x = x+max(0, step)*d;
        active(end+1) = ix2(p);
    end
end
error('No active set convergence');
end
