function [post, line, space] = ib_large(p, m, sd, shift, infl, h, blocks, A, ...
    level, soft)
% Condition using a dense system with one row per independent constraint
% and one per distinct noisy reading. The prior has diagonal covariance.
space = free_cells(h);
i = space.i; E = space.E;
if numel(i)-size(E, 1)<=1
    post = []; line = [];
    return
end
% A measurement of an exact sum still informs source reliability.
if ~isempty(soft)
    X = A(soft, i);
    residual = X-(X*E.')*E;
    soft = soft(sum(residual.^2, 2)>1e-24*max(1, sum(X.^2, 2)));
end
varying = A(soft, :);
B = E; y = space.y;
nb = numel(blocks);
P = zeros(nb, 2);
for j=1:nb
    a = blocks{j};
    B = [B;a.A(:, i)]; y = [y;a.y-a.A*space.v];
    P(j, :) = a.p;
end
states = {}; logs = []; flags = zeros(0, nb); change = [];
for reg=1:2
    if reg==1, pr = 1-p; u = m; d = sd;
    else, pr = p; u = m+shift; d = sd.*infl;
    end
    if pr==0, continue; end
    prob = P(:, reg);
    j = find(prob>0 & prob<1);
    assert(numel(j)<=10, 'Over ten uncertain sources');
    assert((numel(states)+2^numel(j))*max(size(A))<=3000000, ...
        'Too many cells times source patterns');
    prior = epfit(u, d, space, E, space.y, zeros(size(E, 1), 1), varying, ...
        nb==0);
    for r=0:2^numel(j)-1
        bad = prob==1;
        if ~isempty(j), bad(j) = logical(bitget(r, 1:numel(j))); end
        noise = zeros(size(B, 1), 1);
        k = size(E, 1);
        for a=1:nb
            z = blocks{a};
            if bad(a), noise(k+(1:z.n)) = z.scale^2; else, noise(k+(1:z.n)) ...
                = 1; end
            k = k+z.n;
        end
        if nb, fit = epfit(u, d, space, B, y, noise, varying, true); else, ...
            fit = prior; end
        logs(end+1, 1) = log(pr)+sum(log(prob(bad)))+sum(log(1-prob(~bad)))+ ...
            (fit.logZ-prior.logZ);
        states{end+1} = fit;
        if nb, flags(end+1, :) = bad.'; end
        change(end+1, 1) = reg==2;
    end
end
w = exp(logs-max(logs)); w = w/sum(w);
assert(all(isfinite(w)), 'Invalid pattern weights');
post = struct('w', w, 'bad', flags, 'c', change, 'prior', p, 'approx', true, ...
    'scenarios', []);
f = [states{:}];
X = [f.x]; sigma = [f.sigma]; loc = [f.loc]; scale = [f.scale];
l = [f.l]; mass = [f.mass]; base = F(-abs(l)); lowerpdf = density(l);
side = 1-2*(l>0);
center = X*w;
weight = w./sum(abs(X), 1).'; q = weight/sum(weight);
part = @(x) side.*(F(side.*((x-loc)./scale))-base);
mix = @(x) min(1, max(0, part(x)./mass));
loss = @(x) X(i, :)-x+2*((x-loc).*mix(x)+scale.*(density((x-loc)./scale)- ...
    lowerpdf)./mass);
risk = @(x) 100*sum(loss(x)*weight);
stats = [center, 0*center, center, center];
stats(i, 2) = sqrt((sigma.^2+(X(i, :)-center(i)).^2)*w);
stats(i, 3:4) = quantiles(loc, scale, mix, w, level);
known = A*center;
sums = [known, 0*known, known, known];
if ~isempty(soft)
    M = [f.sums]; S = [f.sumsd];
    ym = M*w;
    totalcdf = @(v) (S>0).*F((v-M)./(S+(S==0)))+(S==0).*(v>=M);
    sums(soft, :) = [ym, sqrt((S.^2+(M-ym).^2)*w), quantiles(M, S, totalcdf, ...
        w, level)];
end
x = center(i); initial = risk(x);
for step=1:70
    grad = mix(x)*q-.5;
    w2 = 1./max((density((x-loc)./scale)./scale./mass)*q, 1e-7);
    dir = -w2.*grad;
    if ~isempty(E)
        proj = E.*sqrt(w2).';
        dir = dir-w2.*(E.'*((proj*proj.')\(E*dir)));
    end
    err = max(abs(dir./w2));
    if err<1e-13, break; end
    limit = space.lo; limit(dir>0) = space.hi(dir>0);
    use = dir~=0;
    alpha = min(1, .995*min((limit(use)-x(use))./dir(use)));
    slope = 200*(grad.'*dir)*sum(weight);
    old = risk(x);
    while alpha>1e-12 && risk(x+alpha*dir)>old+.01*alpha*slope+1e-13*max(1, old)
        alpha = alpha/2;
    end
    assert(alpha>1e-12, 'Unstable WAPE step');
    x = x+alpha*dir;
end
assert(err<1e-13, 'WAPE approximation did not converge');
action = center; action(i) = x;
line = struct('x', action, 'risk', [risk(x);initial], 'stats', stats, ...
    'sums', sums, 'approx', true);
end

function space = free_cells(h)
fixed = h.lo==h.hi;
v = zeros(size(fixed)); v(fixed) = h.lo(fixed);
while true
    i = find(~fixed);
    C = h.C(:, i); b = h.b-h.C*v;
    d = sqrt(sum(C.^2, 2)); use = d>0;
    E = zeros(0, numel(i)); y = zeros(0, 1);
    if any(use)
        B = C(use, :)./d(use);
        [V, W] = eig(B*B.');
        val = diag(W); k = val>1e-12*max(val);
        U = V(:, k).'./sqrt(val(k));
        E = U*B; y = U*(b(use)./d(use));
    end
    z = E.'*y;
    assert(all(abs(C*z-b)<=1e-9*max(1, abs(b))), ...
        'Inconsistent exact observations');
    pin = find(sum(E.^2, 1)>=1-1e-12);
    if isempty(pin), break; end
    v(i(pin)) = z(pin); fixed(i(pin)) = true;
    assert(all(v(fixed)>=h.lo(fixed)-1e-10 & v(fixed)<=h.hi(fixed)+1e-10), ...
        'An exact amount contradicts a bound');
end
space = struct('i', i, 'v', v, 'lo', h.lo(i), 'hi', h.hi(i), 'E', E, 'y', y);
end

% Condition on the reported sums in the space of the reports.
% This avoids a full covariance matrix for all the cells.
function fit = epfit(m, sd, space, A, b, noise, totals, want)
i = space.i; u = m(i); d = sd(i);
assert(all(d>0), 'Nonpositive prior SD');
lo = (space.lo-u)./d; hi = (space.hi-u)./d;
B = A.*d.'; r = b-A*u;
tau = zeros(size(i)); eta = tau;
for iteration=1:150
    v = 1./(1+tau); a = v.*eta;
    D = B.*sqrt(v).';
    if ~isempty(B)
        L = chol(D*D.'+diag(noise), 'lower');
        Z = L\[r-B*a, D];
        z = Z(:, 1); U = Z(:, 2:end);
        mu = a+sqrt(v).*(U.'*z);
        var = v.*(1-sum(U.^2, 1).');
        logZ = -sum(log(diag(L)))-.5*sum(z.^2);
    else
        mu = a; var = v; U = D; logZ = 0;
    end
    den = 1-tau.*var;
    assert(all(var>0 & den>0), 'Singular Gaussian conditioning');
    t = (mu-eta.*var)./den; s = sqrt(var./den);
    l = (lo-t)./s; h = (hi-t)./s;
    % Subtract survival probabilities in the right tail.
    side = 1-2*(l>0);
    mass = side.*(F(side.*h)-F(-abs(l)));
    assert(all(mass>1e-9), 'EP encountered severe truncation');
    f = density(l); g = density(h);
    delta = (f-g)./mass;
    lf = l.*f; hg = h.*g;
    lf(~isfinite(l)) = 0; hg(~isfinite(h)) = 0;
    factor = 1+(lf-hg)./mass-delta.^2;
    assert(all(factor>1e-7), 'EP encountered a very narrow bound');
    residual = max([abs((t+s.*delta-mu)./s);abs(factor-den)]);
    if residual<1e-13, break; end
    prec = max(0, 1./factor-1)./s.^2;
    tau = tau+.65*(prec-tau);
    eta = eta+.65*(prec.*t+delta./(s.*factor)-eta);
end
assert(residual<1e-13, 'Bound approximation did not converge');
c0 = log(mass)-.5*log(factor)+.5*((t./s).^2-(t./s+delta).^2./factor);
fit.logZ = logZ+sum(c0+.5*(log(v)+eta.*a));
if ~want, return; end
fit.x = space.v; fit.x(i) = u+d.*mu;
fit.sigma = d.*sqrt(var); fit.loc = u+d.*t; fit.scale = d.*s;
fit.l = l; fit.mass = mass;
if isempty(totals), return; end
X = totals(:, i).*(d.*sqrt(v)).';
fit.sums = totals*fit.x;
P = X*U.';
v0 = sum(X.^2, 2);
vv = v0-sum(P.^2, 2);
k = vv<1e-7*v0;
if any(k)
    Q = P(k, :);
    z = L.'\Q.';
    vv(k) = sum((X(k, :)-Q*U).^2, 2)+(z.^2).'*noise;
end
fit.sumsd = sqrt(max(0, vv));
end

function y = quantiles(M, S, cdf, w, level)
tail = (1-level)/2;
y = zeros(size(M, 1), 2);
for j=1:2
    a = min(M-14*S, [], 2); b = max(M+14*S, [], 2);
    for step=1:52
        t = (a+b)/2;
        left = cdf(t)*w<tail;
        a(left) = t(left); b(~left) = t(~left);
    end
    y(:, j) = (a+b)/2; tail = 1-tail;
end
end

function y = F(x)
y = erfc(-x/sqrt(2))/2;
end

function y = density(x)
y = exp(-.5*x.^2)/sqrt(2*pi);
end
