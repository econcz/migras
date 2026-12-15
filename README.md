# migras 1.0.0 — Imputation-Initialized Generalized RAS

Use MATLAB R2016b+ or GNU Octave 11+. From the parent of the sibling
packages add `migras`, `mtmpinvi` 1.1.3 and the desired backend:

```matlab
addpath('migras','mtmpinvi','mtmpinvl2','mclspl2')  % L2; no toolbox needed
% MATLAB general backend: also addpath('mtmpinv','mclsp')
```

The L2 dependencies are `mtmpinvl2` and `mclspl2` 1.1.2. The general
MATLAB backend uses `mtmpinv` and `mclsp` 1.1.2 and Optimization Toolbox.
Stock `tmpinvi` selects L2 for `'l2',true` or explicit `'alpha',1`.
To use the general backend at default Ridge, set `'l2',false` and omit
`alpha`. GNU Octave supports L2 only. The standalone `igras_balance`
needs only this package.

```matlab
r = [8.9 -6.2]; c = [5.4 -6 3.3];
v = [2.59 -2.53 3.59; NaN -4.91 NaN];
f = igras('b_row',r, 'b_col',c, 'ival',v, 'r',1, 'alpha',1, ...
          'gras_tolerance',1e-12, 'update',true);
disp(f.x_seed) % [4 -1.21 5; 1.1 -5 -2]
disp(f.x)      % [4.4 -1 5.5; 1 -5 -2.2]
disp(f.data)   % [2.59 -2.53 3.59; 1 -4.91 -2.2]
g = igras_balance(f.x_seed,r,c,'tolerance',1e-12);
assert(isequal(f.x,g.x))
```

`help igras` and `help igras_balance` describe options and results.
`igras` passes ordinary name-value options to `tmpinvi` once, including
hooks and reduced fits (e.g. `'reduced',[3 3]` on a 4×4 table). `ibounds`
overrides `bounds` and may be a function of the processed prior. Model
checks in `f.fit` apply before balancing. `f.gras` checks the entire
balanced `f.x`. Soft observations restored in `f.data` by `update` can
disturb its margins. Accounting balance alone does not measure accuracy.

**Pure GRAS.** To skip the imputation, pass `'impute',false` (only this package is then needed):

```matlab
h = igras('b_row',[13.75 -8.5], 'b_col',[8.5 -5.25 2], ...
          'ival',[4 -1 3; 1 -5 -2], 'impute',false);
disp(h.x)      % [8 -0.25 6; 0.5 -5 -4]
```

The first stage is not run, so `ival` must be complete and its zeros are
structural. Bounds and an exact zero diagonal still apply. Solver options,
hooks, `update` and a soft zero diagonal are errors, and `fit` is empty. `igras_balance` does the
same and returns only the balancing result.

**Precision.** A row or column is accepted when its absolute gap is at most
`tolerance` times its scale: the largest of 1, the absolute target and the
largest absolute free cell of that row or column (fixed cells do not count).
The tolerance is therefore relative to the size of the cells, not of the total.
**A small net total of large cells can be missed completely or have the
opposite sign, even when the supplied table is returned unchanged.** With cells
near 1e6 and a target near 0, the gap can reach about 1e-4 at the default
`1e-10` and about 1 at `1e-6`. The warning `migras:precision` is given when a nonzero
target is missed by at least its own size. Check `row_error` and `col_error`,
the largest absolute gaps, against the precision you need in your units, and
tighten the tolerance if necessary.

A looser tolerance such as `1e-6` needs fewer sweeps and suits tables in which
such gaps are immaterial. Tolerances below about `1e-14` may be unattainable in
double precision and end in a convergence error. Slowly converging, nearly
decomposable tables may need a looser tolerance or a higher sweep limit.
`error` is the maximum of the individually scaled gaps; `seed_error` is the
same for the supplied seed, before fixed values are installed. The comparison
uses unrounded gaps and cutoffs; reported errors are rounded.

The signed sweeps follow [Temurshoev, Miller & Bouwmeester
(2013)](https://doi.org/10.1080/09535314.2012.746645). Errors use
`migras:input`, `:support`, `:numeric`, `:bounds` or `:convergence`;
solver and user-hook errors propagate.

Test from the parent directory with `addpath('migras/tests'); test_migras`.
Changes between versions are listed in [CHANGELOG.md](CHANGELOG.md). The same
estimator is available for Python ([pyigras](https://github.com/econcz/pyigras)),
R ([rigras](https://github.com/econcz/rigras)), Julia
([ImputedGRAS.jl](https://github.com/econcz/ImputedGRAS.jl)) and Stata
([igras](https://github.com/econcz/stata-igras)).
The intentionally conflicting reduced prior produces first-stage warnings.
