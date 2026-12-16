# migras — Imputation-Initialized Generalized RAS for MATLAB and GNU Octave

[![View migras on File Exchange](https://www.mathworks.com/matlabcentral/images/matlab-file-exchange.svg)](https://www.mathworks.com/matlabcentral/fileexchange/185565-migras)

![migras: fill the gaps, hit every total, keep every sign](resources/migras.png)

**Imputation-Initialized Generalized RAS (iGRAS)** completes and balances tables with known row and column totals, such as input–output tables, supply and use tables, social accounting matrices and transaction matrices. It works in two stages: [mtmpinvi](https://github.com/econcz/mtmpinvi "Interactive Tabular Matrix Problems via Pseudoinverse Estimation") first estimates the missing cells of a table (the *seed*), and the Generalized RAS method (GRAS) of Temurshoev, Miller and Bouwmeester (2013) then rescales the whole seed so that it meets the totals exactly within a tolerance, keeping its zeros and the signs of its cells.

The second stage can be used on its own ("pure GRAS"): a complete table, e.g. last year's accounts, is rebalanced to new totals without the imputation (`igras_balance` or `igras(..., 'impute', false)`); it then needs no other package.

GRAS is described in Temurshoev, Miller and Bouwmeester (2013) and the first-stage estimator in Bolotov (2025), see [Bibliography](#bibliography). Version 1.0.2 of migras implements the methodology of version 1.0.2 of [pyigras](https://github.com/econcz/pyigras) and [rigras](https://github.com/econcz/rigras); the [MATLAB-specific differences](#matlab-specific-differences) are listed below. Changes between versions are listed in [CHANGELOG.md](CHANGELOG.md).

The same estimator is available in Python ([pyigras](https://github.com/econcz/pyigras)), R ([rigras](https://github.com/econcz/rigras)), Julia ([ImputedGRAS.jl](https://github.com/econcz/ImputedGRAS.jl)) and Stata ([`igras`](https://github.com/econcz/stata-igras)). They follow the same methodology and return the same tables up to rounding, and their READMEs and help files contain similar examples with their output.

## Contents

- [Installation](#installation)
- [Quick Start](#quick-start)
- [How iGRAS Works](#how-igras-works): [In Plain Terms](#in-plain-terms), [A Worked Example](#a-worked-example), [The Two Stages](#the-two-stages), [Formal Statement](#formal-statement), [Stopping and Precision](#stopping-and-precision), [Zeros, Signs, Fixed Cells and Bounds](#zeros-signs-fixed-cells-and-bounds), [Rounding Safeguards](#rounding-safeguards), [Pure GRAS](#pure-gras), [Fitted Table and Completed Data](#fitted-table-and-completed-data-update), [Relation to RAS and IPF](#relation-to-ras-and-iterative-proportional-fitting), [Applications](#applications)
- [Examples](#examples):
  [1. Pure GRAS](#1-pure-gras-rebalancing-a-complete-table),
  [2. Fixed Cells, an Exact Zero Diagonal and Bounds](#2-fixed-cells-an-exact-zero-diagonal-and-bounds),
  [3. Precision](#3-precision-small-totals-of-large-cells),
  [4. Convergence and the Sweep Limit](#4-convergence-and-the-sweep-limit),
  [5. `'update'`](#5-update-restoring-the-observed-cells),
  [6. Hooks and Callable Bounds](#6-hooks-and-callable-bounds),
  [7. Reading the Diagnostics](#7-reading-the-diagnostics),
  [8. A Larger Table](#8-a-larger-table-occupational-mobility)
- [User Reference](#user-reference): [igras](#igras), [igras_balance](#igras_balance), [Returns](#returns)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Limitations](#limitations)
- [MATLAB-Specific Differences](#matlab-specific-differences)
- [Tests](#tests)
- [What's New in 1.0.2](#whats-new-in-102)
- [Citing](#citing)
- [Acknowledgments](#acknowledgments) · [Bibliography](#bibliography) · [License](#license)

## Installation

**MATLAB.** For imputation, install [mtmpinvi 1.1.3 or later](https://www.mathworks.com/matlabcentral/fileexchange/185407-mtmpinvi) and its dependencies from File Exchange (Add-Ons › Get Add-Ons). The `mtmpinvi.mltbx` on GitHub is version 1.1.2, which is too old for migras. Then install [migras from File Exchange](https://www.mathworks.com/matlabcentral/fileexchange/185565-migras) or open `migras.mltbx` from the [latest release](https://github.com/econcz/migras/releases/latest).

**GNU Octave.** Install the L2 dependencies in order, then migras. Run `pkg load migras` in each new session.

```octave
pkg install "https://github.com/econcz/mclspl2/releases/download/v1.1.2/mclspl2-1.1.2.tar.gz"
pkg install "https://github.com/econcz/mtmpinvl2/releases/download/v1.1.2/mtmpinvl2-1.1.2.tar.gz"
pkg install "https://github.com/econcz/mtmpinvi/releases/download/v1.1.3/mtmpinvi-1.1.3.tar.gz"
pkg install "https://github.com/econcz/migras/releases/download/v1.0.2/migras-1.0.2.tar.gz"
pkg load migras
```

**Conda.** Run `conda install -c ilyabolotov matlab-migras` in an activated environment. This installs the sources and dependencies. Start MATLAB or Octave from the same shell and add the L2 packages to the path:

```matlab
root = fullfile(getenv('CONDA_PREFIX'), 'share', 'matlab');
addpath(fullfile(root, 'migras'), fullfile(root, 'mtmpinvi'), ...
        fullfile(root, 'mtmpinvl2'), fullfile(root, 'mclspl2'))
% For the general MATLAB backend, also run:
% addpath(fullfile(root, 'mtmpinv'), fullfile(root, 'mclsp'))
```

**From source.** Place the signed release sources for [migras](https://github.com/econcz/migras/tree/v1.0.2), [mtmpinvi](https://github.com/econcz/mtmpinvi/tree/v1.1.3) and the backend packages in sibling folders named as below. From their parent directory, run:

```matlab
addpath('migras', 'mtmpinvi', 'mtmpinvl2', 'mclspl2')  % L2 backend; no toolbox
% general backend (MATLAB only): also addpath('mtmpinv', 'mclsp')
```

migras is written for MATLAB R2016b or later and GNU Octave 11 or later; it was tested on MATLAB R2026b and GNU Octave 11.3.

- **Dependencies.** Imputation needs [mtmpinvi](https://github.com/econcz/mtmpinvi) 1.1.3 or later and a backend: the toolbox-free L2 backend [mtmpinvl2](https://github.com/econcz/mtmpinvl2) and [mclspl2](https://github.com/econcz/mclspl2) 1.1.2 (selected by `'l2', true` or `'alpha', 1`; the only one in GNU Octave), or the general backend [mtmpinv](https://github.com/econcz/mtmpinv) and [mclsp](https://github.com/econcz/mclsp) 1.1.2 with the Optimization Toolbox (`'l2', false`). The GRAS stage (`igras_balance`) needs only this package.

## Quick Start

A 2 × 3 table with two unknown cells is completed by TMPinvi and balanced by GRAS:

```matlab
% a 2 x 3 table: two cells unknown (NaN), the others observed
v     = [2.59 -2.53 3.59;
         NaN  -4.91 NaN];
b_row = [8.9 -6.2];                               % row totals
b_col = [5.4 -6 3.3];                             % column totals

f = igras('b_row', b_row, 'b_col', b_col, 'ival', v, 'r', 1, 'alpha', 1, ...
          'gras_tolerance', 1e-12);

disp('seed from TMPinvi (x_seed):'); disp(round(f.x_seed, 4))
disp('balanced table (x):');         disp(round(f.x, 4))
fprintf('row sums:    %s\n', mat2str(round(sum(f.x, 2).', 4)))
fprintf('column sums: %s\n', mat2str(round(sum(f.x, 1), 4)))
fprintf('GRAS sweeps: %d  converged: %d\n', f.gras.iterations, ...
        f.gras.converged)
```

Output:

```text
seed from TMPinvi (x_seed):
    4.0000   -1.2100    5.0000
    1.1000   -5.0000   -2.0000

balanced table (x):
    4.4000   -1.0000    5.5000
    1.0000   -5.0000   -2.2000

row sums:    [8.9 -6.2]
column sums: [5.4 -6 3.3]
GRAS sweeps: 22  converged: 1
```

Look first at `f.x`, the balanced table, and at `f.gras.converged`. The seed `f.x_seed` is the TMPinvi estimate: it fills the two unknown cells and moves the observed ones (observations are soft in TMPinvi), but its totals are only approximately met. GRAS then rescales it until every row and column total holds.

- **The totals hold within the tolerance.** The row and column sums of `x` are the targets; `f.gras.row_error` and `f.gras.col_error` give the largest absolute gaps.
- **The structure of the seed is kept.** Zeros stay zero, positive cells stay positive and negative cells negative.
- **Failure is explicit.** A table that cannot be balanced raises an error; it is never returned silently.

## How iGRAS Works

### In Plain Terms

- You have a table whose row and column totals are known, but some cells are missing or out of date.
- **Stage 1 (imputation)** guesses the missing cells from the totals and the cells you know: TMPinvi finds the table that comes closest to the totals and to your known cells at the same time. The result, the *seed*, is a complete table, but its totals are usually not exactly right.
- **Stage 2 (GRAS)** makes the totals exact. It goes through the rows one by one and stretches or shrinks each row so that it adds up to its total: the positive cells are multiplied by one factor and the negative cells are divided by the same factor. Then it does the same for the columns. Fixing the columns spoils the rows a little, so it repeats rows and columns (one round is a *sweep*) until every row and column is within the tolerance.

Three properties matter most in practice:

- **The pattern of the seed is preserved.** GRAS only rescales cells: an empty cell stays empty, and no cell changes its sign. Large cells absorb larger changes than small ones.
- **Every cell moves in proportion.** The balanced table can be written as a row factor times a column factor times the seed cell (divided by them for negative cells), so the relative structure within each row and column is kept as far as the totals allow.
- **The totals are met, the seed is not reproduced.** If the seed and the totals disagree a lot, the balanced cells may be far from the seed; GRAS does not say which of them is right.

### A Worked Example

Take the complete seed and new totals of [Example 1](#1-pure-gras-rebalancing-a-complete-table):

| | col 1 | col 2 | col 3 | row sum | target |
|---|---:|---:|---:|---:|---:|
| row 1 | 4 | −1 | 3 | 6 | 13.75 |
| row 2 | 1 | −5 | −2 | −6 | −8.5 |
| column sum | 5 | −6 | 1 | | |
| target | 8.5 | −5.25 | 2 | | |

1. **Row pass.** Row 1 has positive mass *p* = 4 + 3 = 7 and negative mass *n* = 1. GRAS looks for a factor *z* with *p*·*z* − *n*/*z* = 13.75, i.e. *z* = 2.0345: the positive cells are multiplied by 2.0345 and the negative cell is divided by it, giving 8.138, −0.4915 and 6.1035, which add up to 13.75. Row 2 (*p* = 1, *n* = 7, target −8.5) gives *z* = 0.7562 and the cells 0.7562, −6.6116 and −2.6446.
2. **Column pass.** The columns now add up to 8.8943, −7.1031 and 3.4589. The same rule gives the column factors 0.9557, 1.353 and 0.8422, and the table becomes

   ```text
       7.7773   -0.3633    5.1402
       0.7227   -4.8867   -3.1402
   ```

   whose columns are right, but whose rows add up to 12.5542 and −7.3042.
3. **Repeat.** Each further sweep reduces the gaps. After 28 sweeps all gaps are below the default tolerance and the result is

   ```text
       8.0000   -0.2500    6.0000
       0.5000   -5.0000   -4.0000
   ```

   It equals the seed with the row factors *r* = (4, 1) and the column factors *s* = (0.5, 1, 0.5) applied: positive cells are *r*ᵢ·*s*ⱼ·*a*ᵢⱼ (4·0.5·4 = 8, 4·0.5·3 = 6, 1·0.5·1 = 0.5) and negative cells *a*ᵢⱼ/(*r*ᵢ·*s*ⱼ) (−1/4 = −0.25, −5/1 = −5, −2/0.5 = −4).

With imputation, the same balancing is applied to the seed estimated by TMPinvi (the [Quick Start](#quick-start)).

### The Two Stages

1. **Imputation.** `igras` calls `tmpinvi` (mtmpinvi) exactly once, with the totals, the prior `'ival'` (`NaN` for missing cells) and all other options passed through unchanged (`'alpha'`, `'r'`, `'reduced'`, bounds, hooks, …). Its fitted table becomes the seed `x_seed`; its diagnostics are kept in `fit`, `model`, `check`, `sweeps` and `converged`.
2. **Balancing.** The whole fitted table, observed and imputed cells alike, is balanced by `igras_balance` to the same totals. The result is `x`, and the balancing diagnostics are in `gras`.

The first stage requires ungrouped equality totals: grouped totals (`'i'`, `'j'` > 1, `'S'`), `'Z'` and `'symmetric', true` are rejected, and a fit with replaced cells (cells that TMPinvi set to `replace_value`) cannot be balanced.

### Formal Statement

**Notation.** Let **A** = (*a*ᵢⱼ) ∈ ℝᵐˣⁿ be the seed, **u** ∈ ℝᵐ the row totals and **v** ∈ ℝⁿ the column totals, with Σᵢ *u*ᵢ = Σⱼ *v*ⱼ. A cell is *fixed* if its lower and upper bounds coincide, *l*ᵢⱼ = *h*ᵢⱼ = *c*ᵢⱼ (an exact zero diagonal sets *c*ᵢᵢ = 0); the remaining cells form the free set 𝓕. Split the free cells into their positive and negative parts, *p*ᵢⱼ = max(*a*ᵢⱼ, 0) and *n*ᵢⱼ = max(−*a*ᵢⱼ, 0), and write the residual targets as *ũ*ᵢ = *u*ᵢ − Σⱼ∉𝓕 *c*ᵢⱼ and *ṽ*ⱼ = *v*ⱼ − Σᵢ∉𝓕 *c*ᵢⱼ.

**Problem.** GRAS (Temurshoev, Miller and Bouwmeester, 2013) seeks row multipliers **r** > 0 and column multipliers **s** > 0 such that the table

*x*ᵢⱼ = *r*ᵢ *s*ⱼ *p*ᵢⱼ − *n*ᵢⱼ / (*r*ᵢ *s*ⱼ) for (*i*, *j*) ∈ 𝓕, *x*ᵢⱼ = *c*ᵢⱼ otherwise,

satisfies Σⱼ *x*ᵢⱼ = *u*ᵢ for every row and Σᵢ *x*ᵢⱼ = *v*ⱼ for every column. Its solution minimizes the information loss Σ |*a*ᵢⱼ| *z*ᵢⱼ ln(*z*ᵢⱼ / e) over the ratios *z*ᵢⱼ = *x*ᵢⱼ / *a*ᵢⱼ subject to the totals; consequently *x*ᵢⱼ = 0 whenever *a*ᵢⱼ = 0 and sign(*x*ᵢⱼ) = sign(*a*ᵢⱼ) for every free cell.

**Algorithm.** Starting from *P*⁽⁰⁾ = (*p*ᵢⱼ) and *N*⁽⁰⁾ = (*n*ᵢⱼ), sweep *k* = 1, 2, … consists of

1. a **row step**: for each row *i*, with *P*ᵢ = Σⱼ *p*ᵢⱼ and *N*ᵢ = Σⱼ *n*ᵢⱼ, the factor ρᵢ > 0 is the positive root of *P*ᵢ ρ − *N*ᵢ / ρ = *ũ*ᵢ,

   ρᵢ = (*ũ*ᵢ + √(*ũ*ᵢ² + 4 *P*ᵢ *N*ᵢ)) / (2 *P*ᵢ) if *P*ᵢ > 0, and ρᵢ = −*N*ᵢ / *ũ*ᵢ if *P*ᵢ = 0,

   and the cells are updated as *p*ᵢⱼ ← ρᵢ *p*ᵢⱼ and *n*ᵢⱼ ← *n*ᵢⱼ / ρᵢ;
2. a **column step**: the same with the column sums of the updated cells, the targets *ṽ*ⱼ and the factors σⱼ.

A row (column) is feasible only if its free cells can reach the residual target with their signs: *ũ*ᵢ > 0 requires *P*ᵢ > 0, *ũ*ᵢ < 0 requires *N*ᵢ > 0, and a line without free nonzero cells requires a zero residual target. Otherwise the problem is rejected before the first sweep.

**Stopping rule.** For each row define the gap *e*ᵢ = |Σⱼ *x*ᵢⱼ − *u*ᵢ| and the scale ωᵢ = max(1, |*u*ᵢ|, maxⱼ∈𝓕 |*x*ᵢⱼ|), and likewise for each column. The iterate is accepted when *e* ≤ τ ω holds for every row and every column, where τ is the tolerance. The test is made on the seed (sweep 0) and after every completed sweep, in unrounded double precision; the reported error is maxᵢ,ⱼ *e*/ω, and a run that has not met the test after the sweep limit *K* is an error. The returned table therefore satisfies |Σⱼ *x*ᵢⱼ − *u*ᵢ| ≤ τ ωᵢ and |Σᵢ *x*ᵢⱼ − *v*ⱼ| ≤ τ ωⱼ, not exact equality.

**Imputation.** With imputation, **A** is the fitted table **X̂** of one TMPinvi estimation: the allocation problem with the row and column totals as constraint rows and the observed cells of the prior as model rows, solved by the two-step CLSP estimator of Bolotov (2025). GRAS is then applied to the whole of **X̂**, observed and imputed cells alike.

### Stopping and Precision

The test is made at the start (sweep 0) and after every completed sweep, on unrounded values. A row or column is accepted when its absolute gap is at most `tolerance` times its *scale*: the largest of 1, the absolute target and the largest absolute free cell of that row or column (fixed cells do not count). The tolerance is therefore relative to the size of the data, whatever their units.

**A small net total of large cells can be missed completely or have the opposite sign, even when the supplied table is returned unchanged.** With cells near 1e6 and a target near 0, the gap can reach about 1e-4 at the default `1e-10` and about 1 at `1e-6` ([Example 3](#3-precision-small-totals-of-large-cells)). The warning `migras:precision` is issued when a nonzero target is missed by at least its own size. Check `row_error` and `col_error`, the largest absolute gaps, against the precision you need in your units, and tighten the tolerance if necessary.

- **Looser tolerances.** A tolerance such as `1e-6` needs fewer sweeps and suits tables in which such gaps are immaterial.
- **Tighter tolerances.** Double precision holds 15–16 significant digits, so tolerances below about `1e-14` may be unattainable and end in a convergence error.
- **Slow tables.** Nearly decomposable tables (blocks joined by a few small cells) converge slowly and may need a looser tolerance or a higher sweep limit ([Example 4](#4-convergence-and-the-sweep-limit)).
- **Reported errors.** `error` is the maximum of the individually scaled gaps of the result and `seed_error` the same for the supplied seed (before fixed values are installed); `row_error` and `col_error` are absolute.

### Zeros, Signs, Fixed Cells and Bounds

- **Zeros are structural.** A zero cell of the seed stays zero; a line without nonzero free cells can only meet a total equal to its fixed cells.
- **Signs are kept.** Positive free cells stay positive and negative ones negative.
- **Fixed cells.** A cell whose lower and upper bounds are equal is fixed at that value and excluded from the balancing; `'zero_diagonal', 'exact'` fixes the diagonal at zero.
- **Bounds are checked, not imposed.** GRAS cannot enforce general bounds while rescaling: a result that violates them raises a `migras:bounds` error ([Example 2](#2-fixed-cells-an-exact-zero-diagonal-and-bounds)).

### Rounding Safeguards

An exactly balanced line keeps the factor one. A sole free nonzero cell receives the residual target directly, and two opposite cells at zero net share one scaled geometric mean. Negative targets use the reciprocal factor so that opposite totals are treated alike. For subnormal cells or a stalled table, GRAS can resolve successive single-cell lines directly; this shortcut is accepted only if all signs and both sets of totals match exactly. Large sums and ratios use scaled arithmetic.

### Pure GRAS

`igras_balance(seed, b_row, b_col)` balances a complete table without the first stage and needs only this package. `igras('b_row', R, 'b_col', C, 'ival', V, 'impute', false)` does the same and returns the struct of `igras`: `'ival'` must then be complete and finite (its zeros are structural), `'bounds'`, `'ibounds'` and `'zero_diagonal', 'exact'` still apply, while solver options, hooks, `'update'` and a soft zero diagonal (`'zero_diagonal', true`) are errors; `fit` and the other first-stage fields are empty.

### Fitted Table and Completed Data (`'update'`)

`x` is the balanced table and meets the totals. By default `data` is a copy of `x`. With `'update', true`, `data` takes the observed (non-`NaN`) cells of the prior and the imputed cells of `x`; its totals then generally no longer hold ([Example 5](#5-update-restoring-the-observed-cells)). The table passed to GRAS is always the full fit.

### Relation to RAS and Iterative Proportional Fitting

For a nonnegative seed, GRAS reduces to the classical RAS method of input–output analysis (Stone, 1961; Bacharach, 1970), which is the same algorithm as iterative proportional fitting (IPF) in statistics (Deming and Stephan, 1940) and as the Sinkhorn–Knopp scaling of matrices. Each row step then multiplies a row by the ratio of its target to its current sum, each column step does the same for a column, and the solution is the biproportional table **X** = diag(**r**) **A** diag(**s**). It minimizes the Kullback–Leibler divergence from the seed subject to the totals, and it preserves every cross-product (odds) ratio *x*ᵢⱼ *x*ₖₗ / (*x*ᵢₗ *x*ₖⱼ) of the seed: the totals are imposed, while the interaction structure of the seed is retained ([Example 8](#8-a-larger-table-occupational-mobility)).

Classical RAS fails for tables with negative entries, which occur in practice as changes in inventories, net taxes on products, subsidies, net exports and the balancing items of social accounting matrices. Junius and Oosterhaven (2003) generalized the method by treating the positive and negative parts of the table separately, and Temurshoev, Miller and Bouwmeester (2013) gave the closed-form multipliers and the information-loss objective used here. The algorithm is therefore applicable to signed tables, preserves the sign of every cell and coincides with RAS when no cell is negative.

iGRAS adds a first stage to this scheme. Classical RAS and GRAS require a complete seed; a missing cell is either set to zero, in which case it remains zero, or filled in by an ad hoc rule. iGRAS estimates the missing cells by TMPinvi from the totals and the observed cells, so that the seed is consistent with the available information before it is balanced.

### Applications

Typical applications are the following:

- **Updating input–output tables and social accounting matrices.** A table for a base year is rebalanced to the row and column totals of a later year (pure GRAS), with the base-year structure serving as the seed. This is the standard use of RAS and GRAS in national accounting.
- **Completing partially observed tables.** Supply and use tables, regional input–output tables and bilateral trade matrices are often observed only in part. iGRAS imputes the unobserved cells from the totals and the observed cells and then balances the complete table.
- **Regionalization and disaggregation.** A national table, or a table at a coarser level of detail, provides the seed for a regional or more detailed table whose totals are known from other sources.
- **Contingency tables.** Two-way frequency tables are adjusted to known marginal distributions (raking, post-stratification), as in survey weighting; this is the IPF case without negative cells.

Pure GRAS is appropriate when a complete and trusted seed is available and only the totals have changed. The imputation stage is appropriate when cells are missing, or when a seed must be constructed from the totals and partial observations alone. In either case, the balanced table reproduces the totals; it is not a substitute for direct observation of the cells, and its quality depends on the quality of the seed.

## Examples

Each example below (and the Quick Start) is self-contained; the output shown was produced by running it with migras 1.0.2, mtmpinvi 1.1.3 and the L2 backend on MATLAB R2026b (empty lines of the display removed).

### 1. Pure GRAS: Rebalancing a Complete Table

A complete signed table is rebalanced to new totals, with `igras_balance` and with `igras(..., 'impute', false)`.

```matlab
seed  = [4 -1  3;
         1 -5 -2];
b_row = [13.75 -8.5];
b_col = [8.5 -5.25 2];

g = igras_balance(seed, b_row, b_col);            % balancing only
h = igras('b_row', b_row, 'b_col', b_col, 'ival', seed, ...
          'impute', false);                       % the same via igras

disp('balanced table:'); disp(g.x)
fprintf('sweeps: %d  converged: %d\n', g.iterations, g.converged)
fprintf('same table from igras(''impute'', false): %d  fit empty: %d\n', ...
        isequal(g.x, h.x), isempty(h.fit))

% the answer is r_i*s_j*a_ij for positive cells and a_ij/(r_i*s_j) for
% negative cells, with row factors r = (4, 1), column factors
% s = (0.5, 1, 0.5)
k = [4; 1] * [0.5 1 0.5];
expected = seed .* k;
expected(seed < 0) = seed(seed < 0) ./ k(seed < 0);
fprintf('check of the factors: %d\n', max(abs(g.x(:) - expected(:))) < 1e-9)
```

Output:

```text
balanced table:
    8.0000   -0.2500    6.0000
    0.5000   -5.0000   -4.0000

sweeps: 28  converged: 1
same table from igras('impute', false): 1  fit empty: 1
check of the factors: 1
```

- The worked example in [A Worked Example](#a-worked-example) follows the first sweep of this table.
- `igras(..., 'impute', false)` returns the same table; its `fit` is empty because TMPinvi is not called.

### 2. Fixed Cells, an Exact Zero Diagonal and Bounds

A 3 × 3 table is balanced with all cells free, with one fixed cell, with an exact zero diagonal and with bounds that the result violates.

```matlab
seed  = [1 2 3;
         4 1 1;
         2 5 1];
b_row = [7 6 9];
b_col = [8 9 5];

free  = igras_balance(seed, b_row, b_col);
fixed = NaN(9, 2);
fixed(3, :) = [3 3];                    % x(1, 3) = 3 (row-major position 3)
held  = igras_balance(seed, b_row, b_col, 'bounds', fixed);
zero  = igras_balance(seed, b_row, b_col, 'zero_diagonal', 'exact');

disp('all cells free:');      disp(round(free.x, 4))
disp('x(1, 3) fixed at 3:');  disp(round(held.x, 4))
disp('exact zero diagonal:'); disp(round(zero.x, 4))
try
    igras_balance(seed, b_row, b_col, 'bounds', [0 5]);  % every cell in [0, 5]
catch e
    fprintf('%s: %s\n', e.identifier, e.message)
end
```

Output:

```text
all cells free:
    1.3458    2.4565    3.1978
    4.2070    0.9599    0.8331
    2.4472    5.5836    0.9692

x(1, 3) fixed at 3:
    1.4252    2.5748    3.0000
    4.1439    0.9358    0.9203
    2.4309    5.4894    1.0797

exact zero diagonal:
         0    2.9491    4.0509
    5.0509         0    0.9491
    2.9491    6.0509         0

migras:bounds: Balanced table violates bounds.
```

- Bounds are one `[low high]` pair for all cells or an m·n × 2 matrix with one pair per cell in row-major order, with `NaN` for an open end; equal ends fix a cell.
- The bounds `[0 5]` are not imposed during balancing: the balanced cell x(3, 2) = 5.58 exceeds 5, so a `migras:bounds` error is raised instead of returning a table.

### 3. Precision: Small Totals of Large Cells

Row 1 nets two cells of about 1e6 to a total of 1. The tolerance is relative to the cells, so a loose tolerance accepts the seed, whose row total is 0.

```matlab
seed  = [1e6 -1e6;
         2    3];
b_row = [1 5];
b_col = [1000003 -999997];

state = warning('off', 'migras:precision');      % report it below instead
for tol = [1e-10 1e-4]
    lastwarn('');
    g = igras_balance(seed, b_row, b_col, 'tolerance', tol);
    fprintf('tolerance %g: sweeps %d, row sums %s, row_error %.3g\n', ...
            tol, g.iterations, mat2str(round(sum(g.x, 2).', 6)), ...
            g.row_error)
    [msg, id] = lastwarn;
    if ~isempty(msg), fprintf('  warning %s: %s\n', id, msg), end
end
warning(state);
```

Output:

```text
tolerance 1e-10: sweeps 2, row sums [1 5], row_error 4.88e-14
tolerance 0.0001: sweeps 0, row sums [0 5], row_error 1
  warning migras:precision: GRAS: row 1 misses its target 1 by 1 (nonzero targets missed by at least their own size: 1); tighten the tolerance if such totals matter.
```

- At `1e-4`, a gap of 1 is within 1e-4 × 1e6 = 100, so the seed is accepted at sweep 0 and the warning `migras:precision` reports the missed total (the example switches the warning off and prints it from `lastwarn`).
- At the default tolerance the total is met. Always compare `row_error` and `col_error` with the precision your totals need.

### 4. Convergence and the Sweep Limit

Too few sweeps for a tight tolerance raise an error; a looser tolerance or more sweeps succeed.

```matlab
seed  = [4 -1  3;
         1 -5 -2];
b_row = [13.75 -8.5];
b_col = [8.5 -5.25 2];

try
    igras_balance(seed, b_row, b_col, 'tolerance', 1e-12, 'iterations', 5);
catch e
    fprintf('%s: %s\n', e.identifier, e.message)
end
for tol = [1e-4 1e-12]
    g = igras_balance(seed, b_row, b_col, 'tolerance', tol, ...
                      'iterations', 1000);
    fprintf('tolerance %g: %d sweeps, error %.2e\n', tol, g.iterations, ...
            g.error)
end
```

Output:

```text
migras:convergence: GRAS did not converge in 5 sweeps at tolerance 1e-12 (error 0.00624029); allow more sweeps or a looser tolerance.
tolerance 0.0001: 11 sweeps, error 5.52e-05
tolerance 1e-12: 34 sweeps, error 7.38e-13
```

- The error message gives the scaled error reached; if it keeps shrinking with more sweeps, the table converges slowly rather than not at all.

### 5. `'update'`: Restoring the Observed Cells

With `'update', true` the completed data keep the observed cells as reported.

```matlab
v = [2.59 -2.53 3.59;
     NaN  -4.91 NaN];

% observed cells (ival) are soft in TMPinvi: x_seed and x move them, while
% 'update', true restores them in data (whose totals then no longer hold)
f = igras('b_row', [8.9 -6.2], 'b_col', [5.4 -6 3.3], 'ival', v, ...
          'r', 1, 'alpha', 1, 'gras_tolerance', 1e-12, 'update', true);

disp('x (balanced):'); disp(round(f.x, 4))
disp('data (observed cells restored, imputed cells from x):')
disp(round(f.data, 4))
fprintf('row sums of x:    %s\n', mat2str(round(sum(f.x, 2).', 4)))
fprintf('row sums of data: %s\n', mat2str(round(sum(f.data, 2).', 4)))
```

Output:

```text
x (balanced):
    4.4000   -1.0000    5.5000
    1.0000   -5.0000   -2.2000

data (observed cells restored, imputed cells from x):
    2.5900   -2.5300    3.5900
    1.0000   -4.9100   -2.2000

row sums of x:    [8.9 -6.2]
row sums of data: [3.65 -6.11]
```

- Use `x` when the totals matter and `data` when the observed cells must be kept as reported.

### 6. Hooks and Callable Bounds

`'preestimation'` completes the prior from outside information, a function `'ibounds'` derives sign restrictions from it, and `'postestimation'` reports the TMPinvi fit.

```matlab
prior  = @(v) [v(1, :); 1 v(2, 2) -2];   % fill the unknown cells
signs  = @(v) [zeros(6, 1) NaN(6, 1)] .* (reshape(v.', [], 1) > 0) + ...
              [NaN(6, 1) zeros(6, 1)] .* (reshape(v.', [], 1) < 0);
report = @(model) fprintf('TMPinvi fit: %s\n', model.status.step1);

v = [2.59 -2.53 3.59;
     NaN  -4.91 NaN];
f = igras('b_row', [8.9 -6.2], 'b_col', [5.4 -6 3.3], 'ival', v, ...
          'r', 1, 'alpha', 1, 'preestimation', prior, 'ibounds', signs, ...
          'postestimation', report);

disp('x_seed:'); disp(round(f.x_seed, 4))
disp('x:');      disp(round(f.x, 4))
fprintf('signs kept: %d\n', isequal(sign(f.x), sign(prior(v))))
```

Output:

```text
TMPinvi fit: converged
x_seed:
    4.0236   -1.2197    4.9903
    1.0486   -4.9847   -1.9847

x:
    4.4384   -1.0142    5.4758
    0.9616   -4.9858   -2.1758

signs kept: 1
```

- The hooks are those of mtmpinvi and run once, around the single TMPinvi fit; `'ibounds'` replaces `'bounds'` in both stages. Bounds are listed in row-major order, hence `reshape(v.', [], 1)`.
- `'preestimation'` returns the completed prior, which replaces `'ival'` (MATLAB values are copies, so `v` itself is not changed).

### 7. Reading the Diagnostics

The fields of `f.gras` describe the balancing, those of `f` the TMPinvi fit.

```matlab
v = [2.59 -2.53 3.59;
     NaN  -4.91 NaN];
f = igras('b_row', [8.9 -6.2], 'b_col', [5.4 -6 3.3], 'ival', v, ...
          'r', 1, 'alpha', 1);                    % default tolerance 1e-10

g = f.gras;
fprintf('converged: %d  sweeps: %d\n', g.converged, g.iterations)
fprintf('scaled error: seed %.3g, result %.3g\n', g.seed_error, g.error)
fprintf('largest absolute gaps: rows %.1e, columns %.1e\n', ...
        g.row_error, g.col_error)
fprintf('TMPinvi: full %d  replaced cells %d\n', f.full, nnz(f.replaced))
```

Output:

```text
converged: 1  sweeps: 18
scaled error: seed 0.125, result 6.43e-11
largest absolute gaps: rows 4.0e-10, columns 4.4e-16
TMPinvi: full 1  replaced cells 0
```

- At the default tolerance the largest row gap is 4e-10, against a tolerance of 1e-10 × 5.5 (the largest cell of row 1).
- `f.sweeps` and `f.converged` describe the TMPinvi fit (they are empty for a full fit); the GRAS sweeps are in `f.gras`.
- The column gap differs from the other ports in the last bit of the TMPinvi seed (4.4e-16 here, 6.7e-16 in pyigras): the stock first-stage fits agree up to rounding.

### 8. A Larger Table: Occupational Mobility

The 8 × 8 table of father's (origin) by son's (destination) occupational status in a British sample (Glass, 1954; Goodman, 1979), entered from R's `occupationalStatus` dataset, is used in two ways. In (a), the table is standardized to uniform margins (Mosteller, 1968): every row and column is rescaled to the same total, so that the result displays the association between origin and destination free of the marginal distributions. Since no cell is negative, GRAS coincides here with classical RAS (iterative proportional fitting). In (b), the four cells of classes 1 and 2 on the diagonal block are treated as unknown and estimated from the totals and the remaining cells, with nonnegativity bounds.

```matlab
% intergenerational occupational mobility in Britain: father's status
% (origin, rows) by son's status (destination, columns), 8 classes
% (Glass, 1954; Goodman, 1979); R's occupationalStatus
a = [50 19  26   8  7  11   6   2
     16 40  34  18 11  20   8   3
     12 35  65  66 35  88  23  21
     11 20  58 110 40 183  64  32
      2  8  12  23 25  46  28  12
     12 28 102 162 90 554 230 177
      0  6  19  40 21 158 143  71
      0  3  14  32 15 126  91 106];

% (a) pure GRAS (here classical RAS): standardize the table to uniform
% margins (Mosteller, 1968), so that only its association structure
% remains
u = repmat(sum(a(:)) / 8, 1, 8);
g = igras_balance(a, u, u);
disp('table standardized to uniform margins:'); disp(round(g.x, 1))
fprintf('sweeps: %d\n', g.iterations)

% RAS keeps every odds ratio of the seed
odds = @(x) x(2, 2) * x(7, 7) / (x(2, 7) * x(7, 2));
fprintf('odds ratio of classes 2 and 7: seed %.4f  standardized %.4f\n', ...
        odds(a), odds(g.x))

% (b) imputation: the cells of classes 1 and 2 on the diagonal block
% are unknown; the counts are bounded below by zero
v = a;
v(1:2, 1:2) = NaN;
f = igras('b_row', sum(a, 2), 'b_col', sum(a, 1), 'ival', v, ...
          'r', 1, 'alpha', 1, 'bounds', [0 NaN]);
disp('unknown cells, estimated vs. observed:')
disp([round(f.x(isnan(v)), 2) a(isnan(v))])
fprintf('GRAS sweeps: %d\n', f.gras.iterations)
```

Output:

```text
table standardized to uniform margins:
  Columns 1 through 7

  253.7000   69.6000   57.8000   14.2000   21.2000    8.4000    8.3000
   88.5000  159.8000   82.4000   34.9000   36.3000   16.7000   12.0000
   38.1000   80.3000   90.5000   73.6000   66.3000   42.3000   19.8000
   28.1000   36.9000   65.0000   98.7000   61.0000   70.7000   44.4000
   15.8000   45.7000   41.6000   63.8000  117.9000   55.0000   60.0000
   13.0000   21.9000   48.4000   61.6000   58.2000   90.7000   67.6000
         0   14.6000   28.0000   47.2000   42.1000   80.4000  130.5000
         0    8.3000   23.5000   43.1000   34.3000   73.0000   94.6000

  Column 8

    4.0000
    6.6000
   26.3000
   32.3000
   37.5000
   75.7000
   94.4000
  160.5000

sweeps: 28
odds ratio of classes 2 and 7: seed 119.1667  standardized 119.1667
unknown cells, estimated vs. observed:
   36.2500   50.0000
   29.7500   16.0000
   32.7500   19.0000
   26.2500   40.0000

GRAS sweeps: 0
```

- The standardized table has uniform totals and the odds ratios of the original table: the odds ratio of classes 2 and 7 is 119.1667 in both. RAS imposes the totals and retains the association structure of the seed ([Relation to RAS and Iterative Proportional Fitting](#relation-to-ras-and-iterative-proportional-fitting)); the two zero cells of the seed remain zero.
- In (b), the TMPinvi seed already meets the totals, so GRAS stops at sweep 0. The estimates reproduce the totals of the block but not its strong diagonal (36.25 and 26.25 against the observed 50 and 40): the totals alone do not identify the interaction within the block, and the seed spreads it evenly.

## User Reference

```matlab
f = igras('b_row', R, 'b_col', C, 'ival', V, 'bounds', [], 'ibounds', [], ...
          'update', false, 'zero_diagonal', false, ...
          'gras_tolerance', 1e-10, 'gras_iterations', 1000, ...
          'impute', true, ...)           % + the options of tmpinvi
g = igras_balance(seed, R, C, 'tolerance', 1e-10, 'iterations', 1000, ...
                  'bounds', [], 'zero_diagonal', false)
```

The full reference is in `help igras` and `help igras_balance`. Option names are matched case-insensitively.

### igras

`'b_row'`, `'b_col'` : *numeric vectors*<br>
Row and column totals (ungrouped equality totals with the same grand total).

`'ival'` : *numeric matrix*<br>
Prior table with `numel(R)` rows and `numel(C)` columns, with `NaN` for missing cells, passed to TMPinvi. With `'impute', false` it is the seed and must be complete and finite.

Other options<br>
Options of `tmpinvi` (e.g. `'alpha', 1` or `'l2', true` for the L2 backend, `'r'`, `'reduced', [3 3]` for blocks, `'preestimation'`, `'postestimation'`), passed unchanged. Grouped totals, `'Z'` and `'symmetric', true` are incompatible with balancing.

`'ibounds'`, `'bounds'` : default = `[]`<br>
Cell bounds as in mtmpinvi: one `[low high]` pair or one pair per cell (row-major, `NaN` for an open end). `'ibounds'` may also be a function handle of the processed prior and overrides `'bounds'`. The same bounds are used by GRAS: equal ends fix a cell, and the balanced table must satisfy them.

`'update'` : *logical*, default = `false`<br>
If true, `data` takes the observed cells of the prior and the imputed cells of `x`.

`'zero_diagonal'` : *logical* or `'exact'`, default = `false`<br>
`true` is a soft prior of TMPinvi only; `'exact'` fixes the diagonal at zero in both stages.

`'gras_tolerance'` : *double*, default = `1e-10`<br>
Stopping tolerance of GRAS, in (0, 1); see [Stopping and Precision](#stopping-and-precision).

`'gras_iterations'` : *integer*, default = `1000`<br>
Maximum number of GRAS sweeps.

`'impute'` : *logical*, default = `true`<br>
If false, TMPinvi is not called and `'ival'` is balanced directly ([Pure GRAS](#pure-gras)).

### igras_balance

`seed` : *numeric matrix*<br>
Complete, real and finite table; its zeros are structural.

`b_row`, `b_col` : *numeric vectors*<br>
Row and column totals with the same grand total.

`'tolerance'` : *double*, default = `1e-10`<br>
Stopping tolerance in (0, 1).

`'iterations'` : *integer*, default = `1000`<br>
Maximum number of sweeps (a positive whole number).

`'bounds'` : default = `[]`<br>
One `[low high]` pair or an m·n × 2 matrix with one pair per cell; equal ends fix a cell, and the result must satisfy all bounds.

`'zero_diagonal'` : `false` or `'exact'`, default = `false`<br>
`'exact'` fixes the diagonal at zero (the diagonal bounds must admit zero).

### Returns

*The struct of `igras`* has the fields of the `tmpinvi` result and

`x` : *matrix*<br>
Balanced table.

`x_seed` : *matrix*<br>
Seed passed to GRAS (the TMPinvi fit, or `'ival'` with `'impute', false`).

`data` : *matrix*<br>
Completed data: a copy of `x`, or with `'update', true` the observed cells restored.

`gras` : *struct*<br>
Diagnostics of the balancing (the result of `igras_balance`, below).

`fit`, `model`, `full`, `replaced`, `check`, `sweeps`, `converged`<br>
The TMPinvi result and its diagnostics (empty with `'impute', false`).

*The struct of `igras_balance`* has the fields

`x` : *matrix*<br>
Balanced table.

`converged` : *logical*<br>
True for every returned result (failure raises an error).

`iterations` : *double*<br>
Number of completed sweeps (0 if the seed already meets the totals).

`seed_error`, `error` : *double*<br>
Largest scaled gap of the seed and of the result.

`row_error`, `col_error` : *double*<br>
Largest absolute row and column gaps of the result.

## Warnings and Troubleshooting

Errors and warnings come from the two stages:

- **Input errors** and **numerical failures** of `igras` and `igras_balance` are raised with the identifiers `migras:input`, `migras:support`, `migras:numeric`, `migras:bounds` and `migras:convergence`; no table is returned.
- **Exhausting the sweep limit** is a `migras:convergence` error with the scaled error reached.
- **A missed small total** issues the warning `migras:precision` and the table is returned ([Example 3](#3-precision-small-totals-of-large-cells)).
- **Errors and warnings of the first stage** (mtmpinvi and its backends) and of the hooks are passed on unchanged; see the mtmpinvi README.

| Message | Cause and remedy |
|---|---|
| *migras:input*: Expected name-value pairs. / Option names must be strings. / Unknown balancing option. | Options must be given as name-value pairs with valid names. |
| *migras:input*: Expected a finite real seed matching the margins. / Row and column targets must be finite real vectors. / With impute false, ival must be complete and finite. | A seed or total with `NaN`, `Inf`, complex or non-numeric values, or of the wrong size. |
| *migras:input*: Tolerance must be in (0, 1). / Iterations must be a positive integer. | Invalid `'tolerance'` (`'gras_tolerance'`) or `'iterations'` (`'gras_iterations'`). |
| *migras:input*: Inconsistent or nonfinite grand totals. | The row and column totals must have the same sum (within the tolerance). |
| *migras:input*: Supply one [low high] pair or one per cell. / Invalid lower or upper bounds. | Malformed bounds or low > high. |
| *migras:input*: Use false or 'exact' for the diagonal. / Diagonal bounds must admit zero. | A soft zero diagonal is a TMPinvi prior; GRAS needs `'exact'`, and the diagonal bounds must contain zero. |
| *migras:input*: Require ungrouped equality margins without Z or symmetric. / Invalid mask or replaced seed cells. | Unsupported first-stage options, or a TMPinvi fit with cells set to `replace_value`. |
| *migras:input*: Impute must be true or false. / With impute false, solver options, hooks, update and a soft zero_diagonal are not accepted. | Options that require the first stage, used without it. |
| *migras:support*: Infeasible signs or empty support. | A row or column cannot reach its target with the signs and zeros of the seed (e.g. a positive target with only negative or zero cells). Check the seed or the totals. |
| *migras:bounds*: Balanced table violates bounds. | The balanced table breaks a bound that is not fixed; GRAS cannot impose such bounds. Widen them or fix the cells concerned. |
| *migras:numeric*: Nonfinite GRAS sum. / Nonfinite residual targets. / Invalid GRAS factor. / Lost free-cell sign. / Nonfinite cell or lost free-cell sign. | The arithmetic left the range of double precision or a cell lost its sign; usually a table with extreme cell ranges. Rescale the data. |
| *migras:convergence*: GRAS did not converge in N sweeps at tolerance T (error E); allow more sweeps or a looser tolerance. | Increase `'iterations'` (`'gras_iterations'`) or loosen the tolerance; very small tolerances may be unattainable ([Example 4](#4-convergence-and-the-sweep-limit)). |
| Warning *migras:precision*: GRAS: row/column i misses its target t by g (…); tighten the tolerance if such totals matter. | A nonzero total missed by at least its own size, accepted because the cells of that line are large. Tighten the tolerance. |

## Limitations

- **Totals, not accuracy.** A balanced table meets its totals; it is not therefore a better estimate of the true table. The result depends on the seed.
- **Ungrouped equality totals.** The first stage must use ungrouped totals without `'Z'` or `'symmetric'`; inequality totals are not supported.
- **Bounds are checked only.** Only fixed cells and an exact zero diagonal are imposed during balancing; other bounds are verified on the result.
- **Zeros cannot become nonzero.** A total that needs a cell that is zero in the seed cannot be met (`migras:support`).
- **Relative tolerance.** Small totals of large cells are met only to the precision of the cells ([Stopping and Precision](#stopping-and-precision)).
- **Slow convergence.** Nearly decomposable tables can need many thousands of sweeps.
- **Dense matrices.** Sparse inputs are used as dense matrices; the first stage inherits the size limits of mtmpinvi.

## MATLAB-Specific Differences

- **Options.** All options are name-value pairs, matched case-insensitively; `[]` replaces *None* and `NULL`, and indices are 1-based.
- **Missing cells and bounds.** Missing cells are `NaN`; bounds are numeric `[low high]` pairs with `NaN` for an open end (Python: tuples with *None*; R: `NA`).
- **Errors and warnings.** Errors carry the identifiers `migras:input`, `:support`, `:numeric`, `:bounds` and `:convergence` (pyigras: *IGRASInputError*, *FloatingPointError*, *RuntimeError*); the warning `migras:precision` can be switched off or caught with `lastwarn`. The messages are ASCII and end with a period.
- **Value semantics.** `'preestimation'` returns the completed prior, which replaces `'ival'`; results are plain structs without print methods.
- **Backends.** The L2 backend (mtmpinvl2, mclspl2) needs no toolbox and is the only one in GNU Octave; the general backend (mtmpinv, mclsp) needs the Optimization Toolbox. The GRAS stage gives bitwise the same tables as the other ports on the same seed; seeds from the first stage agree up to rounding.

## Tests

From the parent directory of the packages:

```matlab
addpath('migras', 'mtmpinvi', 'mtmpinvl2', 'mclspl2', 'migras/tests')
test_migras
```

The suite covers the stopping rule, signs, zeros, fixed cells, bounds, the rounding safeguards, pure GRAS and the integration with mtmpinvi, in MATLAB and GNU Octave. The intentionally conflicting reduced prior of one test produces first-stage warnings.

## What's New in 1.0.2

Documentation and layout only; numerical results are unchanged.

- This README in the layout of the sibling packages, with a plain-language account of imputation and GRAS, a worked example, a formal statement of the method and runnable examples with their output.
- The help text of `igras` and `igras_balance` follows the layout of mclsp; the toolbox has a picture and keywords for the Add-On Explorer and File Exchange.
- Sections on the relation of GRAS to RAS and iterative proportional fitting and on its applications, and Example 8 with the occupational mobility table of Glass (1954).
- Code wrapped at 79–80 columns; comments in US English.

## Citing

If you use iGRAS in your work, please cite the methods:

Temurshoev, U., Miller, R. E., & Bouwmeester, M. C. (2013). A note on the GRAS method. *Economic Systems Research*, *25*(3), 361–367. [https://doi.org/10.1080/09535314.2012.746645](https://doi.org/10.1080/09535314.2012.746645)

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

and the version of the package you used:

migras, version 1.0.2: Imputation-Initialized Generalized RAS for MATLAB and GNU Octave. [https://github.com/econcz/migras](https://github.com/econcz/migras)

```bibtex
@article{temurshoev2013gras,
  author  = {Temurshoev, U. and Miller, R. E. and Bouwmeester, M. C.},
  title   = {A Note on the {GRAS} Method},
  journal = {Economic Systems Research},
  year    = {2013},
  volume  = {25},
  number  = {3},
  pages   = {361--367},
  doi     = {10.1080/09535314.2012.746645}
}

@article{bolotov2025clsp,
  author  = {Bolotov, I.},
  title   = {{CLSP}: Linear Algebra Foundations of a Modular Two-Step Convex
             Optimization-Based Estimator for Ill-Posed Problems},
  journal = {Mathematics},
  year    = {2025},
  volume  = {13},
  number  = {21},
  pages   = {3476},
  doi     = {10.3390/math13213476}
}

@software{migras,
  title   = {migras: Imputation-Initialized Generalized {RAS} for {MATLAB}
             and {GNU} {Octave}},
  version = {1.0.2},
  url     = {https://github.com/econcz/migras}
}
```

## Acknowledgments

The preparation of versions 1.0.0 and 1.0.2 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

## Bibliography

Bacharach, M. (1970). *Biproportional Matrices and Input–Output Change*. Cambridge University Press.

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

Deming, W. E., & Stephan, F. F. (1940). On a least squares adjustment of a sampled frequency table when the expected marginal totals are known. *The Annals of Mathematical Statistics*, *11*(4), 427–444. [https://doi.org/10.1214/aoms/1177731829](https://doi.org/10.1214/aoms/1177731829)

Glass, D. V. (Ed.). (1954). *Social Mobility in Britain*. Routledge & Kegan Paul.

Goodman, L. A. (1979). Simple models for the analysis of association in cross-classifications having ordered categories. *Journal of the American Statistical Association*, *74*(367), 537–552. [https://doi.org/10.1080/01621459.1979.10481650](https://doi.org/10.1080/01621459.1979.10481650)

Junius, T., & Oosterhaven, J. (2003). The solution of updating or regionalizing a matrix with both positive and negative entries. *Economic Systems Research*, *15*(1), 87–96. [https://doi.org/10.1080/0953531032000056954](https://doi.org/10.1080/0953531032000056954)

Mosteller, F. (1968). Association and estimation in contingency tables. *Journal of the American Statistical Association*, *63*(321), 1–28. [https://doi.org/10.1080/01621459.1968.11009219](https://doi.org/10.1080/01621459.1968.11009219)

Stone, R. (1961). *Input–Output and National Accounts*. Organisation for European Economic Co-operation.

Temurshoev, U., Miller, R. E., & Bouwmeester, M. C. (2013). A note on the GRAS method. *Economic Systems Research*, *25*(3), 361–367. [https://doi.org/10.1080/09535314.2012.746645](https://doi.org/10.1080/09535314.2012.746645)

## License

MIT License — see the [LICENSE](https://github.com/econcz/migras/blob/main/LICENSE) file.
