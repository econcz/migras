function result = igras(varargin)
%IGRAS Imputation-Initialized Generalized RAS (iGRAS) estimator.
%   F = IGRAS('b_row', R, 'b_col', C, 'ival', V, 'Name', Value, ...)
%   completes the table V (NaN for unknown cells) with one fit of TMPINVI
%   and balances the whole fitted table to the row totals R and the column
%   totals C by generalized RAS (GRAS; Temurshoev, Miller and Bouwmeester,
%   2013), keeping its zeros and the signs of its cells. Since version 2.0
%   it can also use totals of the older table, uncertain new totals,
%   subtotals and earlier tables, and then returns standard errors. migras
%   2.3.0 implements the methodology of pyigras 2.3.0 and rigras 2.3.0.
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
%               'gras_iterations', 1000, 'impute', true, ...
%               'a_row', [], 'a_col', [], 'se_row', [], 'se_col', [], ...
%               'b_sub', [], 'se_sub', [], 'sub', [], 'history', {}, ...
%               'reports', 'huber', 'conflict', 'error', 'level', 0.95, ...
%               'doubt', false, ...)
%
%   Option names are matched case-insensitively. Options not listed below
%   are passed unchanged to TMPINVI.
%
%   Options
%
%     'b_row', 'b_col' : numeric vectors
%       Row and column totals (ungrouped equality totals). Exact totals
%       must have the same sum; totals with standard errors may disagree.
%
%     'ival' : numeric matrix
%       Prior table with numel(R) rows and numel(C) columns. NaN denotes
%       an unknown cell, not a structural zero; observed cells are soft
%       in TMPinvi. With 'impute', false it is the seed itself. With the
%       options of version 2.0 it is the table of the older year.
%
%     'bounds', 'ibounds' : [low high] or one pair per cell, default = []
%       Cell bounds as in TMPINVI, one pair per cell in row-major order,
%       NaN for an open end. 'ibounds' overrides 'bounds' and may be a
%       function handle of the processed prior. The same bounds are used
%       by GRAS: equal finite ends fix a cell, and the balanced table must
%       satisfy them (they are checked, not imposed). With the options
%       of version 2.0 they are imposed on the new table.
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
%     'a_row', 'a_col' : numeric vectors, default = []
%       Row and column totals of the older table 'ival'. Give them if
%       'ival' has unknown cells and 'history' is given: without them the
%       cells are filled in as in version 1.0 and the earlier tables are
%       not used. A complete 'ival' has its own totals.
%
%     'se_row', 'se_col' : numeric vectors or single numbers, default = []
%       Standard errors of the new totals 'b_row' and 'b_col', in the
%       units of the table. 0 or [] means exact.
%
%     'b_sub', 'se_sub' : numeric vectors, default = []
%       Known sums of some cells of the new table (subtotals) and their
%       standard errors (one number for all is enough). 0 or [] means
%       exact.
%
%     'sub' : numeric or logical matrix, default = []
%       The cells of each subtotal: one row per subtotal and one column
%       per cell, with 1 for the cells that belong to it. The cells are
%       taken row by row, as in 'bounds'.
%
%     'history' : cell array of matrices, default = {}
%       Earlier complete tables with the same rows and columns, oldest
%       first and equally spaced in time; the last one is one step before
%       'ival'. The last three are used.
%
%     'reports' : 'huber', 'gls' or 'bounded', default = 'huber'
%       Weights of the uncertain subtotals. With 'huber' a subtotal that
%       is far from the rest of the information loses weight; with 'gls'
%       the stated standard errors are taken literally. 'bounded' (version
%       2.1) also limits the pull of very precise subtotals.
%
%     'conflict' : 'error' or 'rescale', default = 'error'
%       What to do if all totals are exact but their two sums differ. With
%       'rescale' both sums are moved to their mean.
%
%     'level' : double in (0, 1), default = 0.95
%       Level of the intervals F.lower and F.upper.
%
%     'doubt' : logical, or one or two numbers from 0 to 0.5, default = false
%       If true, the standard errors also cover the doubt whether a
%       subtotal or the updated table is wrong where the two are far apart
%       (version 2.1, see below); the table does not change. The prior
%       probabilities of a wrong report and of a wrong sum of the table
%       are 0.02 and 0.02. Two numbers replace them, one number replaces
%       both. 0 means that this figure is never wrong.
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
%                 'impute', false and without a call of TMPinvi)
%     If one of the options from 'a_row' to 'history' or 'conflict',
%     'rescale' is used, x_seed is the completed older table, gras its
%     balancing to the reconciled totals and x the final table, after the
%     subtotals and bounds. F then also has the fields
%       se, lower, upper
%               - standard errors and intervals of the cells; NaN for a
%                 cell at a limit and without earlier tables
%       reconcile
%               - a struct. rows, cols and subtotals hold the given value,
%                 its stated standard error (se_given), the estimate, its
%                 change in stated standard errors, its new standard error
%                 (se) and its interval (lower, upper); subtotals also has
%                 the final weight (1 = as stated) and, with 'doubt', the
%                 probabilities p_report and p_table that the report or
%                 the sum of the table is wrong. g is the common growth
%                 of the totals, tau the standard deviations of the growth
%                 of row and column totals, phi the size of the update
%                 errors, a and b the variance law a|x| + b*x^2 of a cell,
%                 factor the number by which the stated variances of the
%                 totals were multiplied, updates the number of earlier
%                 updates used, held the number of cells at a limit,
%                 rounds the number of rounds of the weights, route the
%                 way the older table was completed ('complete',
%                 'history', 'tmpinvi'), doubt the two prior probabilities
%                 ([] if this option is off) and notes a cell array with
%                 every fallback and the subtotals that do not fit, in
%                 words.
%
%   Errors use the identifiers migras:input, :support, :numeric, :bounds
%   and :convergence; errors of TMPinvi and of the hooks propagate.
%
%   Uncertain totals and subtotals (version 2.0)
%
%     The totals of a new year are often estimates: they contain errors, and
%     their two sums differ. The sum of a few cells (a subtotal) may be
%     known, for example from a survey, and there may be tables of earlier
%     years. The arguments from 'a_row' to 'history' take all of this into
%     account. A figure with a small standard error counts for more than a
%     figure with a large one, and a subtotal that is far from all other
%     information loses weight. The earlier tables show how much such tables
%     change in one step; with them, every cell gets a standard error and an
%     interval. This code runs only if one of these arguments is given, or
%     with 'conflict', 'rescale'. All other calls run the code of version
%     1.0 and return the same tables up to rounding.
%
%   The four steps
%
%     Tables are written as vectors of their cells, row by row. The matrix B
%     adds up the cells to the row and column totals, the matrix L ('sub')
%     to the subtotals. A negative cell enters with its absolute value and
%     with the opposite sign in B and L; a zero stays zero. M' is the
%     transpose and M^+ the pseudoinverse of a matrix M.
%
%     1. Complete the older table. GRAS updates the last earlier table to
%        the totals of the older one ('a_row', 'a_col'); the result is q.
%        The unknown cells of 'ival' minimize the sum of (z - q)^2 / |q|
%        subject to these totals; known cells and signs are kept. Without
%        earlier tables or without these totals, TMPinvi fills in the cells
%        as in version 1.0. The completed table is z (x_seed).
%
%     2. Reconcile the new totals. b holds the reported totals (rows, then
%        columns), s their standard errors and the diagonal matrix S the
%        squares of s. d is the difference of the two sums. If
%        d^2 / sum(s^2) is larger than 3.84 (1.96 squared), the stated
%        errors are too small for this difference, and S is multiplied by
%        this ratio (factor).
%
%        w is |z| scaled to the mean of the two new sums, m = B w and
%        H = B diag(w) B'. The last earlier table and the older one show
%        the variances of the logarithmic growth of the row totals and of
%        the column totals (the squares of tau, on the diagonal of T; only
%        totals that are positive in both years count) and the size of the
%        errors of an update (phi). With V0 = H T H + phi H and
%        Q = (V0 + S)^+ the common growth is g = m'Q b / (m'Q m) and the
%        reconciled totals are b^ = g m + V0 Q (b - g m): a compromise
%        between the older totals times g and the reported ones.
%
%        Exact totals that agree are not changed. Exact totals that disagree
%        are an error, unless 'conflict', 'rescale' moves both sums to their
%        mean. Without earlier tables the estimate only closes the gap, in
%        proportion to the variances.
%
%     3. Update the table. IGRAS_BALANCE balances z to b^. The result is
%        y.
%
%     4. Combine the table with the subtotals. c holds the reported
%        subtotals, the diagonal matrix U their squared standard errors
%        (their errors are taken as independent) and V the covariance matrix
%        of the errors of y (a cell changes with the variance phi |y|, the
%        totals have the errors of step 2, and GRAS is replaced by its
%        linear approximation). The final table is x = y + K (c - L y)
%        with K = V L' (L V L' + U)^+. Every cell keeps its sign, and
%        'bounds' are imposed.
%
%        With 'reports', 'huber' the variance u^2 of a subtotal at the
%        distance e from the final table is replaced by
%        u^2 max(1, |e| / (k u)) with k = 1.345 (Huber, 1964), so that
%        its pull no longer grows with the distance. With 'reports',
%        'bounded' (version 2.1) a subtotal that is more precise than the
%        updated table has the smaller constant
%        k = min(1.345, 1.96 u sqrt(p)), where p is its diagonal element
%        of P = (L V L' + U)^+. The pull of a single subtotal then grows
%        only up to a distance of 1.96 joint standard errors of the report
%        and the updated table. With 'reports', 'gls' the stated standard
%        errors are taken literally. Exact subtotals are met exactly.
%
%        If the subtotals contradict the updated table more than all
%        standard errors allow, a note names the subtotal with the largest
%        distance in standard errors, given all others. The limit is
%        d'P d > 3.84 r with d = c - L y and r independent subtotals.
%        The note cannot tell whether a subtotal or a total is wrong,
%        whether standard errors are too small, or whether the cells have
%        really changed.
%
%   Standard errors and intervals
%
%     The error of an updated cell of size |y| has the variance
%     a |y| + b |y|^2. One pair a, b for all cells is fitted to up to
%     three earlier updates: each known table is updated from the one before
%     it by GRAS with its true totals and compared with the truth. The
%     errors of the completed cells, of the totals and of the common growth
%     are added; the subtotals then reduce the variance by the formulas of
%     step 4. lower and upper are the estimate minus and plus 1.96
%     standard errors for 'level', 0.95. The interval of a cell ends at zero
%     or at a bound if it would cross it, because the sign of the cell is
%     known. A cell at a limit has no standard error, and without earlier
%     tables, or if no earlier update can be judged, there are none at all.
%
%   Doubtful subtotals (version 2.1)
%
%     If a subtotal is far from the updated table, one of the two figures is
%     probably wrong, and one report alone does not show which one. The
%     standard errors of step 4 do not cover this doubt. With 'doubt' three
%     explanations are weighed for every sum: both figures are as good as
%     their standard errors say; a report is wrong; the updated table is
%     wrong there, because the cells have really changed. A wrong figure has
%     one more error with the variance 99 (v + u^2), where v is the
%     variance of the updated sum and u^2 the harmonic mean of the
%     variances of its reports. If the two figures are more than ten
%     standard errors apart, this error is as large as their distance, so
%     that a wrong unit does not make correct subtotals doubtful. The prior
%     probability is 0.02 for a wrong report and 0.02 for a wrong sum of the
%     table, as in a model of Taplin and Raftery (1994). If u^2 is larger
%     than 100 v, the prior odds of a wrong sum of the table are
%     multiplied by (100 v / u^2)^2: a report that says almost nothing
%     changes almost nothing, and if such a report is far from the table, it
%     is more probably the wrong one of the two figures. A report and its
%     sum of the table are never taken as wrong at the same time. All
%     subtotals are judged together, so that two reports of one sum can
%     support each other. Sums that exact totals and exact subtotals tie
%     together count as one sum, with at most 10 reports. If a report has a
%     gross error, its sum of the table counts as right, because the two are
%     never taken as wrong at the same time; other reports of this sum that
%     are far from the table are then called wrong, too. Correct or leave
%     out such a report, and repeat the call.
%
%     The table does not change. The new variance is the variance of the
%     average of all explanations plus the squared distance of this average
%     from the table. p_report and p_table are the probabilities that
%     the report or the sum of the table is wrong. If nothing is unusual,
%     the standard errors change little. If a report is far away, they
%     become much larger: this is a warning, and a person should look at the
%     report. Up to 1,594,323 combinations of explanations are all
%     calculated (13 sums with one report each have as many), of more only
%     the most probable ones; a note tells if the probabilities are then
%     approximate. In a simulation with subtotals wrong by 50%, the 95%
%     intervals of these sums contained the true sum in 83% of the cases
%     (46% without 'doubt'); if the cells had really changed by 50%, in 82%
%     (39%); if nothing was unusual, in 96% (94%).
%
%   Which setting to use
%
%     - Standard errors of the totals are known, at least roughly: give
%       'se_row' and 'se_col' (one number for all rows or columns is enough)
%       and, if possible, 'history'.
%     - Only past revisions of a figure are known: the 90% quantile of the
%       absolute revisions divided by 1.645 is a usable standard error. A
%       revision is the distance between two editions and not from the
%       truth, so this is a lower limit, and with few revisions it is
%       uncertain.
%     - Some subtotals are doubtful: keep 'reports', 'huber'. The final
%       weight and the notes show which subtotals do not fit; 'doubt' also
%       corrects the standard errors. 'bounded' is a choice for precise
%       subtotals if wrong reports are more likely than real changes of the
%       cells. If all subtotals and their standard errors can be trusted,
%       'gls' takes them literally.
%     - The totals disagree and no standard errors are known: 'conflict',
%       'rescale' is a convention, not an estimate. If one set of totals is
%       better than the other, rough standard errors say so.
%     - A new total is not known: give a rough value with a very large
%       standard error. The total then follows from the other figures.
%     - There are no earlier tables: totals with standard errors are still
%       reconciled, but the results have no standard errors. Subtotals with
%       standard errors need at least one earlier table.
%     - Cells of the older table are missing: give its own totals ('a_row',
%       'a_col') and 'history'.
%     - The totals are exact, agree, and nothing else is known: leave the
%       new arguments out.
%
%   Limits of the arguments of version 2.0
%
%     - Stated errors. The standard errors and intervals are valid only if
%       the stated standard errors of the totals and subtotals are.
%     - Approximation. The standard errors come from a linear approximation
%       of GRAS and from at most three earlier updates. The estimates of
%       steps 2 and 4 are optimal only for this linearized model with known
%       variances.
%     - Gross errors. 'reports', 'gls' is sensitive to a wrong subtotal.
%       'reports', 'huber' is less sensitive but not immune, and its
%       standard errors are approximate, because the final weights are
%       treated as known. 'reports', 'bounded' limits the harm of a precise
%       wrong subtotal further, but a right one that shows a real change of
%       the cells loses weight in the same way, and it does not help where
%       two subtotals contradict each other. A subtotal with the standard
%       error 0 has no limit. These settings concern the subtotals only: a
%       wrong total is noticed only if the two grand totals disagree or if
%       the subtotals contradict the updated table.
%     - Doubt. 'doubt' does not make the table more exact. It does not see a
%       wrong subtotal near the updated table, it believes two subtotals
%       with the same mistake, and its probabilities are rough.
%     - Cells at a limit have no standard error and no interval.
%     - Earlier tables must be complete, have the same rows and columns and
%       be equally spaced in time. If none of the earlier updates has an
%       error, a = b = 0, and the standard errors contain only the errors of
%       the totals and subtotals.
%     - Length of the update. The standard errors are meant for a new table
%       that is about as far from the older one as the earlier tables are
%       from each other. In a test with yearly tables the 95% intervals of
%       the cells held in 91% of the cases for a new table three years away
%       and in 86% for five years. Earlier tables as far apart as the new
%       one did not help: the intervals held in 97 to 98% of the cases, but
%       they were two to three times as wide, and the table did not become
%       more exact.
%     - Signs and zeros are those of the older table and do not change.
%     - Small units. The tolerance of GRAS is relative to at least 1. Tables
%       whose cells are far below 1 need larger units or a smaller
%       'gras_tolerance'.
%
%   Monte Carlo comparison of iGRAS 1.0 to 2.3
%
%   WHICH METHOD TO USE
%     Use Huber (the default) if the accuracy of the subtotals is uncertain.
%     Use GLS if their stated standard errors are reliable, and bounded weights
%     if large reporting errors are likely. Use the Bayesian method for prior
%     information or dependent reports. Use the dynamic method to compare
%     plausible changes over time or to select a further measurement, given
%     complete past tables and exact current totals.
%
%     Mean weighted absolute percentage error (WAPE). On each draw, divide the
%     sum of the absolute cell errors by the sum of the absolute true cell
%     values and multiply by 100. Cases: (1) small errors as stated; (2) large
%     errors as stated; (3) threefold error scale for totals; (4) one total
%     raised by 50%; (5) threefold error scale for subtotals; (6) 30% of
%     subtotals shifted by 50%; (7) exact totals.
%
%     iGRAS             (1)   (2)   (3)   (4)   (5)   (6)   (7)
%     ---------------------------------------------------------
%     1.0             32.59 34.80 39.99 36.59 33.70 33.69 32.48
%     2.0 Huber        8.63  9.96 11.18 10.96 10.00 10.50  8.45
%     2.0 GLS          8.60  9.95 11.10 10.94 10.28 12.86  8.41
%     2.1 Huber        8.63  9.96 11.18 10.96 10.00 10.50  8.45
%     2.1 bounded      8.64  9.97 11.20 10.97  9.93  9.93  8.46
%     2.2 Bayes        9.75 12.51 11.97 12.72 11.73 13.53  8.54
%     2.3 dynamic      9.41 11.06 12.62 12.10 10.55 10.30  9.24
%
%     The same 10,240 simulated tables were used for all versions. The table
%     for 1.0 is obtained in one call (CLSP-PI + pure GRAS). Version 2.3
%     retains the Huber (default), GLS and bounded options of igras. They
%     differ in the treatment of outlying subtotals. Bayes uses the stated
%     standard errors and one historical regime. The dynamic method takes the
%     completed older table and the working totals from steps 1 to 3 of iGRAS,
%     then uses the reported subtotals once. Mean WAPE is calculated on the
%     draws solved by all the methods in each case. The numbers of common draws
%     in cases 1 to 7 are 10,239, 10,239, 10,239, 10,230, 10,239, 10,234,
%     10,239. GLS gave the lowest mean WAPE in cases 1 to 4 and 7. The bounded
%     method gave the lowest mean in cases 5 and 6, where the errors in the
%     subtotals were larger than stated. The nominal 95% intervals of the
%     dynamic method covered 11.4% to 13.7% of the nonzero true values. They
%     describe uncertainty among the candidate tables with the working totals
%     held fixed. Of 112,640 Bayesian fits in version 2.2, 26 stopped. A
%     separate check of these 26 inputs in version 2.3 gave 20 estimates. In
%     six cases the bounds left too little probability for the approximation.
%     The figures retain the original results.
%
%   Monte Carlo comparison
%
%     Mean WAPE (the sum of the absolute errors of all cells in percent of
%     the sum of the absolute true values; lower is better) in a simulation
%     with 10,240 draws. Cases: (1) errors as stated, small; (2) errors as
%     stated, large; (3) all totals 3 times worse than stated; (4) one total
%     50% too high; (5) subtotals 3 times worse than stated; (6) 30% of
%     subtotals wrong by 50%; (7) exact totals.
%
%     Method                (1)    (2)    (3)    (4)    (5)    (6)    (7)
%     --------------------------------------------------------------------
%     iGRAS 2.0, huber     8.63   9.96  11.18  10.97  10.00  10.50   8.45
%     iGRAS 2.0, gls       8.60<  9.95< 11.10< 10.94< 10.29  12.86   8.42<
%     iGRAS 1.0 (CLSP-PI
%       + pure GRAS)      32.58  34.80  39.97  36.60  33.69  33.69  32.48
%     GLS balancing        9.37  11.82  11.72  12.35  11.23  13.13   8.65
%     Entropy, 3 points    9.90  13.34  18.88  15.41  17.06  23.73   9.67
%     Entropy, learned     9.22  11.77  11.61  12.27  11.13  13.02   8.43<
%     Gen. cross-entropy  11.06  14.69  20.52  16.04  12.88  12.88  10.81
%     KRAS                 9.84  13.78  19.72  15.69  17.08  23.87   9.56
%     MKRAS                9.03  12.20  17.38  13.32  10.61  10.61   8.82
%     MR-GRAS              9.48  12.62  17.91  13.80  12.28  15.08   9.28
%
%     = marks a tie with iGRAS 2.0, huber (within 2 Monte Carlo standard
%     errors), < a method that is more accurate. iGRAS 1.0 fills in the
%     missing cells by convex least squares programming with prior
%     information (CLSP-PI) and balances the completed table by pure GRAS.
%     It is used in one call: the missing cells are filled in from the new
%     totals. In a check with 640 draws of case 1 its WAPE fell from 32.8 to
%     14.3 when the older table was first completed to its own totals. A new
%     table is estimated from an older table with missing cells, three
%     earlier tables, and totals and subtotals with errors; seed 62000000,
%     December 26, 2026, rigras 2.0.0. Results on simulated tables need not
%     hold for a given real table. The README has the design, the
%     differences with their standard errors and the coverage of the
%     intervals.
%
%   Relation to other methods
%
%     Steps 2 and 4 adjust accounts by the reliability of their entries, an
%     idea of Stone, Champernowne and Meade (1942). IGRAS of Huang,
%     Kobayashi and Tanji (2008) means "Improved GRAS" and is a different
%     method. The README has all rules in detail, a worked example with its
%     output, a Monte Carlo comparison with other methods and the
%     literature.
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
%     Totals with standard errors that disagree (their sums are 411 and
%     405), one subtotal and three earlier tables:
%
%     years = {[20 90 40; 10 45 100; -4 12 15], ...
%              [21.3 93 41; 11.7 50.3 102.7; -4.3 12.3 16.3], ...
%              [23 97.8 43; 11.6 52.4 110.5; -4.6 13.2 18.2]};
%     older = [23.8 100.2 48.1; 13 56.1 114; -5.3 15 19.4];
%     f = igras('b_row', [191 189 31], 'b_col', [34 179 192], ...
%               'ival', older, 'history', years, ...
%               'se_row', [4 3 1], 'se_col', [1 2 2], ...
%               'b_sub', 70, 'se_sub', 1, 'sub', [0 0 0 1 1 0 0 0 0]);
%     disp(round(10*f.x)/10)
%                      % [25.7 107.3 52.2; 13.3 57 119.4; -5.1 15.6 20.4]
%     disp(round(10*f.se)/10)
%                      % [1.1 2 1.9; 0.9 1.2 2; 0.6 1 1]
%
%   References
%
%     Huang, W., Kobayashi, S., & Tanji, H. (2008). Updating an
%     input-output matrix with sign-preservation: Some improved objective
%     functions and their solutions. Economic Systems Research, 20(1),
%     111-123.
%
%     Huber, P. J. (1964). Robust estimation of a location parameter. The
%     Annals of Mathematical Statistics, 35(1), 73-101.
%
%     Stone, R., Champernowne, D. G., & Meade, J. E. (1942). The precision
%     of national income estimates. The Review of Economic Studies, 9(2),
%     111-125.
%
%     Taplin, R. H., & Raftery, A. E. (1994). Analysis of agricultural
%     field trials in the presence of outliers and fertility jumps.
%     Biometrics, 50(3), 764-781.
%
%     Temurshoev, U., Miller, R. E., & Bouwmeester, M. C. (2013). A note on
%     the GRAS method. Economic Systems Research, 25(3), 361-367.
%
%   See also IGRAS_BALANCE, IGRAS_REDUCED, IGRAS_BAYES, IGRAS_DYNAMIC,
%   TMPINVI.
o = struct('b_row', [], 'b_col', [], 'bounds', [], 'ibounds', [], ...
           'zero_diagonal', false, 'update', false, ...
           'gras_tolerance', 1e-10, 'gras_iterations', 1000, ...
           'impute', true, 'a_row', [], 'a_col', [], 'se_row', [], ...
           'se_col', [], 'b_sub', [], 'se_sub', [], 'sub', [], ...
           'history', {{}}, 'reports', 'huber', 'conflict', 'error', ...
           'level', 0.95, 'doubt', false);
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
for choice = {'reports', {'huber', 'gls', 'bounded'}; ...
              'conflict', {'error', 'rescale'}}.'
    val = o.(choice{1});
    if isa(val, 'string') && isscalar(val), val = char(val); end
    if ~any(strcmp(val, choice{2}))
        some = sprintf('''%s'', ', choice{2}{1:end-1});
        error('migras:input', '%s must be %s or ''%s''.', choice{1}, ...
              some(1:end-2), choice{2}{end});
    end
    o.(choice{1}) = val;
end
if ~(isnumeric(o.level) && isreal(o.level) && isscalar(o.level) && ...
        o.level > 0 && o.level < 1)
    error('migras:input', 'Level must be a number between 0 and 1.');
end
o.doubt = shares_(o.doubt);
% Without a new option the code of version 1.0 runs.
new = cellfun(@(name) ~isempty(o.(name)), {'a_row', 'a_col', 'se_row', ...
              'se_col', 'b_sub', 'se_sub', 'sub', 'history'});
extended = strcmp(o.conflict, 'rescale') || any(new);
if ~extended
    [r, c, tol, it] = controls_(o.b_row, o.b_col, o.gras_tolerance, ...
                                o.gras_iterations);
end
prior = [];
limits = [];
if isa(o.zero_diagonal, 'string') && isscalar(o.zero_diagonal)
    o.zero_diagonal = char(o.zero_diagonal);
end
if ~((islogical(o.impute) || isnumeric(o.impute)) && isscalar(o.impute) && ...
        any(o.impute == [0 1]))
    error('migras:input', 'Impute must be true or false.');
end
seed = [];
other = {};
hooked = false;
for k = 1:2:numel(pass)
    if strcmpi(pass{k}, 'ival')
        seed = pass{k+1};
    else
        other = [other, pass(k)];                      %#ok<AGROW>
        hooked = hooked || (strcmpi(pass{k}, 'preestimation') && ...
                            ~isempty(pass{k+1}));
    end
end
if extended
    seedfit = @(r, c, hook) tmpinvi('b_row', r, 'b_col', c, 'ibounds', ...
        hook, 'zero_diagonal', o.zero_diagonal, 'update', o.update, pass{:});
    new = reconcile_(o, seed, ~isempty(other), hooked, seedfit, @effective);
    result = new.fit;
    if isempty(result)
        result = struct('x', [], 'full', [], 'model', [], 'replaced', [], ...
                        'sweeps', [], 'converged', [], 'check', []);
    end
    for name = fieldnames(new).'
        result.(name{1}) = new.(name{1});
    end
    return
end
if ~o.impute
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
seed = denoised_(fit.x, prior);
diagonal = false;
if isequal(o.zero_diagonal, 'exact'), diagonal = 'exact'; end
g = igras_balance(seed, r, c, 'tolerance', tol, 'iterations', it, ...
                  'bounds', limits, 'zero_diagonal', diagonal, ...
                  'replaced', fit.replaced);
result = fit;
result.fit = fit;
result.gras = g;
result.x_seed = seed;
result.x = g.x;
result.data = g.x;
if o.update && ~isempty(prior)
    known = ~isnan(prior);
    result.data(known) = prior(known);
end

    function b = resolve(v)
        % Called by TMPinvi after its preestimation hook, before fitting.
        prior = v;
        b = effective(v);
        limits = b;
    end

    function b = effective(v)
        if isempty(o.ibounds)
            b = o.bounds;
        elseif isa(o.ibounds, 'function_handle')
            b = o.ibounds(v);
        else
            b = o.ibounds;
        end
    end
end
