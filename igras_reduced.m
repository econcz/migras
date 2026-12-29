function f = igras_reduced(o)
% IGRAS_REDUCED  Complete and balance a table using the same blocks.
%
%   f = igras_reduced(o) takes a scalar structure with these fields:
%   b_row, b_col
%       Current row and column totals.
%   ival
%       Earlier table. Leave unobserved cells missing.
%   reduced
%       Two integers, each at least 3. Count the row and column for totals. A
%       block of size (4, 5) contains at most 3 by 4 cells.
%   a_row, a_col
%       Totals of the earlier table. Omit both to use the current totals for
%       completion.
%
%   x_seed is the completed table and x the GRAS prediction. reduction gives
%   the dimensions, block counts, residuals and changes in the two tables
%   after shifting the boundaries. See BAYES.md for the whole-table checks.
%
%   Example
%     s = [100 100];
%     o = struct('ival',[60 40; 40 NaN],'b_row',s,'b_col',s, ...
%         'reduced',[3 3]);
%     f = igras_reduced(o);
%     disp(f.x(2,2))
%
%   Both column totals are 100. The missing cell is 60.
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
%     The figures retain the original results. The study did not compare block
%     sizes. Each error refers to the whole table and includes the effect of
%     completing the older table.
keys = {'ival', 'b_row', 'b_col', 'reduced', 'a_row', 'a_col', 'zero_diagonal'};
assert(isstruct(o) && isscalar(o) && isempty(setdiff(fieldnames(o), keys)), ...
    'Unknown option or invalid input');
if isfield(o, 'zero_diagonal')
    assert(isscalar(o.zero_diagonal) && any(o.zero_diagonal==[0 1]), ...
        'Invalid zero_diagonal');
end
f = ib_tiles(o, o.b_row, o.b_col, true);
end
