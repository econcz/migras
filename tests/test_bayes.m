function test_bayes()
o = struct('ival', [60 40;40 60], 'b_row', [100 100], 'b_col', [100 100], ...
    'tables', [60 40 40 60;70 30 30 70], 'prob', [.6 .4], 'changed', [0 1]);
f = igras_bayes(o);
assert(max(abs(f.x(:)-o.ival(:)))<1e-10);
assert(max(abs(f.expected_wape(:)-[8;9.6]))<1e-10);
p = struct('ival', [NaN 40;40 60], 'b_row', [100 100], 'b_col', [100 100], ...
    'reduced', [3 3]);
g = igras_reduced(p);
assert(max(abs(g.x(:)-o.ival(:)))<1e-10);
end
