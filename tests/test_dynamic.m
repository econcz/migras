function test_dynamic()
o = struct('ival', [60 40;40 60], 'b_row', [100 100], 'b_col', [100 100], ...
    'tables', [60 40 40 60;70 30 30 70], 'prob', [.6 .4], ...
    'query', [1 0 0 0;0 1 0 1]);
f = igras_dynamic(o);
assert(max(abs(f.expected_wape(:)-[8;9.6]))<1e-10);
assert(max(abs(f.acquisition(:, 3)-[8;0]))<1e-10);

% Equal and opposite log likelihoods restore the initial odds.
o = rmfield(o, 'query');
o.history = o.tables(1, :);
o.innovation = 1;
o.individual = 1e10;
o.pooled = 0;
g = igras_dynamic(o);
assert(max(abs(g.forecast_sd(:)-sqrt(2))) < 1e-11);
o.innovation = .25;
o.individual = 0;
o.robust = 0;
o.sub = [1 0 0 0];
o.b_sub = 70;
o.se_sub = .125;
o.p_bad = 0;
f = igras_dynamic(o);
assert(max(abs(f.weights(:, 4)-[.6;.4])) < 1e-11);
assert(abs(f.expected_wape(1)-8) < 1e-10);
end
