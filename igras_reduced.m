function f = igras_reduced(o)
% IGRAS_REDUCED  Complete and balance in blocks, including the margin strips.
keys = {'ival','b_row','b_col','reduced','a_row','a_col','zero_diagonal'};
assert(isstruct(o) && isscalar(o) && isempty(setdiff(fieldnames(o),keys)), ...
    'Unknown option or invalid input');
if isfield(o,'zero_diagonal')
    assert(isscalar(o.zero_diagonal) && any(o.zero_diagonal==[0 1]),'Invalid zero_diagonal');
end
f = ib_tiles(o,o.b_row,o.b_col,true);
end
