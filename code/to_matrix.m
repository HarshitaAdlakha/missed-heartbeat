function M = to_matrix(v, L, W)
%TO_MATRIX  Place packet p (L(p) values of stream v) in row p of a
%P x W zero matrix.
P = numel(L);
row = rep(L);
col = (1:sum(L))' - pick(cumsum(L) - L, rep(L));
M = zeros(P, W);
M(sub2ind([P W], row, col)) = v(1:sum(L));
end
