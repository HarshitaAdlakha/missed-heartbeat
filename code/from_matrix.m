function v = from_matrix(M, L)
%FROM_MATRIX  Inverse of TO_MATRIX: read the first L(p) entries of row p.
P = numel(L);
row = rep(L);
col = (1:sum(L))' - pick(cumsum(L) - L, rep(L));
v = M(sub2ind(size(M), row, col));
v = v(:);
end
