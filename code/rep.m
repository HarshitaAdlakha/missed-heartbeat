function g = rep(L)
%REP  Fast run-length index: g = repelem((1:numel(L))', L) for counts
%L >= 0 (the built-in repelem is slow in Octave).
L = L(:);
nz = find(L > 0);
g = zeros(sum(L), 1);
if isempty(nz), return; end
g(cumsum(L(nz)) - L(nz) + 1) = diff([0; nz]);
g = cumsum(g);
end
