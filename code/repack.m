function out = repack(bits, Lin, Lout)
%REPACK  Move packet p from a segment of Lin(p) bits to a segment of
%Lout(p) bits (zero fill when growing, truncation when shrinking).
P = numel(Lin);
n = min(Lin, Lout);
src = pick(cumsum(Lin) - Lin, rep(n)) + seq(n);
dst = pick(cumsum(Lout) - Lout, rep(n)) + seq(n);
out = zeros(sum(Lout), 1);
out(dst) = bits(src);
end

function s = seq(n)
s = (1:sum(n))' - pick(cumsum(n) - n, rep(n));
end
