function H = huff_build(d, Lmax)
%HUFF_BUILD  Length-limited Huffman code for first differences of ECG
%samples. Rare differences are sent as an escape codeword followed by a
%12-bit two's-complement value, which keeps every codeword <= Lmax bits
%and makes a 2^Lmax lookup table possible at the receiver.
%   d    : training differences (integers)
%   H    : struct with code table, lookup table and statistics
if nargin < 2, Lmax = 16; end
d = d(:);
R = 2047;
cnt = accumarray(d + R + 1, 1, [2*R+1, 1]);     % symbols -R..R
inc = find(cnt > 0);                            % candidate symbols
escCnt = 1;                                     % keep escape alive
while true
    w = [cnt(inc); escCnt];
    len = huff_lengths(w);
    if max(len) <= Lmax, break; end
    [~, j] = min(cnt(inc));                     % fold rarest into escape
    escCnt = escCnt + cnt(inc(j));
    inc(j) = [];
end
nsym = numel(inc);
% canonical code assignment (sort by length, then symbol)
[~, ord] = sortrows([len, (1:numel(len))']);
code = zeros(size(len));
c = 0; prevL = len(ord(1));
for k = 1:numel(ord)
    L = len(ord(k));
    c = c * 2^(L - prevL);
    code(ord(k)) = c;
    c = c + 1; prevL = L;
end
H.Lmax = Lmax;
H.sym = inc - R - 1;             % difference value of each codeword
H.len = len; H.code = code;      % last entry is the escape codeword
H.esc = nsym + 1;
H.escBits = 12;
% map difference -> codeword index (escape for anything not in table)
H.map = H.esc * ones(2*R+1, 1);
H.map(inc) = 1:nsym;
% decoding lookup table indexed by the next Lmax bits
H.lutSym = zeros(2^Lmax, 1); H.lutLen = zeros(2^Lmax, 1);
for k = 1:numel(len)
    a = code(k) * 2^(Lmax - len(k));
    b = a + 2^(Lmax - len(k)) - 1;
    H.lutSym(a+1:b+1) = k; H.lutLen(a+1:b+1) = len(k);
end
p = w / sum(w);
H.avgLen = sum(p .* len) + (escCnt/sum(w))*H.escBits;
H.kraft = sum(2.^(-len));
end

function len = huff_lengths(w)
% Huffman codeword lengths by repeated merging of the two lightest nodes
n = numel(w);
len = zeros(n, 1);
node = num2cell(1:n);
wt = w(:)';
while numel(wt) > 1
    [wt, o] = sort(wt); node = node(o);
    m = [node{1}, node{2}];
    len(m) = len(m) + 1;
    wt = [wt(1) + wt(2), wt(3:end)];
    node = [{m}, node(3:end)];
end
if n == 1, len = 1; end
end
