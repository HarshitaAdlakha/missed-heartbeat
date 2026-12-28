function u = chan_decode(y, Lc, Lp, code, soft)
%CHAN_DECODE  Packet-wise channel decoding.
%   y    : demodulator output per coded bit (LLR, positive means bit 0)
%   soft : true -> soft-decision Viterbi; block codes always decide hard
%   u    : concatenated decoded information bits
if nargin < 5, soft = false; end
switch code
    case 'none'
        u = double(y < 0);
    case {'ham74', 'bch157'}
        [~, H, n, k, synTab] = block_code(code);
        r = reshape(double(y < 0), n, [])';
        s = mod(r * H', 2) * 2.^(size(H,1)-1:-1:0)';
        r = mod(r + synTab(s + 1, :), 2);       % add coset leader
        m = r(:, n-k+1:n);                      % systematic part
        Lk = Lc/n*k;
        u = repack(reshape(m', [], 1), Lk, Lp);
    case 'conv'
        if ~soft, y = sign(y); y(y == 0) = 1; end
        P = numel(Lp); T = max(Lp) + 6;
        Y = to_matrix(y, Lc, 2*T);
        U = zeros(P, T);
        B = 192;                                % packets per batch
        for a = 1:B:P
            b = min(P, a + B - 1);
            U(a:b, :) = viterbi_k7(Y(a:b, :), Lp(a:b) + 6);
        end
        u = from_matrix(U, Lp);
end
end
