function Xh = src_decode(bits, Lp, S, mode, H)
%SRC_DECODE  Inverse of SRC_ENCODE, vectorised across packets.
%   A bit error in PCM touches one sample. In the Huffman stream it can
%   shift every later codeword boundary in the packet (loss of codeword
%   synchronisation); the decoder then keeps going until the packet ends,
%   and holds the last value if it runs out of bits.
P = numel(Lp);
switch mode
    case 'pcm'
        B = reshape(bits, 11, [])';
        Xh = reshape(B * 2.^(10:-1:0)', S, P)';
    case 'huff'
        W = max(Lp) + H.Lmax + H.escBits + 11;
        M = zeros(P, W);
        row = rep(Lp);
        col = (1:sum(Lp))' - pick(cumsum(Lp) - Lp, rep(Lp));
        M(sub2ind([P W], row, col)) = bits;
        r = (1:P)';
        ptr = ones(P, 1);
        Xh = zeros(P, S);
        Xh(:, 1) = rd(M, r, ptr, 11, P, W); ptr = ptr + 11;
        pw16 = 2.^(H.Lmax-1:-1:0)';
        D = zeros(P, S-1);
        for j = 1:S-1
            live = ptr <= Lp;
            c = min(ptr, W - H.Lmax);
            idx = sub2ind([P W], repmat(r, 1, H.Lmax), c + (0:H.Lmax-1));
            v = M(idx) * pw16;
            k = H.lutSym(v + 1); L = H.lutLen(v + 1);
            dj = zeros(P, 1);
            ok = k > 0 & k < H.esc;
            dj(ok) = H.sym(k(ok));
            ptr = ptr + L;
            e = k == H.esc;
            if any(e)
                ev = rd(M, r(e), min(ptr(e), W - H.escBits), H.escBits, P, W);
                ev(ev >= 2048) = ev(ev >= 2048) - 4096;
                dj(e) = ev;
                ptr(e) = ptr(e) + H.escBits;
            end
            dj(~live) = 0;
            D(:, j) = dj;
        end
        Xh(:, 2:end) = D;
        Xh = cumsum(Xh, 2);
end
Xh = min(max(Xh, 0), 2047);
end

function v = rd(M, r, c, n, P, W)
idx = sub2ind([P W], repmat(r(:), 1, n), c(:) + (0:n-1));
v = M(idx) * 2.^(n-1:-1:0)';
end
