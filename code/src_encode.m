function [bits, Lp] = src_encode(X, mode, H)
%SRC_ENCODE  Source-encode packets of ECG samples.
%   X    : P x S matrix, one packet (1 s of ECG) per row, values 0..2047
%   mode : 'pcm'  - 11-bit natural binary PCM
%          'huff' - first sample in 11-bit PCM, then Huffman-coded first
%                   differences (DPCM + entropy coding, lossless)
%   bits : concatenated bit stream of all packets (column, double 0/1)
%   Lp   : P x 1 number of bits in each packet
[P, S] = size(X);
switch mode
    case 'pcm'
        B = zeros(P, S*11);
        for b = 1:11
            B(:, b:11:end) = bitget(X, 12 - b);
        end
        bits = reshape(B', [], 1);
        Lp = 11*S*ones(P, 1);
    case 'huff'
        D = diff(X, 1, 2);                      % P x (S-1)
        idx = H.map(D + 2048);                  % codeword index
        isEsc = idx == H.esc;
        % token table, row-major per packet: [raw, c1, e1, c2, e2, ...]
        val = zeros(P, 1 + 2*(S-1)); len = val;
        val(:, 1) = X(:, 1); len(:, 1) = 11;
        val(:, 2:2:end) = H.code(idx); len(:, 2:2:end) = H.len(idx);
        ev = mod(D, 4096); ev(~isEsc) = 0;
        val(:, 3:2:end) = ev; len(:, 3:2:end) = H.escBits * isEsc;
        Lp = sum(len, 2);
        v = reshape(val', [], 1); l = reshape(len', [], 1);
        keep = l > 0; v = v(keep); l = l(keep);
        tok = rep(l);
        off = (1:sum(l))' - pick(cumsum(l) - l, rep(l));
        bits = bitget(v(tok), l(tok) - off + 1);
    otherwise
        error('unknown source mode');
end
bits = double(bits(:));
end
