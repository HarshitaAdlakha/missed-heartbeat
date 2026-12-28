function [c, Lc, R] = chan_encode(bits, Lp, code)
%CHAN_ENCODE  Packet-wise channel coding.
%   code : 'none' | 'ham74' | 'bch157' | 'conv'
%   Every packet is coded on its own (block codes: zero padding to a whole
%   number of blocks; convolutional code: zero-tail termination), so a
%   decoding failure never leaks into the next packet.
%   c  : concatenated coded bits, Lc : coded bits per packet,
%   R  : nominal code rate
switch code
    case 'none'
        c = bits; Lc = Lp; R = 1;
    case {'ham74', 'bch157'}
        [G, ~, n, k] = block_code(code);
        Lk = k*ceil(Lp/k);
        u = repack(bits, Lp, Lk);
        c = reshape(mod(reshape(u, k, [])' * G, 2)', [], 1);
        Lc = Lk/k*n; R = k/n;
    case 'conv'
        [g1, g2] = conv_poly();
        P = numel(Lp); T = max(Lp) + 6;
        U = to_matrix(bits, Lp, T);
        C1 = mod(filter(g1, 1, U, [], 2), 2);
        C2 = mod(filter(g2, 1, U, [], 2), 2);
        C = zeros(P, 2*T);
        C(:, 1:2:end) = C1; C(:, 2:2:end) = C2;
        Lc = 2*(Lp + 6);
        c = from_matrix(C, Lc);
        R = 1/2;
    otherwise
        error('unknown code %s', code);
end
end
