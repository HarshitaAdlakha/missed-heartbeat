function U = viterbi_k7(Y, T)
%VITERBI_K7  Maximum-likelihood (Viterbi) decoding of the K = 7, rate-1/2
%code, vectorised across packets. Each packet is zero-tail terminated.
%   Y : P x 2Tmax received values, >0 means coded bit 0 (soft LLRs, or
%       +-1 hard decisions, which turns the metric into Hamming distance)
%   T : P x 1 trellis length of each packet (info bits + 6 tail bits)
%   U : P x Tmax decoded input bits
persistent tab
if isempty(tab)
    [g1, g2] = conv_poly();
    ns = (0:63)';
    uin = mod(ns, 2);
    p0 = floor(ns/2); p1 = p0 + 32;
    tab.p0 = p0 + 1; tab.p1 = p1 + 1;
    % output label of the branch (prev state -> ns); window bit 0 = input,
    % bit j = state bit j-1 (most recent first)
    lab = @(p) [uin, bitget(p, 1), bitget(p, 2), bitget(p, 3), ...
                bitget(p, 4), bitget(p, 5), bitget(p, 6)];
    w0 = lab(p0); w1 = lab(p1);
    tab.i0 = 2*mod(w0*g1', 2) + mod(w0*g2', 2) + 1;
    tab.i1 = 2*mod(w1*g1', 2) + mod(w1*g2', 2) + 1;
end
[P, L2] = size(Y); Tm = L2/2;
PM = -inf(P, 64); PM(:, 1) = 0;
D = false(P, 64, Tm);
for t = 1:Tm
    y1 = Y(:, 2*t-1); y2 = Y(:, 2*t);
    BM = [y1+y2, y1-y2, -y1+y2, -y1-y2];         % labels 00 01 10 11
    m0 = PM(:, tab.p0) + BM(:, tab.i0);
    m1 = PM(:, tab.p1) + BM(:, tab.i1);
    d = m1 > m0;
    D(:, :, t) = d;
    PM = max(m0, m1);
    if mod(t, 512) == 0, PM = PM - max(PM, [], 2); end
end
% trace back from state 0 at each packet's own end
U = zeros(P, Tm);
s = zeros(P, 1);
rows = (1:P)';
for t = Tm:-1:1
    act = t <= T;
    U(act, t) = mod(s(act), 2);
    d = D(sub2ind([P 64 Tm], rows, s + 1, t*ones(P, 1)));
    sn = floor(s/2) + 32*d;
    s(act) = sn(act);
end
end
