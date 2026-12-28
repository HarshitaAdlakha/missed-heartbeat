function y = modem_awgn(c, scheme, EsN0, Lc)
%MODEM_AWGN  Map coded bits to a signal constellation, add white Gaussian
%noise and demodulate, all in the signal-space (vector-channel)
%representation of Haykin Ch. 7: the correlator / matched-filter outputs
%are sufficient statistics, so simulating them is exact for AWGN.
%   c     : coded bits (0/1 column)
%   EsN0  : energy per CODED bit over N0 (linear)
%   Lc    : coded bits per packet (only needed for 'rayl:fd:intl', the
%           Rayleigh-fading channel of FADING_BPSK)
%   y     : one real value per coded bit, positive means bit 0.
%           Coherent schemes return LLRs (usable by a soft decoder);
%           noncoherent and differential schemes return +-1 decisions.
c = c(:); n = numel(c);
N0 = 1/EsN0;                       % unit energy per coded bit
sg = sqrt(N0/2);                   % noise std per real dimension
if strncmp(scheme, 'dsss', 4)      % 'dsss:N:JSRdB'
    p = strsplit(scheme, ':');
    y = dsss_bpsk(c, N0, str2double(p{2}), str2double(p{3}));
    return
end
if strncmp(scheme, 'rayl', 4)      % 'rayl:fd:intl', e.g. 'rayl:8.2:1'
    p = strsplit(scheme, ':');      % needs Lc, the coded bits per packet
    y = fading_bpsk(c, Lc, N0, str2double(p{2}), str2double(p{3}) > 0);
    return
end
switch scheme
    case 'bpsk'
        r = (1 - 2*c) + sg*randn(n, 1);
        y = 4*r/N0;
    case 'qpsk'                    % Gray, one bit on each of I and Q
        cc = [c; zeros(mod(n, 2), 1)];
        s = ((1 - 2*cc(1:2:end)) + 1j*(1 - 2*cc(2:2:end)));
        r = s + sg*(randn(size(s)) + 1j*randn(size(s)));
        y = zeros(numel(cc), 1);
        y(1:2:end) = 4*real(r)/N0; y(2:2:end) = 4*imag(r)/N0;
        y = y(1:n);
    case 'qam16'                   % Gray per dimension, max-log LLRs
        pad = mod(-n, 4);
        cc = [c; zeros(pad, 1)];
        B = reshape(cc, 4, [])';
        lev = [-3 -1 3 1];        % Gray: 00->-3 01->-1 10->+3 11->+1
        a = sqrt(4/10);            % 4 bits/symbol, mean |s|^2 = 10
        I = a*lev(2*B(:,1) + B(:,2) + 1)';
        Q = a*lev(2*B(:,3) + B(:,4) + 1)';
        rI = I + sg*randn(size(I)); rQ = Q + sg*randn(size(Q));
        Y = [pam_llr(rI, a, N0), pam_llr(rQ, a, N0)];
        y = reshape(Y', [], 1); y = y(1:n);
    case 'bfsk_coh'                % orthogonal tones, coherent correlators
        r0 = (c == 0) + sg*randn(n, 1);
        r1 = (c == 1) + sg*randn(n, 1);
        y = 2*(r0 - r1)/N0;
    case 'bfsk_nc'                 % envelope (square-law) detection
        th = 2*pi*rand(n, 1);
        z = sg*(randn(n, 2) + 1j*randn(n, 2));
        z(:, 1) = z(:, 1) + (c == 0).*exp(1j*th);
        z(:, 2) = z(:, 2) + (c == 1).*exp(1j*th);
        y = sign(abs(z(:,1)) - abs(z(:,2)));
    case 'dbpsk'                   % differential encoding, unknown phase
        d = mod(cumsum([0; c]), 2);
        th = 2*pi*rand;
        r = (1 - 2*d)*exp(1j*th) + sg*(randn(n+1, 1) + 1j*randn(n+1, 1));
        y = sign(real(r(2:end) .* conj(r(1:end-1))));
    otherwise
        error('unknown scheme %s', scheme);
end
y(y == 0) = 1;
end

function L = pam_llr(r, a, N0)
% max-log LLRs of the two Gray-coded bits of 4-PAM {-3,-1,+3,+1}*a
lev = a*[-3 -1 3 1];               % index = 2*b1 + b2 + 1
d = (r - lev).^2;                  % implicit expansion, n x 4
L = [min(d(:,3:4), [], 2) - min(d(:,1:2), [], 2), ...
     min(d(:,[2 4]), [], 2) - min(d(:,[1 3]), [], 2)] / N0;
end
