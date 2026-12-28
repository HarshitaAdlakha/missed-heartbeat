function y = fading_bpsk(c, Lc, N0, fd, intl)
%FADING_BPSK  Coherent BPSK over a time-varying flat Rayleigh channel.
%   The complex gain h(t) follows Clarke's model (autocorrelation
%   J0(2*pi*fd*tau)), generated with the statistical sum-of-sinusoids
%   simulator of Zheng and Xiao (2002) on a 1-kHz grid and interpolated to
%   the instant at which each coded bit is sent. E|h|^2 = 1, so EsN0 is the
%   AVERAGE energy per coded bit over N0. The receiver knows h (ideal
%   channel estimate) and returns the LLR 4*Re(conj(h)*r)/N0.
%   c    : coded bits of a whole record (column)
%   Lc   : coded bits per 1-s packet; bit k of packet p is sent at
%          t = (p-1) + (k-0.5)/Lc(p) seconds, so the fade is continuous
%          across packets
%   fd   : maximum Doppler shift (Hz); 8.2 Hz = walking at 1 m/s at 2.45 GHz
%   intl : true -> block interleaver inside each packet (32 columns: written
%          by rows, sent by columns), so neighbouring coded bits are sent
%          Lc/32 bit periods apart. Interleaving followed by deinterleaving
%          is simulated exactly by giving coded bit j the channel gain of
%          the slot it occupies on air.
c = c(:); Lc = Lc(:); P = numel(Lc);
M = 16;                                     % sinusoids per quadrature
fs = 1000;                                  % fading grid (Hz), >> fd
tg = (0:P*fs)'/fs;
th = 2*pi*rand - pi;
al = (2*pi*(1:M) - pi + th)/(4*M);          % arrival angles (1 x M)
ph = 2*pi*rand(1, M) - pi; ps = 2*pi*rand(1, M) - pi;
w = 2*pi*fd;
hg = complex(zeros(numel(tg), 1));
for a = 1:2e5:numel(tg)                     % chunks keep memory small
    k = a:min(numel(tg), a + 2e5 - 1);
    hg(k) = (sum(cos(w*tg(k)*cos(al) + ph), 2) + ...
             1j*sum(cos(w*tg(k)*sin(al) + ps), 2)) / sqrt(M);
end
y = zeros(size(c));
sg = sqrt(N0/2);
off = [0; cumsum(Lc)];
B = 200;                                    % packets per block
for p0 = 1:B:P
    pk = p0:min(P, p0 + B - 1);
    idx = (off(pk(1)) + 1):off(pk(end) + 1);
    t = zeros(numel(idx), 1); pos = 0;
    for p = pk
        n = Lc(p); slot = (1:n)';
        if intl
            j = (0:n-1)';                   % row-wise write position of bit j
            [~, order] = sortrows([mod(j, 32), floor(j/32)]);   % column-wise read
            slot = zeros(n, 1); slot(order) = (1:n)';           % on-air slot of bit j
        end
        t(pos + (1:n)) = (p - 1) + (slot - 0.5)/n;
        pos = pos + n;
    end
    h = interp1(tg, hg, t, 'linear');
    r = h.*(1 - 2*c(idx)) + sg*(randn(numel(idx), 1) + 1j*randn(numel(idx), 1));
    y(idx) = 4*real(conj(h).*r)/N0;
end
y(y == 0) = 1;
end
