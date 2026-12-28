function y = dsss_bpsk(c, N0, N, JSRdB, chipLevel)
%DSSS_BPSK  Direct-sequence spread-spectrum BPSK with an m-sequence of
%length N, received in AWGN plus a continuous-wave (narrowband) jammer
%whose power is JSRdB above the signal power.
%   Each coded bit (unit energy) is spread over N chips of energy 1/N.
%   The jammer tone has a random frequency offset (up to 0.1 cycles per
%   chip) and random phase per packet-sized block. After despreading the
%   jammer term for bit k is Re{sqrt(J) e^{j(phi + 2 pi f k N)} A(f)},
%   A(f) = sum_n c_n e^{j 2 pi f n} / sqrt(N), so it can be computed per
%   bit exactly. chipLevel = true simulates every chip instead (slow; used
%   to check the per-bit shortcut).
%   N = 1 means no spreading. Output: LLRs that assume AWGN only, i.e. a
%   receiver that does not know the jammer is there.
if nargin < 5, chipLevel = false; end
c = c(:); n = numel(c);
pn = mseq(N);
J = 10^(JSRdB/10);                     % jammer power / signal power
blk = 4096;                            % bits per jammer realisation
nb = ceil(n/blk);
f = 0.1*rand(nb, 1); ph = 2*pi*rand(nb, 1);
y = zeros(n, 1);
for q = 1:nb
    a = (q-1)*blk + 1; b = min(n, q*blk); k = (0:b-a)';
    s = 1 - 2*c(a:b);
    if ~chipLevel
        A = sum(pn .* exp(1j*2*pi*f(q)*(0:N-1)')) / sqrt(N);
        jam = real(sqrt(2*J/N) * exp(1j*(ph(q) + 2*pi*f(q)*N*k)) * A);
        z = s + jam + sqrt(N0/2)*randn(size(s));
    else
        chips = kron(s, pn) / sqrt(N);                   % energy 1/N each
        m = (0:numel(chips)-1)';
        jam = real(sqrt(2*J/N) * exp(1j*(ph(q) + 2*pi*f(q)*m)));
        r = chips + jam + sqrt(N0/2)*randn(size(chips));
        z = reshape(r, N, []).' * pn / sqrt(N);          % despread
    end
    y(a:b) = 4*z/N0;
end
end

function pn = mseq(N)
% maximal-length sequence (+-1) from a Fibonacci LFSR
switch N
    case 1,   pn = 1; return
    case 7,   taps = [3 2];
    case 31,  taps = [5 3];
    case 127, taps = [7 6];
    otherwise, error('unsupported length');
end
m = taps(1); reg = ones(1, m); pn = zeros(N, 1);
for i = 1:N
    pn(i) = reg(m);
    fb = mod(sum(reg(taps)), 2);
    reg = [fb, reg(1:m-1)];
end
pn = 1 - 2*pn;
end
