function exp1_validation(root)
%EXP1_VALIDATION  Check every transmission block against closed-form
%theory before it is trusted with ECG data.
%   (a) uncoded BER of BPSK, QPSK, 16-QAM, coherent/noncoherent BFSK and
%       DBPSK versus textbook expressions (Haykin Ch. 7);
%   (b) a passband BPSK run with carrier and Hilbert-transform complex
%       envelope, to show the baseband model is the same channel;
%   (c) post-decoding BER of Hamming (7,4), BCH (15,7) and the K = 7
%       convolutional code (hard and soft Viterbi) versus bounds.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
randn('state', 1); rand('state', 1); %#ok<RAND>
EbN0dB = 0:1:12; g = 10.^(EbN0dB/10);
Q = @(x) 0.5*erfc(x/sqrt(2));

% ---- (a) modulation --------------------------------------------------
mods = {'bpsk','qpsk','qam16','bfsk_coh','bfsk_nc','dbpsk'};
th = [Q(sqrt(2*g)); Q(sqrt(2*g)); 3/8*erfc(sqrt(0.4*g)); Q(sqrt(g)); ...
      0.5*exp(-g/2); 0.5*exp(-g)];
nb = 2e6;
berMod = zeros(numel(mods), numel(g));
for m = 1:numel(mods)
    for i = 1:numel(g)
        c = double(rand(nb, 1) > 0.5);
        y = modem_awgn(c, mods{m}, g(i));
        berMod(m, i) = mean((y < 0) ~= c);
    end
    fprintf('%-9s ', mods{m}); fprintf('%.2e ', berMod(m, :)); fprintf('\n');
end

% ---- (b) passband BPSK with Hilbert-transform complex envelope --------
pbEb = 0:2:8; berPB = zeros(size(pbEb));
ns = 64; fc = 16;  % samples/bit, carrier cycles/bit (fc >> bit rate, so the
                   % analytic signal of the rectangular-pulse carrier is accurate)
for i = 1:numel(pbEb)
    nerr = 0; nbits = 0;
    for blk = 1:4                         % 4 x 5e4 bits keeps memory < 0.5 GB
        b = double(rand(5e4, 1) > 0.5);
        t = (0:numel(b)*ns-1)'/ns;
        a = kron(1 - 2*b, ones(ns, 1));
        s = sqrt(2)*a.*cos(2*pi*fc*t);        % unit energy per bit (Ts = 1)
        N0 = 1/10^(pbEb(i)/10);
        w = sqrt(N0/2*ns)*randn(size(s));     % white noise, PSD N0/2
        x = s + w;
        xa = analytic(x);                     % x + j*Hilbert{x}
        env = xa.*exp(-1j*2*pi*fc*t)/sqrt(2); % complex envelope
        z = sum(reshape(real(env), ns, []))'/ns;   % correlator / matched filter
        nerr = nerr + sum((z < 0) ~= b); nbits = nbits + numel(b);
    end
    berPB(i) = nerr/nbits;
end

% ---- (c) channel codes on BPSK ----------------------------------------
codes = {'ham74','bch157','conv','conv'}; soft = [0 0 0 1];
EbC = 0:0.5:8; gC = 10.^(EbC/10);
berCode = nan(numel(codes), numel(gC));
P = 400; Lpk = 1000*ones(P, 1);          % 400 packets x 1000 bits
for m = 1:numel(codes)
    for i = 1:numel(gC)
        u = double(rand(sum(Lpk), 1) > 0.5);
        [c, Lc, R] = chan_encode(u, Lpk, codes{m});
        y = modem_awgn(c, 'bpsk', R*gC(i));
        uh = chan_decode(y, Lc, Lpk, codes{m}, soft(m));
        berCode(m, i) = mean(uh ~= u);
        if berCode(m, i) == 0, break; end
    end
    fprintf('%-7s soft=%d ', codes{m}, soft(m));
    fprintf('%.1e ', berCode(m, :)); fprintf('\n');
end
% theory: block codes (bounded-distance decoding), conv union bound
thC = zeros(4, numel(gC));
thC(1, :) = blockBound(7, 4, 1, Q(sqrt(2*4/7*gC)));
thC(2, :) = blockBound(15, 7, 2, Q(sqrt(2*7/15*gC)));
pH = Q(sqrt(2*0.5*gC));
dd = 10:2:18; Bd = [36 211 1404 11633 77433];   % (133,171) spectrum
for j = 1:numel(dd)
    thC(4, :) = thC(4, :) + Bd(j)*Q(sqrt(2*dd(j)*0.5*gC));
    thC(3, :) = thC(3, :) + Bd(j)*hardPd(dd(j), pH);
end
save(fullfile(root, 'results', 'exp1_validation.mat'), 'EbN0dB', 'mods', ...
     'berMod', 'th', 'pbEb', 'berPB', 'EbC', 'codes', 'soft', 'berCode', 'thC');
end

function pb = blockBound(n, k, t, p)
pb = zeros(size(p));
for j = t+1:n
    pb = pb + (j + t)/n * nchoosek(n, j) * p.^j .* (1-p).^(n-j);
end
end

function P = hardPd(d, p)
% pairwise error probability of a weight-d path, hard decisions
P = zeros(size(p));
for e = ceil((d+1)/2):d
    P = P + nchoosek(d, e) * p.^e .* (1-p).^(d-e);
end
if mod(d, 2) == 0
    e = d/2;
    P = P + 0.5*nchoosek(d, e) * p.^e .* (1-p).^(d-e);
end
end

function xa = analytic(x)
% analytic signal via the FFT (same construction as Hilbert transform)
N = numel(x); X = fft(x);
h = zeros(N, 1);
if mod(N, 2) == 0
    h([1 N/2+1]) = 1; h(2:N/2) = 2;
else
    h(1) = 1; h(2:(N+1)/2) = 2;
end
xa = ifft(X.*h);
end
