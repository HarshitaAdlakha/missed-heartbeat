function exp6_fading_validation(root)
%EXP6_FADING_VALIDATION  Check the Rayleigh-fading channel before using it
%on patients: (a) uncoded BPSK against Pb = (1 - sqrt(g/(1+g)))/2,
%(b) the empirical autocorrelation of h against J0(2*pi*fd*tau),
%(c) the K=7 code with soft decisions, with and without the packet
%interleaver, at walking (8.2 Hz) and resting (0.82 Hz) Doppler.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
randn('state', 6); rand('state', 6); %#ok<RAND>
fdW = 8.2; fdR = 0.82;

% (a) uncoded BPSK, 600 packets of 3960 bits (PCM rate)
EbU = 0:5:40; P = 600; Lc = 3960*ones(P, 1);
berU = zeros(size(EbU)); thU = berU;
c = double(rand(sum(Lc), 1) > 0.5);
for i = 1:numel(EbU)
    g = 10^(EbU(i)/10);
    y = modem_awgn(c, sprintf('rayl:%g:0', fdW), g, Lc);
    berU(i) = mean((y < 0) ~= c);
    thU(i) = 0.5*(1 - sqrt(g/(1 + g)));
end

% (b) autocorrelation of h, recovered from noiseless LLRs of all-zero bits
Lh = 1000*ones(120, 1);
y = fading_bpsk(zeros(sum(Lh), 1), Lh, 1e-6, fdW, false);   % y = 4|h|^2/N0
% |h|^2 autocorrelation of a Rayleigh process is 1 + J0^2(2 pi fd tau)
a = y*1e-6/4;
lag = 0:5:300;                         % in samples of 1 ms
ac = arrayfun(@(L) mean(a(1:end-L).*a(1+L:end)), lag) / mean(a)^2;
acTh = 1 + besselj(0, 2*pi*fdW*lag/1000).^2;

% (c) coded, Huffman-like packets of 1582 info bits
EbC = 0:2:24; P = 300; Lp = 1582*ones(P, 1);
bits = double(rand(sum(Lp), 1) > 0.5);
[cc, Lcc, R] = chan_encode(bits, Lp, 'conv');
cases = {sprintf('rayl:%g:1', fdW), sprintf('rayl:%g:0', fdW), sprintf('rayl:%g:1', fdR)};
berC = zeros(numel(cases), numel(EbC)); perC = berC;
for k = 1:numel(cases)
    for i = 1:numel(EbC)
        y = modem_awgn(cc, cases{k}, R*10^(EbC(i)/10), Lcc);
        u = chan_decode(y, Lcc, Lp, 'conv', true);
        e = u ~= bits;
        berC(k, i) = mean(e);
        perC(k, i) = mean(accumarray(rep(Lp), e, [P 1]) > 0);
    end
    fprintf('%-14s BER %s\n', cases{k}, sprintf('%.1e ', berC(k, :)));
end
fprintf('uncoded sim/theory: %s\n', sprintf('%.3f ', berU./thU));
fprintf('|h|^2 autocorr max abs dev from 1+J0^2: %.3f\n', max(abs(ac - acTh)));
save(fullfile(root, 'results', 'exp6_fading.mat'), 'EbU', 'berU', 'thU', 'lag', 'ac', 'acTh', ...
     'EbC', 'cases', 'berC', 'perC', 'fdW', 'fdR');
end
