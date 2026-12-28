function exp4_dsss(root)
%EXP4_DSSS  Uncoded DSSS-BPSK under a narrowband jammer (JSR = 10 dB):
%BER versus Eb/N0 for spreading lengths N = 1, 7, 31, 127, the Gaussian
%approximation Pb = Q(sqrt(2/((Eb/N0)^-1 + JSR/N))), and a chip-level
%check of the per-bit model for N = 31.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
randn('state', 4); rand('state', 4); %#ok<RAND>
Q = @(x) 0.5*erfc(x/sqrt(2));
EbN0dB = 0:1:14; g = 10.^(EbN0dB/10);
Ns = [1 7 31 127]; JSRdB = 10; J = 10^(JSRdB/10);
nb = 1e6;
ber = zeros(numel(Ns), numel(g)); thr = ber;
for a = 1:numel(Ns)
    for i = 1:numel(g)
        c = double(rand(nb, 1) > 0.5);
        y = dsss_bpsk(c, 1/g(i), Ns(a), JSRdB);
        ber(a, i) = mean((y < 0) ~= c);
        thr(a, i) = Q(sqrt(2./(1./g(i) + J/Ns(a))));
    end
    fprintf('N=%3d ', Ns(a)); fprintf('%.1e ', ber(a, :)); fprintf('\n');
end
chipEb = 0:2:12; berChip = zeros(size(chipEb));
for i = 1:numel(chipEb)
    c = double(rand(2e5, 1) > 0.5);
    y = dsss_bpsk(c, 10^(-chipEb(i)/10), 31, JSRdB, true);
    berChip(i) = mean((y < 0) ~= c);
end
save(fullfile(root, 'results', 'exp4_dsss.mat'), 'EbN0dB', 'Ns', 'JSRdB', ...
     'ber', 'thr', 'chipEb', 'berChip');
end
