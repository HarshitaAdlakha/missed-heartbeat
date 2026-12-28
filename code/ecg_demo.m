%ECG_DEMO  Class demonstration (about 5 minutes on a laptop, GNU Octave or MATLAB).
%
%   When does a bit error become a missed heartbeat?
%
%   Run from the code/ folder:   >> ecg_demo
%   Change EbN0 below and run again to show the audience a different link.
%
%   Part 1  the patient           real ECG from MIT-BIH, cardiologist labels
%   Part 2  the source (M3)       entropy and Huffman coding of the ECG
%   Part 3  the channel (M1, M2)  BPSK over AWGN, simulated BER vs theory
%   Part 4  the full link (M4,M5) one patient through four links, live,
%                                 scored the way a clinician would care
%   Part 5  the big picture       precomputed results for 22 patients

clear; close all;
EbN0 = 6;          % dB per information bit, try 4, 6 or 8
EbConv = 2;        % dB for the convolutionally coded link
rec = '233';       % patient record (233 has many ventricular beats)
minutes = 30;      % whole record; the first 5 min are a detector warm-up (EC57)
pauseBetween = true;

root = fileparts(fileparts(mfilename('fullpath')));
C = load(fullfile(root, 'data', 'mitdb_cache.mat'));
db = C.db; fs = C.fs; S = 360;
next = @() pauseBetween && isempty(input('  [Enter] to continue ', 's'));

%% Part 1 - the patient
i = find(strcmp({db.rec}, rec));
x = double(db(i).x); x = x(1:min(end, minutes*60*fs)); x = x(:);
ann = db(i).ann;
keep = ann.samp <= numel(x);
ann.samp = ann.samp(keep); ann.code = ann.code(keep);
fprintf('\n=== Part 1: patient %s, MLII lead, %d Hz, 11-bit samples ===\n', rec, fs);
fprintf('  %d beats labelled by cardiologists in %d min, %d of them ventricular (V)\n', ...
    sum(ismember(ann.code, [1:13 25 34 35 38 41])), minutes, sum(ismember(ann.code, [5 10 41])));
figure('name', 'Part 1: the patient', 'color', 'w');
t = (0:numel(x)-1)/fs; w = (300*fs+1):(310*fs);
plot(t(w), (x(w)-1024)/200, 'k'); hold on;
v = ann.samp(ismember(ann.code, [5 10 41]) & ann.samp >= w(1) & ann.samp <= w(end));
plot(t(v), (x(v)-1024)/200, 'rv', 'markerfacecolor', 'r');
xlabel('Time (s)'); ylabel('mV'); title(sprintf('Record %s: red = ventricular beats', rec));
next();

%% Part 2 - the source: entropy and Huffman coding
fprintf('\n=== Part 2: information theory of the ECG ===\n');
[ds1, ~] = splits();
H = train_huffman(db, ds1, S);               % trained on OTHER patients only
d = diff(x);
p = histc(d, unique(d)); p = p/sum(p);
px = histc(x, unique(x)); px = px/sum(px);
fprintf('  entropy of raw samples       H(x) = %.2f bits/sample\n', -sum(px.*log2(px)));
fprintf('  entropy of differences       H(d) = %.2f bits/sample\n', -sum(p.*log2(p)));
P = floor(numel(x)/S); X = reshape(x(1:P*S), S, [])';
[bp, Lpp] = src_encode(X, 'pcm', H);
[bh, Lph] = src_encode(X, 'huff', H);
fprintf('  PCM                %6.0f bits/s\n', numel(bp)/P);
fprintf('  DPCM + Huffman     %6.0f bits/s  (%.1fx fewer bits, lossless)\n', ...
    numel(bh)/P, numel(bp)/numel(bh));
fprintf('  Fewer bits = less radio energy. But one Huffman bit error can\n');
fprintf('  desynchronise the rest of the packet. Which effect wins?\n');
next();

%% Part 3 - the channel: BPSK on AWGN vs theory
fprintf('\n=== Part 3: BPSK over AWGN, simulation vs Q(sqrt(2Eb/N0)) ===\n');
eb = 0:2:10; ber = zeros(size(eb)); nb = 2e5;
for k = 1:numel(eb)
    c = rand(nb, 1) > 0.5;
    y = modem_awgn(c, 'bpsk', 10^(eb(k)/10));
    ber(k) = mean((y < 0) ~= c);
    fprintf('  Eb/N0 %2d dB   simulated %.2e   theory %.2e\n', eb(k), ber(k), ...
        0.5*erfc(sqrt(10^(eb(k)/10))));
end
figure('name', 'Part 3: BPSK', 'color', 'w');
semilogy(eb, 0.5*erfc(sqrt(10.^(eb/10))), 'k-', eb, max(ber, 1e-7), 'ro');
grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER'); legend('theory', 'simulation');
next();

%% Part 4 - one patient through four links, live
fprintf('\n=== Part 4: the whole link with channel coding, live ===\n');
cfg = {'pcm', 'none', EbN0, sprintf('PCM, uncoded, %g dB', EbN0);
       'huff', 'none', EbN0, sprintf('Huffman, uncoded, %g dB', EbN0);
       'huff', 'bch157', EbN0, sprintf('Huffman + BCH(15,7), %g dB', EbN0);
       'huff', 'conv', EbConv, sprintf('Huffman + conv K=7 soft, %g dB', EbConv)};
xs = x(1:P*S);
m0 = clinical_metrics(pan_tompkins(xs, fs), ann, fs, numel(xs), xs, xs);
fprintf('  %-38s %8s %7s %7s %9s %9s %8s\n', 'link', 'BER', 'Se %', '+P %', ...
    'missed/h', 'false/h', 'pauses/h');
fprintf('  %-38s %8s %7.2f %7.2f %9s %9s %8s\n', 'original signal (no channel)', '-', ...
    100*m0.tp/(m0.tp+m0.fn), 100*m0.tp/(m0.tp+m0.fp), '-', '-', '-');
row = @(name, ber, m) fprintf('  %-38s %8.1e %7.2f %7.2f %9.0f %9.0f %8.1f\n', ...
    name, ber, 100*m.tp/(m.tp+m.fn), 100*m.tp/(m.tp+m.fp), (m.fn - m0.fn)/m.hours, ...
    (m.fp - m0.fp)/m.hours, (m.pauseFA - m0.pauseFA)/m.hours);
sig = cell(1, 4);
for k = 1:4
    randn('state', 7); rand('state', 7); %#ok<RAND>
    [b, Lp] = src_encode(X, cfg{k,1}, H);
    [c, Lc, R] = chan_encode(b, Lp, cfg{k,2});
    y = modem_awgn(c, 'bpsk', R*10^(cfg{k,3}/10));
    u = chan_decode(y, Lc, Lp, cfg{k,2}, true);
    xh = reshape(src_decode(u, Lp, S, cfg{k,1}, H)', [], 1);
    m = clinical_metrics(pan_tompkins(xh, fs), ann, fs, numel(xs), xs, xh);
    sig{k} = xh;
    row(cfg{k,4}, mean(u ~= b), m);
    if k == 2                     % same link, but blank packets that fail the CRC
        pe = accumarray(rep(Lp), u ~= b, [P 1]) > 0;
        Xd = reshape(xh, S, [])';
        for j = find(pe)'
            if j == 1, Xd(j, :) = 1024; else, Xd(j, :) = Xd(j-1, end); end
        end
        xd = reshape(Xd', [], 1);
        md = clinical_metrics(pan_tompkins(xd, fs), ann, fs, numel(xs), xs, xd);
        row('  same, bad packets blanked', mean(u ~= b), md);
    end
end
figure('name', 'Part 4: what the clinician sees', 'color', 'w');
w = (600*fs+1):(610*fs); tt = (0:numel(w)-1)/fs;
subplot(5, 1, 1); plot(tt, (xs(w)-1024)/200, 'k'); ylim([-3 3]); title('original');
for k = 1:4
    subplot(5, 1, k+1); plot(tt, (sig{k}(w)-1024)/200, 'k'); ylim([-3 3]); title(cfg{k,4});
end
xlabel('Time (s)');
fprintf('  Same BER does not mean same harm: look at the missed/false beat columns.\n');
next();

%% Part 5 - the big picture from the full experiment (22 patients)
fprintf('\n=== Part 5: 22 unseen patients, 10 link designs (precomputed) ===\n');
tt = fullfile(root, 'results', 'target_table.txt');
if exist(tt, 'file'), type(tt); end
F = fullfile(root, 'figures');
for f = {'fig6_cost_vs_cn0.png', 'fig7_alarms_hr.png'}
    fn = fullfile(F, f{1});
    if exist(fn, 'file')
        figure('name', f{1}, 'color', 'w'); imshow(imread(fn));
    end
end
fprintf('\n  Take-aways:\n');
fprintf('  1. Compression + strong coding needs the least received power.\n');
fprintf('  2. Showing corrupted packets -> false beats (clinician workload).\n');
fprintf('     Blanking them -> missed beats and false pauses (patient risk).\n');
fprintf('  3. Soft-decision Viterbi saves 2-3 dB of received power over hard decisions.\n');
