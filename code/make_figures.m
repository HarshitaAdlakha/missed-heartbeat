function make_figures(root)
%MAKE_FIGURES  Produce every figure of the paper from results/*.mat.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
R = fullfile(root, 'results'); F = fullfile(root, 'figures');
set(0, 'defaultaxesfontsize', 8, 'defaulttextfontsize', 8, ...
       'defaultlinelinewidth', 1, 'defaultaxesfontname', 'Helvetica');
col = [0 0.447 0.741; 0.85 0.325 0.098; 0.929 0.694 0.125; ...
       0.494 0.184 0.556; 0.466 0.674 0.188; 0.301 0.745 0.933];

%% Fig. 2 - modulation validation
V = load(fullfile(R, 'exp1_validation.mat'));
figure('visible', 'off'); hold on; box on; grid on;
names = {'BPSK','QPSK','16-QAM','BFSK (coh.)','BFSK (noncoh.)','DBPSK'};
mk = 'osd^v>';
h = zeros(1, 6);
for m = 1:6
    semilogy(V.EbN0dB, V.th(m, :), '-', 'color', col(m, :));
    b = V.berMod(m, :); b(b == 0) = nan;
    h(m) = semilogy(V.EbN0dB, b, mk(m), 'color', col(m, :), 'markersize', 4);
end
hp = semilogy(V.pbEb, max(V.berPB, eps), 'kx', 'markersize', 7);
set(gca, 'yscale', 'log'); ylim([1e-6 0.5]); xlim([0 12]);
xlabel('E_b/N_0 (dB)'); ylabel('Bit error rate');
lg2 = legend([h hp], [names, {'BPSK, passband'}], 'fontsize', 6);
set(gca, 'position', [0.13 0.17 0.50 0.76]);
set(lg2, 'units', 'normalized', 'position', [0.60 0.25 0.28 0.60], 'box', 'off');
save_fig(F, 'fig2_mod_validation', 3.5, 2.35);

%% Fig. 3 - channel code validation
figure('visible', 'off'); hold on; box on; grid on;
g = 10.^(V.EbC/10);
semilogy(V.EbC, 0.5*erfc(sqrt(g)), 'k--');
lab = {'Hamming (7,4)','BCH (15,7)','Conv. K=7, hard','Conv. K=7, soft'};
h = zeros(1, 4);
for m = 1:4
    t = V.thC(m, :); t(t > 0.5) = nan;
    semilogy(V.EbC, t, '-', 'color', col(m, :));
    b = V.berCode(m, :); b(b == 0) = nan;
    h(m) = semilogy(V.EbC, b, mk(m), 'color', col(m, :), 'markersize', 4);
end
set(gca, 'yscale', 'log'); ylim([1e-6 0.5]); xlim([0 8]);
xlabel('E_b/N_0 (dB)'); ylabel('Decoded bit error rate');
hu = plot(nan, nan, 'k--');
lg3 = legend([h hu], [lab, {'Uncoded BPSK'}], 'fontsize', 6);
set(gca, 'position', [0.13 0.17 0.50 0.76]);
set(lg3, 'units', 'normalized', 'position', [0.60 0.25 0.28 0.60], 'box', 'off');
save_fig(F, 'fig3_code_validation', 3.5, 2.35);

%% ECG experiments
cfg = {'pcm_none','pcm_ham','pcm_bch','pcm_convH','pcm_convS', ...
       'huff_none','huff_ham','huff_bch','huff_convH','huff_convS'};
lbl = {'Uncoded','Hamming (7,4)','BCH (15,7)','Conv., hard','Conv., soft'};
E = struct();
for k = 1:numel(cfg)
    fn = fullfile(R, ['ecg_' cfg{k} '.mat']);
    if exist(fn, 'file')
        S = load(fn);
        E.(cfg{k}).pass = agg(S, 'pass'); E.(cfg{k}).drop = agg(S, 'drop');
    end
end
if isempty(fieldnames(E)), return; end

%% Fig. 5 - beat sensitivity vs Eb/N0, PCM and Huffman side by side
figure('visible', 'off');
for s = 1:2
    axes('position', [0.07 + 0.36*(s-1), 0.19, 0.30, 0.70]); hold on; box on; grid on;
    hh = [];
    for k = 1:5
        nm = cfg{(s-1)*5 + k};
        if ~isfield(E, nm), continue; end
        A = E.(nm).pass;
        hh(end+1) = plot(A.EbN0, 100*A.Se, ['-' mk(k)], 'color', col(k, :), 'markersize', 3); %#ok<AGROW>
    end
    plot([0 14], 100*A.cleanSe*[1 1], 'k:');
    xlim([0 14]); ylim([0 100]);
    xlabel('E_b/N_0 (dB)');
    if s == 1, ylabel('Beat sensitivity (%)'); title('11-bit PCM');
    else, title('DPCM + Huffman'); side_legend(hh, lbl); end
end
save_fig(F, 'fig5_sens_vs_ebn0', 7.0, 2.6);

%% Fig. 6 - clinical cost versus received power (C/N0)
figure('visible', 'off');
ttl = {'Missed beats per patient-hour', 'False beats per patient-hour'};
fld = {'missPerH', 'falsePerH'};
for s = 1:2
    axes('position', [0.07 + 0.36*(s-1), 0.19, 0.30, 0.70]); hold on; box on; grid on;
    hh = [];
    for k = 1:10
        nm = cfg{k};
        if ~isfield(E, nm), continue; end
        A = E.(nm).pass;
        v = max(A.(fld{s}), 0.1);              % floor for log axis
        ls = '-'; if k > 5, ls = '--'; end
        hh(end+1) = semilogy(A.CN0, v, [ls mk(mod(k-1, 5)+1)], ...
            'color', col(mod(k-1, 5)+1, :), 'markersize', 3); %#ok<AGROW>
    end
    set(gca, 'yscale', 'log'); ylim([0.1 1e4]);
    xlabel('Received C/N_0 (dB-Hz)'); title(ttl{s});
    if s == 1, ylabel('Excess events per patient-hour'); end
    if s == 2
        k1 = plot(nan, nan, 'k-'); k2 = plot(nan, nan, 'k--');
        side_legend([hh(1:5) k1 k2], [lbl, {'PCM', 'DPCM + Huffman'}]);
    end
end
save_fig(F, 'fig6_cost_vs_cn0', 7.0, 2.25);

%% Fig. 7 - what the clinician is shown: pause alarms and heart rate
figure('visible', 'off');
pick = {'pcm_none', 'huff_none', 'huff_convS'};
pl = {'PCM, uncoded', 'Huffman, uncoded', 'Huffman + conv. (soft)'};
for s = 1:2
    axes('position', [0.08 + 0.37*(s-1), 0.19, 0.29, 0.70]); hold on; box on; grid on;
    hh = [];
    for k = 1:3
        if ~isfield(E, pick{k}), continue; end
        for p = 1:2
            if p == 1, A = E.(pick{k}).pass; ls = '-'; else, A = E.(pick{k}).drop; ls = '--'; end
            if s == 1, v = max(A.pauseFAperH, 0.01); else, v = max(100*A.hrBad, 0.1); end
            hh(end+1) = semilogy(A.EbN0, v, [ls mk(k)], 'color', col(k, :), 'markersize', 3); %#ok<AGROW>
        end
    end
    set(gca, 'yscale', 'log'); xlim([0 14]);
    xlabel('E_b/N_0 (dB)');
    if s == 1, ylabel('False pause alarms / patient-hour'); ylim([0.01 100]);
        title('False pause alarms');
    else, ylabel('Windows with HR error > 10 bpm (%)'); ylim([0.1 100]);
        title('Heart-rate display error');
        k1 = plot(nan, nan, 'k-'); k2 = plot(nan, nan, 'k--');
        side_legend([hh(1:2:end) k1 k2], [pl, {'show', 'blank'}]);
    end
end
save_fig(F, 'fig7_alarms_hr', 7.0, 2.25);

%% Fig. 8 - DSSS
fn = fullfile(R, 'exp4_dsss.mat');
if exist(fn, 'file')
    D = load(fn);
    figure('visible', 'off'); hold on; box on; grid on;
    h = zeros(1, numel(D.Ns));
    for a = 1:numel(D.Ns)
        semilogy(D.EbN0dB, D.thr(a, :), ':', 'color', col(a, :));
        b = D.ber(a, :); b(b == 0) = nan;
        h(a) = semilogy(D.EbN0dB, b, ['-' mk(a)], 'color', col(a, :), 'markersize', 3);
    end
    hc = semilogy(D.chipEb, max(D.berChip, eps), 'kx', 'markersize', 6);
    hg = plot(nan, nan, 'k:');
    set(gca, 'yscale', 'log'); ylim([1e-5 0.5]);
    xlabel('E_b/N_0 (dB)'); ylabel('Bit error rate');
    legend([h hc hg], [arrayfun(@(n) sprintf('N = %d', n), D.Ns, 'uniformoutput', false), ...
        {'N = 31, chip-level', 'Gaussian approx.'}], 'location', 'southwest', 'fontsize', 6);
    save_fig(F, 'fig8_dsss', 3.5, 2.7);
end

%% Fig. 9 - body-worn fading: BER check (left), clinical cost (right)
fn = fullfile(R, 'exp6_fading.mat');
if exist(fn, 'file')
    V = load(fn);
    figure('visible', 'off');
    axes('position', [0.07, 0.19, 0.30, 0.70]); hold on; box on; grid on;
    g = 10.^(V.EbU/10);
    hh = semilogy(V.EbU, V.thU, 'k-');
    hh(2) = semilogy(V.EbU, max(V.berU, eps), 'ko', 'markersize', 3);
    gf = 0:0.25:12;
    hh(3) = semilogy(gf, 0.5*erfc(sqrt(10.^(gf/10))), 'k:');
    for c = 1:size(V.berC, 1)
        b = V.berC(c, :); b(b == 0) = nan;
        hh(end+1) = semilogy(V.EbC, b, ['-' mk(c+1)], 'color', col(c, :), 'markersize', 3); %#ok<AGROW>
    end
    set(gca, 'yscale', 'log'); ylim([1e-6 0.5]); xlim([0 40]);
    xlabel('Average E_b/N_0 (dB)'); ylabel('Bit error rate'); title('Bit errors');
    labL = {'Uncoded, theory', 'Uncoded, sim.', ...
            'Conv., walking', 'Conv., no intl.', 'Conv., rest'};
    lgL = legend(hh([1 2 4:end]), labL);
    set(lgL, 'fontsize', 6, 'box', 'off', 'units', 'normalized', 'position', [0.80 0.55 0.19 0.34]);
    axes('position', [0.45, 0.19, 0.30, 0.70]); hold on; box on; grid on;
    pk = {'huff_convS', 'fad_huff_convS', 'fadNI_huff_convS', 'fadR_huff_convS', ...
          'pcm_none', 'fad_pcm_none'};
    ls = {'-o', '--o', '--s', '--d', '-^', '--^'};
    cc = [1 1 2 3 4 4];
    h2 = []; lab2 = {};
    labR = {'Best, AWGN', 'Best, walking', 'Best, no intl.', ...
            'Best, rest', 'PCM uncoded, AWGN', 'PCM uncoded, walk.'};
    for k = 1:numel(pk)
        f = fullfile(R, ['ecg_' pk{k} '.mat']);
        if ~exist(f, 'file'), continue; end
        A = agg(load(f), 'pass');
        h2(end+1) = semilogy(A.CN0, max(A.missPerH + A.falsePerH, 0.1), ls{k}, ...
            'color', col(cc(k), :), 'markersize', 3); %#ok<AGROW>
        lab2{end+1} = labR{k}; %#ok<AGROW>
    end
    set(gca, 'yscale', 'log'); ylim([0.1 1e4]);
    xlabel('Received C/N_0 (dB-Hz)'); ylabel('Excess missed + false beats / h');
    title('Clinical cost');
    lgR = legend(h2, lab2);
    set(lgR, 'fontsize', 6, 'box', 'off', 'units', 'normalized', 'position', [0.80 0.03 0.19 0.40]);
    save_fig(F, 'fig9_fading', 7.0, 2.75, 5.5);
end
end

function save_fig(F, name, w, h, fs)
if nargin < 5, fs = 6; end
set(gcf, 'paperunits', 'inches', 'papersize', [w h], 'paperposition', [0 0 w h]);
lg = findobj(gcf, 'tag', 'legend');
set(lg, 'fontsize', fs, 'box', 'off');

print(gcf, '-dpng', '-r600', fullfile(F, [name '.png']));
close(gcf);
end

function side_legend(h, lab)
%Legend in the free column to the right of the two panels.
lg = legend(h, lab);
set(lg, 'fontsize', 6, 'box', 'off', 'units', 'normalized', ...
        'position', [0.80 0.20 0.18 0.50]);
end
