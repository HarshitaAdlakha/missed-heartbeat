function fig_strips(root, rec, t0, EbPCM, EbConv)
%FIG_STRIPS  Fig. 4: ten seconds of one patient's ECG as the clinician
%would see it after four different links, with the cardiologist's beat
%labels (top ticks) and the detector's beats (circles).
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
if nargin < 2, rec = '233'; end
if nargin < 3, t0 = 600; end
if nargin < 4, EbPCM = 6; end
if nargin < 5, EbConv = 2; end
C = load(fullfile(root, 'data', 'mitdb_cache.mat'));
db = C.db; fs = C.fs; S = 360;
[ds1, ~] = splits();
H = train_huffman(db, ds1, S);
i = find(strcmp({db.rec}, rec));
x = double(db(i).x); P = floor(numel(x)/S); x = x(1:P*S);
X = reshape(x, S, [])';
sig = {x};
ttl = {'Original recording', ...
       sprintf('11-bit PCM, uncoded, E_b/N_0 = %g dB', EbPCM), ...
       sprintf('DPCM + Huffman, uncoded, E_b/N_0 = %g dB', EbPCM), ...
       sprintf('DPCM + Huffman + conv. K=7 (soft), E_b/N_0 = %g dB', EbConv)};
cfg = {'pcm','none',EbPCM; 'huff','none',EbPCM; 'huff','conv',EbConv};
for k = 1:3
    randn('state', 7); rand('state', 7); %#ok<RAND>
    [b, Lp] = src_encode(X, cfg{k,1}, H);
    [c, Lc, R] = chan_encode(b, Lp, cfg{k,2});
    y = modem_awgn(c, 'bpsk', R*10^(cfg{k,3}/10));
    u = chan_decode(y, Lc, Lp, cfg{k,2}, true);
    sig{k+1} = reshape(src_decode(u, Lp, S, cfg{k,1}, H)', [], 1);
end
ann = db(i).ann;
w = (t0*fs+1):((t0+10)*fs);
t = (w - 1)/fs - t0;
figure('visible', 'off');
set(0, 'defaultaxesfontsize', 7, 'defaulttextfontsize', 7);
for k = 1:4
    axes('position', [0.08, 0.80 - 0.225*(k-1), 0.89, 0.15]); hold on; box on;
    v = (sig{k}(w) - 1024)/200;                % millivolts
    plot(t, v, 'k', 'linewidth', 0.6);
    rp = pan_tompkins(sig{k}, fs);
    rp = rp(rp >= w(1) & rp <= w(end));
    plot((rp - 1)/fs - t0, (sig{k}(rp) - 1024)/200, 'o', ...
         'color', [0.85 0.325 0.098], 'markersize', 3);
    a = ann.samp >= w(1) & ann.samp <= w(end) & ann.code > 0 & ann.code < 14;
    isV = a & ismember(ann.code, [5 10]);
    yl = [-3 3]; ylim(yl);
    plot((ann.samp(a & ~isV) - 1)/fs - t0, yl(2)*0.9*ones(sum(a & ~isV), 1), 'v', ...
         'color', [0 0.447 0.741], 'markersize', 3, 'markerfacecolor', [0 0.447 0.741]);
    plot((ann.samp(isV) - 1)/fs - t0, yl(2)*0.9*ones(sum(isV), 1), 'v', ...
         'color', [0.85 0 0], 'markersize', 3, 'markerfacecolor', [0.85 0 0]);
    title(ttl{k}, 'fontsize', 7, 'fontweight', 'normal');
    ylabel('mV'); xlim([0 10]); set(gca, 'ytick', [-2 0 2]);
    fprintf('%s: %d samples differ in window\n', ttl{k}, sum(sig{k}(w) ~= x(w)));
    if k < 4, set(gca, 'xticklabel', []); else, xlabel('Time (s)'); end
end
w_ = 7.0; h_ = 5.0;
set(gcf, 'paperunits', 'inches', 'papersize', [w_ h_], 'paperposition', [0 0 w_ h_]);
print(gcf, '-dpng', '-r600', fullfile(root, 'figures', 'fig4_strips.png'));
close(gcf);
end
