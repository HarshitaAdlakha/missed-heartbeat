function appendix_tables(root)
%APPENDIX_TABLES  Write every numeric result as LaTeX tables for the
%appendix (results/appendix_tables.tex), straight from results/*.mat.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
R = fullfile(root, 'results');
fid = fopen(fullfile(R, 'appendix_tables.tex'), 'w');
c = onCleanup(@() fclose(fid));
w = @(varargin) fprintf(fid, varargin{:});
bs = char(92);                                  % backslash

% ---------------------------------------------------------- B.1 modulation
V = load(fullfile(R, 'exp1_validation.mat'));
names = {'BPSK', 'QPSK', '16-QAM', 'BFSK coh.', 'BFSK noncoh.', 'DBPSK'};
w('%ssection{Validation of the modulation schemes}%slabel{app:mod}\n', bs, bs);
w('Simulated BER in the vector channel (S) and closed-form value (T) for each scheme.\n\n');
w('%sbegin{center}%sfootnotesize%ssetlength{%stabcolsep}{3pt}\n', bs, bs, bs, bs);
w('%sbegin{tabular}{r*{12}{l}}%stoprule\n', bs, bs);
w('$E_b/N_0$');
for k = 1:6, w(' & %s & ', names{k}); end
w('%s%s\n', bs, bs);
w('(dB)'); for k = 1:6, w(' & S & T'); end
w('%s%s%smidrule\n', bs, bs, bs);
for i = 1:numel(V.EbN0dB)
    w('%d', V.EbN0dB(i));
    for k = 1:6, w(' & %s & %s', sci(V.berMod(k, i)), sci(V.th(k, i))); end
    w('%s%s\n', bs, bs);
end
w('%sbottomrule%send{tabular}%send{center}\n\n', bs, bs, bs);
w('Passband BPSK with a Hilbert-transform receiver (16 carrier cycles per bit):\n\n');
w('%sbegin{center}%sfootnotesize%sbegin{tabular}{rll}%stoprule\n', bs, bs, bs, bs);
w('$E_b/N_0$ (dB) & Simulated & $Q(%ssqrt{2E_b/N_0})$%s%s%smidrule\n', bs, bs, bs, bs);
for i = 1:numel(V.pbEb)
    w('%d & %s & %s%s%s\n', V.pbEb(i), sci(V.berPB(i)), sci(0.5*erfc(sqrt(10^(V.pbEb(i)/10)))), bs, bs);
end
w('%sbottomrule%send{tabular}%send{center}\n\n', bs, bs, bs);

% ---------------------------------------------------------- B.2 codes
w('%ssection{Validation of the channel codes}%slabel{app:codes}\n', bs, bs);
w(['Decoded BER on BPSK. Block codes: simulation and the approximation of ' ...
   'Section~III of the paper; convolutional code: hard and soft decisions, and the union bound ' ...
   '(soft). A dash marks a point where no error was observed.\n\n']);
w('%sbegin{center}%sfootnotesize%sbegin{tabular}{rlllllll}%stoprule\n', bs, bs, bs, bs);
w(['$E_b/N_0$ & Hamming & Hamming & BCH & BCH & Conv. hard & Conv. soft & Union bound' ...
   '%s%s\n(dB) & sim. & approx. & sim. & approx. & sim. & sim. & (soft)%s%s%smidrule\n'], bs, bs, bs, bs, bs);
for i = 1:numel(V.EbC)
    w('%.1f & %s & %s & %s & %s & %s & %s & %s%s%s\n', V.EbC(i), sci(V.berCode(1, i)), sci(V.thC(1, i)), ...
      sci(V.berCode(2, i)), sci(V.thC(2, i)), sci(V.berCode(3, i)), sci(V.berCode(4, i)), ...
      sci(min(V.thC(4, i), 0.5)), bs, bs);
end
w('%sbottomrule%send{tabular}%send{center}\n\n', bs, bs, bs);

% ---------------------------------------------------------- B.3 entropy
E = load(fullfile(R, 'exp5_entropy.mat')); T = E.T;
w('%ssection{Source statistics per test patient}%slabel{app:entropy}\n', bs, bs);
w(['Zeroth-order entropy of samples $H(x)$ and of first differences $H(d)$, ' ...
   'average Huffman codeword length, share of escaped differences and the ' ...
   'resulting bit rate, for each DS2 record.\n\n']);
w('%sbegin{center}%sfootnotesize%sbegin{tabular}{lrrrrr}%stoprule\n', bs, bs, bs, bs);
w(['Record & $H(x)$ (bits) & $H(d)$ (bits) & Huffman length (bits) & Escapes (%s%%) & ' ...
   'Rate (bit/s)%s%s%smidrule\n'], bs, bs, bs, bs);
for r = 1:numel(T.rec)
    w('%s & %.2f & %.2f & %.2f & %.3f & %.0f%s%s\n', num2str(T.rec{r}), T.Hx(r), T.Hd(r), ...
      T.Lavg(r), 100*T.esc(r), T.rate(r), bs, bs);
end
w('%smidrule Mean & %.2f & %.2f & %.2f & %.3f & %.0f%s%s\n', bs, mean(T.Hx), mean(T.Hd), ...
  mean(T.Lavg), 100*mean(T.esc), mean(T.rate), bs, bs);
w('%sbottomrule%send{tabular}%send{center}\n\n', bs, bs, bs);

% ---------------------------------------------------------- B.4 ECG designs
cfg = {'pcm_none', 'PCM, uncoded'; 'pcm_ham', 'PCM + Hamming (7,4)'; 'pcm_bch', 'PCM + BCH (15,7)';
       'pcm_convH', 'PCM + convolutional, hard'; 'pcm_convS', 'PCM + convolutional, soft';
       'huff_none', 'Huffman, uncoded'; 'huff_ham', 'Huffman + Hamming (7,4)';
       'huff_bch', 'Huffman + BCH (15,7)'; 'huff_convH', 'Huffman + convolutional, hard';
       'huff_convS', 'Huffman + convolutional, soft'};
fc = cfg; fc(:, 1) = strcat('fad_', fc(:, 1)); fc(:, 2) = strcat(fc(:, 2), ', fading (walking)');
cfg = [cfg; fc; {'fadNI_huff_convS', 'Huffman + convolutional, soft, fading, no interleaver';
       'fadR_huff_convS', 'Huffman + convolutional, soft, fading (rest)';
       'fadR_pcm_none', 'PCM, uncoded, fading (rest)'}];
w('%ssection{End-to-end results for every design}%slabel{app:ecg}\n', bs, bs);
w(['Pooled over the 22 DS2 patients (9.2 scored hours). Se, +P: beat sensitivity and ' ...
   'positive predictivity; Se$_V$: sensitivity on ventricular beats; Miss, False: ' ...
   'excess missed and false beats per patient-hour; Pause: excess false pause alarms ' ...
   'per patient-hour; HR: share of 10-s windows with heart-rate error above 10 beats/min. ' ...
   'Points above the last row listed are error-free and equal the clean signal.\n\n']);
for k = 1:size(cfg, 1)
    S = load(fullfile(R, ['ecg_' cfg{k, 1} '.mat']));
    A = agg(S, 'pass'); B = agg(S, 'drop');
    w('%ssubsection{%s}\n', bs, cfg{k, 2});
    w('Information rate %.0f bit/s, coded rate %.0f bit/s. Clean signal: Se %.2f%%, +P %.2f%%.\n\n', ...
      A.infoRate, A.codedRate, 100*A.cleanSe, 100*A.cleanPPV);
    w('%sbegin{center}%sfootnotesize%ssetlength{%stabcolsep}{2.5pt}\n', bs, bs, bs, bs);
    w('%sbegin{tabular}{rrll|rrrrrrrr|rrrr}%stoprule\n', bs, bs);
    w([' & & & & %smulticolumn{8}{c|}{Corrupted packets shown} & %smulticolumn{4}{c}{Blanked}%s%s\n' ...
       '$E_b/N_0$ & $C/N_0$ & BER & PER & Se & +P & Se$_V$ & Miss & False & Pause & HR & PRD ' ...
       '& Se & Miss & Pause & HR%s%s\n(dB) & (dB-Hz) & & (%s%%) & (%s%%) & (%s%%) & (%s%%) & /h & /h & /h ' ...
       '& (%s%%) & (%s%%) & (%s%%) & /h & /h & (%s%%)%s%s%smidrule\n'], bs, bs, bs, bs, bs, bs, ...
       bs, bs, bs, bs, bs, bs, bs, bs, bs, bs, bs);
    for i = 1:numel(A.EbN0)
        w(['%.1f & %.1f & %s & %.1f & %.2f & %.2f & %.2f & %.1f & %.1f & %.2f & %.2f & %.1f & ' ...
           '%.2f & %.1f & %.2f & %.2f%s%s\n'], A.EbN0(i), A.CN0(i), sci(A.BER(i)), 100*A.PER(i), ...
          100*A.Se(i), 100*nz(A.PPV(i)), 100*A.SeV(i), A.missPerH(i), A.falsePerH(i), A.pauseFAperH(i), ...
          100*A.hrBad(i), A.PRD(i), 100*B.Se(i), B.missPerH(i), B.pauseFAperH(i), 100*B.hrBad(i), bs, bs);
    end
    w('%sbottomrule%send{tabular}%send{center}\n\n', bs, bs, bs);
end

% ---------------------------------------------------------- B.5 target table
w('%ssection{Clinical target summary}%slabel{app:target}\n', bs, bs);
w('Output of %stexttt{target%s_table} (Table~I of the paper):\n', bs, bs);
w('%sbegin{verbatim}\n%s%send{verbatim}\n\n', bs, fileread(fullfile(R, 'target_table.txt')), bs);
w('Fading channel:\n%sbegin{verbatim}\n%s%send{verbatim}\n\n', bs, fileread(fullfile(R, 'target_table_fading.txt')), bs);

% ---------------------------------------------------------- B.6 DSSS
D = load(fullfile(R, 'exp4_dsss.mat'));
w('%ssection{Spread spectrum against a narrowband jammer}%slabel{app:dsss}\n', bs, bs);
w('Uncoded DSSS--BPSK, JSR = %d dB. Simulated BER (S) and Gaussian approximation (G).\n\n', D.JSRdB);
w('%sbegin{center}%sfootnotesize%sbegin{tabular}{r*{8}{l}}%stoprule\n', bs, bs, bs, bs);
w('$E_b/N_0$'); for a = 1:numel(D.Ns), w(' & %smulticolumn{2}{c}{$N=%d$}', bs, D.Ns(a)); end
w('%s%s\n(dB)', bs, bs); for a = 1:numel(D.Ns), w(' & S & G'); end
w('%s%s%smidrule\n', bs, bs, bs);
for i = 1:numel(D.EbN0dB)
    w('%d', D.EbN0dB(i));
    for a = 1:numel(D.Ns), w(' & %s & %s', sci(D.ber(a, i)), sci(D.thr(a, i))); end
    w('%s%s\n', bs, bs);
end
w('%sbottomrule%send{tabular}%send{center}\n\n', bs, bs, bs);
w('Chip-level check for $N=31$: ');
for i = 1:numel(D.chipEb), w('%d~dB: %s; ', D.chipEb(i), sci(D.berChip(i))); end
w('\n\n');
end

function s = sci(x)
if ~isfinite(x) || x <= 0, s = '--'; return, end
e = floor(log10(x)); m = x/10^e;
if e >= -1, s = sprintf('%.3f', x); else, s = sprintf('$%.1f{%s}10^{%d}$', m, '\times', e); end
end

function y = nz(x)
y = x; if ~isfinite(y), y = 0; end
end
