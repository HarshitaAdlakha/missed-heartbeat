function run_ecg(tag, src, code, soft, scheme, EbN0dB, root)
%RUN_ECG  End-to-end experiment: 22 DS2 patients, every 1-s packet of
%every 30-min record sent through source coder -> channel coder ->
%modulator -> AWGN -> demodulator -> decoder -> source decoder, then
%judged by the Pan-Tompkins detector against cardiologist annotations.
%   tag    : name of the results file (results/ecg_<tag>.mat)
%   src    : 'pcm' | 'huff'
%   code   : 'none' | 'ham74' | 'bch157' | 'conv'
%   soft   : soft-decision Viterbi (only used with 'conv')
%   scheme : modulation and channel, see MODEM_AWGN ('bpsk' for AWGN,
%            'rayl:fd:intl' for Rayleigh fading, e.g. 'rayl:8.2:1')
%   EbN0dB : vector of Eb/N0 values (per information bit, dB)
%
%Two display policies are scored for each run:
%   'pass' - whatever the decoder produced is shown to the clinician
%   'drop' - packets that fail an (ideal) CRC are blanked and the trace
%            holds its last value, as many telemetry viewers do
if nargin < 7, root = fileparts(fileparts(mfilename('fullpath'))); end
S = 360;
C = load(fullfile(root, 'data', 'mitdb_cache.mat'));
db = C.db; fs = C.fs;
[ds1, ds2] = splits();
H = [];
if strcmp(src, 'huff'), H = train_huffman(db, ds1, S); end
fields = {'tp','fn','fp','tpV','fnV','tpS','fnS','hrBad','hrWin', ...
          'pauseFA','pauseTrue','pauseHit','hours','sse','sst'};
nR = numel(ds2); nE = numel(EbN0dB); nF = numel(fields);
Mpass = nan(nR, nE, nF); Mdrop = Mpass;
cnt = nan(nR, nE, 5);   % info bits, bit errors, packets, packet errors, coded bits
clean = cell(nR, 1);
seed = sum(double(tag)) * 1000;
t0 = tic;
ck = fullfile(root, 'results', ['partial_' tag '.mat']);
r0 = 1;
if exist(ck, 'file')          % resume after an interrupted run
    K = load(ck); Mpass = K.Mpass; Mdrop = K.Mdrop; cnt = K.cnt;
    clean = K.clean; r0 = K.r + 1;
    fprintf('[%s] resuming at record %d\n', tag, r0);
end
for r = r0:nR
    i = find(strcmp({db.rec}, ds2{r}));
    x = double(db(i).x);
    P = floor(numel(x)/S);
    X = reshape(x(1:P*S), S, [])';
    xs = x(1:P*S);
    rClean = pan_tompkins(xs, fs);
    clean{r} = clinical_metrics(rClean, db(i).ann, fs, numel(xs), xs, xs);
    [b, Lp] = src_encode(X, src, H);
    [c, Lc, R] = chan_encode(b, Lp, code);
    for e = 1:nE
        randn('state', seed + 100*r + e); rand('state', seed + 100*r + e); %#ok<RAND>
        if e > 2 && cnt(r, e-1, 2) == 0 && cnt(r, e-2, 2) == 0
            % two consecutive error-free points: the received ECG is
            % identical to the original from here on, reuse clean scores
            cnt(r, e, :) = [sum(Lp), 0, P, 0, sum(Lc)];
            Mpass(r, e, :) = Mpass(r, e-1, :); Mdrop(r, e, :) = Mdrop(r, e-1, :);
            continue
        end
        g = 10^(EbN0dB(e)/10);
        y = modem_awgn(c, scheme, R*g, Lc);
        u = chan_decode(y, Lc, Lp, code, soft);
        err = u ~= b;
        pe = accumarray(rep(Lp), err, [P 1]) > 0;
        cnt(r, e, :) = [sum(Lp), sum(err), P, sum(pe), sum(Lc)];
        if ~any(err)
            Mpass(r, e, :) = s2v(clean{r}, fields);
            Mdrop(r, e, :) = Mpass(r, e, :);
            continue
        end
        Xh = src_decode(u, Lp, S, src, H);
        xh = reshape(Xh', [], 1);
        m = clinical_metrics(pan_tompkins(xh, fs), db(i).ann, fs, numel(xs), xs, xh);
        Mpass(r, e, :) = s2v(m, fields);
        Xd = Xh;                                  % drop policy
        bad = find(pe);
        for k = bad'
            if k == 1, Xd(k, :) = 1024; else, Xd(k, :) = Xd(k-1, end); end
        end
        xd = reshape(Xd', [], 1);
        m = clinical_metrics(pan_tompkins(xd, fs), db(i).ann, fs, numel(xs), xs, xd);
        Mdrop(r, e, :) = s2v(m, fields);
    end
    fprintf('[%s] %s done (%d/%d) %.0fs\n', tag, ds2{r}, r, nR, toc(t0));
    save(ck, 'Mpass', 'Mdrop', 'cnt', 'clean', 'r');
end
cleanM = zeros(nR, nF);
for r = 1:nR, cleanM(r, :) = s2v(clean{r}, fields); end
info = struct('tag', tag, 'src', src, 'code', code, 'soft', soft, ...
              'scheme', scheme, 'R', R, 'recs', {ds2});
save(fullfile(root, 'results', ['ecg_' tag '.mat']), 'info', 'EbN0dB', ...
     'fields', 'Mpass', 'Mdrop', 'cnt', 'cleanM');
if exist(ck, 'file'), delete(ck); end
end

function v = s2v(m, f)
v = zeros(1, 1, numel(f));
for k = 1:numel(f), v(k) = m.(f{k}); end
end
