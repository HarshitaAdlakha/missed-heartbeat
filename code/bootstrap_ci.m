function bootstrap_ci(root, B)
%BOOTSTRAP_CI  Patient-level bootstrap of the clinical-target thresholds.
%The 22 DS2 records are resampled with replacement B times (default 2000);
%the same resample is used for every design, so differences between designs
%are paired. For each resample the pooled metrics are recomputed exactly as
%in agg.m and the lowest C/N0 meeting the target is found as in
%target_table.m. Writes results/bootstrap_ci.mat and results/bootstrap_ci.txt.
if nargin < 1 || isempty(root), root = fileparts(fileparts(mfilename('fullpath'))); end
if nargin < 2, B = 2000; end
R = fullfile(root, 'results');
base = {'pcm_none','pcm_ham','pcm_bch','pcm_convH','pcm_convS', ...
        'huff_none','huff_ham','huff_bch','huff_convH','huff_convS'};
cfg = [base, strcat('fad_', base), {'fadNI_huff_convS', 'fadR_huff_convS', 'fadR_pcm_none'}];
rand('seed', 20261229); randn('seed', 20261229);           %#ok<RAND>
nrec = 22;
IDX = [(1:nrec)', ceil(nrec*rand(nrec, B))];                % column 1 = original sample
K = numel(cfg);
T = nan(K, 2, B + 1);                                       % design x policy x resample
S0 = load(fullfile(R, 'ecg_huff_convS.mat'));
hr0 = sum(S0.cleanM(:, strcmp(S0.fields, 'hrBad'))) / sum(S0.cleanM(:, strcmp(S0.fields, 'hrWin')));
for k = 1:K
    S = load(fullfile(R, ['ecg_' cfg{k} '.mat']));
    pol = {S.Mpass, S.Mdrop};
    cn = S.cnt;                                             % rec x points x 5
    for b = 1:B + 1
        ix = IDX(:, b);
        c = squeeze(sum(cn(ix, :, :), 1));
        if size(c, 2) ~= 5, c = c'; end
        CN0 = S.EbN0dB(:)' + 10*log10(S.info.R * c(1, 5) / c(1, 3));
        cl = sum(S.cleanM(ix, :), 1);
        for p = 1:2
            M = squeeze(sum(pol{p}(ix, :, :), 1));          % points x fields
            fld = @(n) M(:, strcmp(S.fields, n))';
            cf = @(n) cl(strcmp(S.fields, n));
            h = fld('hours');
            miss = (fld('fn') - cf('fn')) ./ h;
            fals = (fld('fp') - cf('fp')) ./ h;
            hr = fld('hrBad') ./ fld('hrWin');
            % heart-rate criterion as excess over this resample's clean signal:
            % <= 1% overall on the full sample, where the clean detector is
            % wrong in hr0 = 0.73% of windows
            ok = miss <= 10 & fals <= 10 & hr - cf('hrBad')/cf('hrWin') <= 0.01 - hr0;
            j = find(~ok, 1, 'last') + 1; if isempty(j), j = 1; end
            if j <= numel(ok), T(k, p, b) = CN0(j); else, T(k, p, b) = Inf; end
        end
    end
    fprintf('%s done\n', cfg{k});
end

% six-dB comparison of the two uncoded AWGN links (Section V-C)
E = zeros(B + 1, 6);
for s = 1:2
    S = load(fullfile(R, ['ecg_' base{1 + 5*(s-1)} '.mat']));
    i6 = find(abs(S.EbN0dB - 6) < 1e-9);
    for b = 1:B + 1
        ix = IDX(:, b);
        M = squeeze(sum(S.Mpass(ix, i6, :), 1))';
        cl = sum(S.cleanM(ix, :), 1);
        g = @(n) M(strcmp(S.fields, n)); cg = @(n) cl(strcmp(S.fields, n));
        E(b, 3*(s-1) + 1) = (g('fn') - cg('fn')) / g('hours');
        E(b, 3*(s-1) + 2) = (g('fp') - cg('fp')) / g('hours');
        E(b, 3*(s-1) + 3) = g('hrBad') / g('hrWin');
    end
end
save(fullfile(R, 'bootstrap_ci.mat'), 'cfg', 'T', 'E', 'B', 'IDX');

q = @(x) [x(1), prctile_(x(2:end), 2.5), prctile_(x(2:end), 97.5)];
fid = fopen(fullfile(R, 'bootstrap_ci.txt'), 'w');
fprintf(fid, 'Patient bootstrap, B = %d resamples of the 22 DS2 records (paired across designs)\n', B);
fprintf(fid, 'Threshold C/N0 (dB-Hz): estimate [2.5%%, 97.5%%]; Inf = not met on the grid\n');
for k = 1:K
    a = q(squeeze(T(k, 1, :))); d = q(squeeze(T(k, 2, :)));
    fprintf(fid, '%-17s show %5.1f [%5.1f, %5.1f]   blank %5.1f [%5.1f, %5.1f]\n', cfg{k}, a, d);
end
gap = @(a, b) q(squeeze(T(a, 1, :) - T(b, 1, :)));
fprintf(fid, '\nPaired gaps (show), dB:\n');
fprintf(fid, 'AWGN   pcm_none - huff_convS       %5.1f [%5.1f, %5.1f]\n', gap(1, 10));
fprintf(fid, 'fading pcm_none - huff_convS       %5.1f [%5.1f, %5.1f]\n', gap(11, 20));
fprintf(fid, 'fading NI - interleaved huff_convS %5.1f [%5.1f, %5.1f]\n', gap(21, 20));
fprintf(fid, 'rest - walking huff_convS          %5.1f [%5.1f, %5.1f]\n', gap(22, 20));
fprintf(fid, 'fading - AWGN huff_convS           %5.1f [%5.1f, %5.1f]\n', gap(20, 10));
fprintf(fid, 'AWGN pcm_none - huff_none          %5.1f [%5.1f, %5.1f]\n', gap(1, 6));
fprintf(fid, '\nUncoded links at 6 dB (show): estimate [2.5%%, 97.5%%]\n');
nm = {'PCM missed/h', 'PCM false/h', 'PCM HR>10bpm', 'Huff missed/h', 'Huff false/h', 'Huff HR>10bpm'};
for i = 1:6, fprintf(fid, '%-14s %8.3f [%8.3f, %8.3f]\n', nm{i}, q(E(:, i))); end
fprintf(fid, '%-14s %8.2f [%8.2f, %8.2f]\n', 'false ratio', q(E(:, 2) ./ E(:, 5)));
fclose(fid);
type(fullfile(R, 'bootstrap_ci.txt'));
end

function v = prctile_(x, p)
%Percentile with linear interpolation (no toolbox); Inf is kept as Inf.
x = sort(x(:)); n = numel(x);
r = 1 + (n - 1)*p/100; lo = floor(r); hi = ceil(r);
if isinf(x(lo)) || isinf(x(hi)), v = Inf; return; end
v = x(lo) + (r - lo)*(x(hi) - x(lo));
end
