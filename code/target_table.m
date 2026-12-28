function T = target_table(root, cfg, outname)
%TARGET_TABLE  Lowest C/N0 on the grid from which every higher operating
%point meets the clinical target: at most 10 excess missed beats and 10
%excess false beats per patient-hour, and HR error >10 bpm in at most 1%
%of 10-s windows. Writes results/target_table.txt (AWGN designs by
%default). For the fading runs:
%  target_table([], strcat('fad_', cfg), 'target_table_fading.txt')
if nargin < 1 || isempty(root), root = fileparts(fileparts(mfilename('fullpath'))); end
if nargin < 3, outname = 'target_table.txt'; end
if nargin < 2 || isempty(cfg), cfg = {'pcm_none','pcm_ham','pcm_bch','pcm_convH','pcm_convS', ...
       'huff_none','huff_ham','huff_bch','huff_convH','huff_convS'}; end
fid = fopen(fullfile(root, 'results', outname), 'w');
T = nan(numel(cfg), 6);
for k = 1:numel(cfg)
    f = fullfile(root, 'results', ['ecg_' cfg{k} '.mat']);
    if ~exist(f, 'file'), fprintf(fid, '%-17s  (not run yet)\n', cfg{k}); continue, end
    S = load(f);
    for p = 1:2
        pol = {'pass', 'drop'}; A = agg(S, pol{p});
        ok = A.missPerH <= 10 & A.falsePerH <= 10 & A.hrBad <= 0.01;
        j = find(~ok, 1, 'last') + 1; if isempty(j), j = 1; end
        if j <= numel(ok)
            T(k, 2*p-1) = A.EbN0(j); T(k, 2*p) = A.CN0(j);
        end
    end
    T(k, 5) = A.infoRate; T(k, 6) = A.codedRate;
    fprintf(fid, '%-17s  show: Eb/N0 %5.1f dB  C/N0 %5.1f dB-Hz | blank: Eb/N0 %5.1f  C/N0 %5.1f | info %6.0f b/s coded %6.0f b/s\n', ...
        cfg{k}, T(k, :));
end
fclose(fid);
type(fullfile(root, 'results', outname));
end
