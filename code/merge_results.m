function merge_results(root)
%MERGE_RESULTS  Join results/ecg_<cfg>__<k>.mat chunks into ecg_<cfg>.mat
%(the experiment grid was split across parallel Octave workers).
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
R = fullfile(root, 'results');
d = dir(fullfile(R, 'ecg_*__*.mat'));
names = unique(regexprep({d.name}, '__\d+\.mat$', ''));
for k = 1:numel(names)
    p = dir(fullfile(R, [names{k} '__*.mat']));
    [~, o] = sort({p.name}); p = p(o);
    for j = 1:numel(p)
        S = load(fullfile(R, p(j).name));
        if j == 1, T = S; continue; end
        T.EbN0dB = [T.EbN0dB, S.EbN0dB];
        T.Mpass = cat(2, T.Mpass, S.Mpass); T.Mdrop = cat(2, T.Mdrop, S.Mdrop);
        T.cnt = cat(2, T.cnt, S.cnt);
    end
    T.info.tag = names{k}(5:end);
    save(fullfile(R, [names{k} '.mat']), '-struct', 'T');
    fprintf('merged %s (%d points)\n', names{k}, numel(T.EbN0dB));
end
end
