function build_cache(root)
%BUILD_CACHE  Read all MIT-BIH records once and store the MLII lead and the
%annotations in data/mitdb_cache.mat for fast repeated experiments.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
dbdir = fullfile(root, 'data', 'mitdb');
recs = strsplit(strtrim(fileread(fullfile(dbdir, 'RECORDS'))));
db = struct('rec', {}, 'x', {}, 'ann', {});
for k = 1:numel(recs)
    try
        [x, fs, ann] = read_mitdb(recs{k}, dbdir, 'MLII');
    catch err
        fprintf('skip %s (%s)\n', recs{k}, err.message);
        continue
    end
    db(end+1).rec = recs{k}; %#ok<AGROW>
    db(end).x = int16(x);
    db(end).ann = ann;
end
save('-v7', fullfile(root, 'data', 'mitdb_cache.mat'), 'db', 'fs');
fprintf('cached %d records\n', numel(db));
end
