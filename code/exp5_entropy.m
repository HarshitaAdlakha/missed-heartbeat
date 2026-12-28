function exp5_entropy(root)
%EXP5_ENTROPY  Information-theoretic view of the ECG source (Haykin Ch. 5):
%zeroth-order entropy of raw samples and of first differences, the
%average length of the DS1-trained Huffman code on each DS2 patient, the
%escape rate, and the resulting bit rate.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
C = load(fullfile(root, 'data', 'mitdb_cache.mat'));
db = C.db; S = 360;
[ds1, ds2] = splits();
H = train_huffman(db, ds1, S);
n = numel(ds2);
Hx = zeros(n, 1); Hd = Hx; Lavg = Hx; esc = Hx; rate = Hx;
for r = 1:n
    i = find(strcmp({db.rec}, ds2{r}));
    x = double(db(i).x); P = floor(numel(x)/S);
    X = reshape(x(1:P*S), S, [])';
    Hx(r) = ent(X(:));
    D = diff(X, 1, 2);
    Hd(r) = ent(D(:));
    [~, Lp] = src_encode(X, 'huff', H);
    rate(r) = mean(Lp);                          % bits per second
    Lavg(r) = (sum(Lp) - 11*P)/numel(D);         % bits per difference
    esc(r) = mean(H.map(D(:) + 2048) == H.esc);
end
T = table_struct(ds2, Hx, Hd, Lavg, esc, rate);
fprintf('mean H(x)=%.2f H(d)=%.2f Lavg=%.2f esc=%.2e rate=%.0f b/s (PCM 3960)\n', ...
        mean(Hx), mean(Hd), mean(Lavg), mean(esc), mean(rate));
huffInfo = struct('nsym', numel(H.sym), 'maxLen', max(H.len), ...
                  'avgLenTrain', H.avgLen, 'kraft', H.kraft);
save(fullfile(root, 'results', 'exp5_entropy.mat'), 'T', 'huffInfo');
end

function h = ent(v)
p = accumarray(v(:) - min(v(:)) + 1, 1);
p = p(p > 0) / numel(v);
h = -sum(p .* log2(p));
end

function T = table_struct(recs, Hx, Hd, Lavg, esc, rate)
T = struct('rec', {recs}, 'Hx', Hx, 'Hd', Hd, 'Lavg', Lavg, ...
           'esc', esc, 'rate', rate);
end
