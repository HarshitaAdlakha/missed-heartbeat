function H = train_huffman(db, ds1, S)
%TRAIN_HUFFMAN  Build the Huffman table from DS1 patients only, so that
%the test patients (DS2) never influence the source code.
d = [];
for k = 1:numel(ds1)
    i = find(strcmp({db.rec}, ds1{k}));
    x = double(db(i).x);
    P = floor(numel(x)/S);
    X = reshape(x(1:P*S), S, [])';
    d = [d; reshape(diff(X, 1, 2), [], 1)]; %#ok<AGROW>
end
H = huff_build(d, 16);
end
