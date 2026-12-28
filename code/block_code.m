function [G, H, n, k, synTab] = block_code(name)
%BLOCK_CODE  Systematic generator/parity-check matrices, codeword layout
%c = [parity | message].
%   'ham74'  : Hamming (7,4), d_min = 3, corrects 1 error
%   'bch157' : cyclic BCH (15,7), g(x) = x^8+x^7+x^6+x^4+1, d_min = 5,
%              corrects 2 errors
%   synTab   : coset-leader table indexed by syndrome value + 1
persistent cache
if isempty(cache), cache = struct(); end
if isfield(cache, name)
    s = cache.(name); G = s.G; H = s.H; n = s.n; k = s.k; synTab = s.synTab;
    return
end
switch name
    case 'ham74'
        n = 7; k = 4;
        Pm = [1 1 0; 0 1 1; 1 1 1; 1 0 1];        % from g(x) = 1 + x + x^3
        t = 1;
    case 'bch157'
        n = 15; k = 7;
        g = [1 0 0 0 1 0 1 1 1];                  % g0..g8 (ascending powers)
        Pm = zeros(k, n-k);
        for i = 0:k-1
            % remainder of x^(n-k+i) divided by g(x), ascending powers
            a = zeros(1, n); a(n-k+i+1) = 1;
            for j = n:-1:(n-k+1)
                if a(j), a(j-(n-k):j) = mod(a(j-(n-k):j) + g, 2); end
            end
            Pm(i+1, :) = a(1:n-k);
        end
        t = 2;
end
G = [Pm, eye(k)];
H = [eye(n-k), Pm'];
assert(all(all(mod(G*H', 2) == 0)));
% coset leaders for all error patterns of weight <= t
synTab = zeros(2^(n-k), n);
filled = false(2^(n-k), 1); filled(1) = true;
for w = 1:t
    E = nchoosek(1:n, w);
    for i = 1:size(E, 1)
        e = zeros(1, n); e(E(i, :)) = 1;
        s = mod(e*H', 2) * 2.^(n-k-1:-1:0)';
        assert(~filled(s+1), 'syndromes not unique: code cannot correct t');
        synTab(s+1, :) = e; filled(s+1) = true;
    end
end
cache.(name) = struct('G', G, 'H', H, 'n', n, 'k', k, 'synTab', synTab);
end
