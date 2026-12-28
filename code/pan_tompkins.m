function r = pan_tompkins(x, fs)
%PAN_TOMPKINS  QRS detector after Pan and Tompkins (IEEE TBME, 1985).
%   r = pan_tompkins(x, fs) returns R-peak sample indices (column vector).
%   Implemented from scratch with base MATLAB/Octave functions only:
%   5-15 Hz linear-phase band-pass, five-point derivative, squaring,
%   150 ms moving-window integration, dual adaptive thresholds,
%   search-back for missed beats and T-wave discrimination.

x = double(x(:));
x = x - median(x);
N = numel(x);

% ---- 1. band-pass 5-15 Hz (windowed-sinc FIR, zero phase via 'same') ----
L  = 2*round(0.125*fs) + 1;                 % odd length, ~250 ms
n  = (-(L-1)/2:(L-1)/2)';
f1 = 5/fs; f2 = 15/fs;
h  = 2*f2*sincx(2*f2*n) - 2*f1*sincx(2*f1*n);
h  = h .* (0.54 - 0.46*cos(2*pi*(0:L-1)'/(L-1)));
xf = conv(x, h, 'same');

% ---- 2-4. derivative, squaring, moving-window integration ---------------
d   = conv(xf, [-1; -2; 0; 2; 1]*(fs/8), 'same');
W   = round(0.150*fs);
mwi = conv(d.^2, ones(W,1)/W, 'same');

% ---- candidate peaks: local maxima at least 200 ms apart ---------------
half = round(0.2*fs);
dm = diff(mwi);
cand = find([false; dm(1:end-1) > 0 & dm(2:end) <= 0; false] & mwi > 0);
% keep only the larger of any two peaks closer than 200 ms
while numel(cand) > 1
    close = find(diff(cand) <= half);
    if isempty(close), break; end
    drop = close + (mwi(cand(close+1)) <= mwi(cand(close)));
    cand(unique(drop)) = [];
end
if isempty(cand), r = zeros(0,1); return; end
cval = mwi(cand);

% slope of the QRS candidate (used for T-wave discrimination)
cslope = zeros(size(cand));
for k = 1:numel(cand)
    a = max(1, cand(k) - W); b = min(N, cand(k));
    cslope(k) = max(abs(d(a:b)));
end

% ---- 5. adaptive thresholds with search-back ----------------------------
init = mwi(1:min(N, 2*fs));
SPKI = 0.25*max(init); NPKI = 0.5*mean(init);
THR1 = NPKI + 0.25*(SPKI - NPKI);
isBeat = false(size(cand));
lastK = 0; RR = []; RRavg = fs;           % start with 60 bpm guess
refr = round(0.2*fs); twin = round(0.36*fs);

for k = 1:numel(cand)
    p = cand(k); v = cval(k);

    % search-back when no beat has been found for 1.66 x RRavg
    if lastK > 0 && (p - cand(lastK)) > 1.66*RRavg
        THR2 = 0.5*THR1;
        idx = (lastK+1):(k-1);
        idx = idx(~isBeat(idx) & cval(idx) > THR2 & ...
                  (cand(idx) - cand(lastK)) > refr);
        if ~isempty(idx)
            [~, j] = max(cval(idx)); j = idx(j);
            isBeat(j) = true;
            SPKI = 0.25*cval(j) + 0.75*SPKI;
            RR = [RR, cand(j) - cand(lastK)]; RR = RR(max(1,end-7):end); %#ok<AGROW>
            RRavg = sum(RR)/numel(RR); lastK = j;
            THR1 = NPKI + 0.25*(SPKI - NPKI);
        end
    end

    if v > THR1
        isT = false;
        if lastK > 0
            gap = p - cand(lastK);
            if gap < refr
                isT = true;
            elseif gap < twin && cslope(k) < 0.5*cslope(lastK)
                isT = true;
            end
        end
        if isT
            NPKI = 0.125*v + 0.875*NPKI;
        else
            isBeat(k) = true;
            SPKI = 0.125*v + 0.875*SPKI;
            if lastK > 0
                RR = [RR, p - cand(lastK)]; RR = RR(max(1,end-7):end); %#ok<AGROW>
                RRavg = sum(RR)/numel(RR);
            end
            lastK = k;
        end
    else
        NPKI = 0.125*v + 0.875*NPKI;
    end
    THR1 = NPKI + 0.25*(SPKI - NPKI);
end

% ---- 6. locate the R peak in the band-passed signal --------------------
q = cand(isBeat);
r = zeros(size(q));
s = round(0.1*fs);
for k = 1:numel(q)
    a = max(1, q(k) - s); b = min(N, q(k) + s);
    [~, j] = max(abs(xf(a:b)));
    r(k) = a + j - 1;
end
r = unique(r);
end

function y = sincx(x)
y = ones(size(x));
nz = x ~= 0;
y(nz) = sin(pi*x(nz)) ./ (pi*x(nz));
end
