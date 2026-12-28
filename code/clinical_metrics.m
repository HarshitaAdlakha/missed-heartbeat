function m = clinical_metrics(det, ann, fs, N, x, xhat)
%CLINICAL_METRICS  Compare detected beats with reference annotations using
%the ANSI/AAMI EC57 conventions (150 ms match window, first 5 min excluded)
%and add clinician-facing measures.
%   det  : detected R-peak indices
%   ann  : reference annotation struct (.samp, .code)
%   N    : record length in samples
%   x, xhat : original and received signals (for PRD); optional
%
%   Output fields (counts, so that records can be pooled):
%   tp, fn, fp        all beats
%   tpV, fnV          ventricular ectopic beats (AAMI class V)
%   tpS, fnS          supraventricular ectopic beats (AAMI class S)
%   hrBad, hrWin      10-s windows where displayed heart rate is off by
%                     more than 10 bpm, and number of windows
%   pauseFA           detected pauses (RR >= 3 s) with no true pause
%   pauseTrue, pauseHit   reference pauses and how many were shown
%   hours             scored duration in hours
%   sse, sst          squared error and signal energy (for pooled PRD)

beatCodes = [1 2 3 4 5 6 7 8 9 10 11 12 13 25 34 35 38 41];
Vcodes = [5 10 41];
Scodes = [4 7 8 9 35];

start = 5*60*fs + 1;
tol = round(0.150*fs);

isB = ismember(ann.code, beatCodes);
ref = ann.samp(isB); rc = ann.code(isB);
det = sort(det(:));

% ---- one-to-one matching: mutual nearest neighbours within 150 ms -------
matched = false(size(ref));
if ~isempty(det) && ~isempty(ref)
    nd = nearest_idx(det, ref);          % nearest detection for each ref
    nr = nearest_idx(ref, det);          % nearest ref for each detection
    ok = abs(det(nd) - ref) <= tol & nr(nd) == (1:numel(ref))';
    matched = ok;
    detMatched = false(size(det)); detMatched(nd(ok)) = true;
else
    detMatched = false(size(det));
end

inR = ref >= start; inD = det >= start;
m.tp  = sum(matched & inR);
m.fn  = sum(~matched & inR);
m.fp  = sum(~detMatched & inD);
isV = ismember(rc, Vcodes); isS = ismember(rc, Scodes);
m.tpV = sum(matched & inR & isV);  m.fnV = sum(~matched & inR & isV);
m.tpS = sum(matched & inR & isS);  m.fnS = sum(~matched & inR & isS);

% ---- heart-rate display error in 10-s windows ---------------------------
edges = start:10*fs:(N+1);
if numel(edges) > 1
    cr = histc(ref, edges); cd = histc(det, edges);
    cr = cr(1:end-1); cd = cd(1:end-1);
    m.hrBad = sum(abs(6*cr(:) - 6*cd(:)) > 10);
    m.hrWin = numel(cr);
else
    m.hrBad = 0; m.hrWin = 0;
end

% ---- pauses (no beat for >= 3 s) ----------------------------------------
pthr = 3*fs;
[rs, re] = pauses(ref, pthr, start);
[ds, de] = pauses(det, pthr, start);
m.pauseTrue = numel(rs);
hit = false(size(rs)); fa = 0;
for k = 1:numel(ds)
    ov = (ds(k) < re + tol) & (de(k) > rs - tol);
    if any(ov), hit(ov) = true; else, fa = fa + 1; end
end
m.pauseFA  = fa;
m.pauseHit = sum(hit);
m.hours = (N - start + 1)/fs/3600;

% ---- distortion ---------------------------------------------------------
if nargin >= 6 && ~isempty(xhat)
    a = double(x(start:end)); b = double(xhat(start:end));
    m.sse = sum((a - b).^2);
    m.sst = sum((a - mean(a)).^2);
else
    m.sse = 0; m.sst = 1;
end
end

function idx = nearest_idx(a, q)
% index into sorted vector a of the element nearest to each query q
a = a(:); q = q(:);
if numel(a) == 1, idx = ones(size(q)); return; end
j = interp1(a, (1:numel(a))', q, 'previous', 'extrap');
j(isnan(j) & q < a(1)) = 1;
j(isnan(j)) = numel(a);
j = min(max(j, 1), numel(a));
k = min(j + 1, numel(a));
pick = abs(a(k) - q) < abs(a(j) - q);
idx = j; idx(pick) = k(pick);
end

function [s, e] = pauses(t, thr, start)
t = t(:);
g = find(diff(t) >= thr);
s = t(g); e = t(g+1);
keep = e >= start;
s = s(keep); e = e(keep);
end
