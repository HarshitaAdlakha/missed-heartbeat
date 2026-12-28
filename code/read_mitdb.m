function [x, fs, ann] = read_mitdb(rec, dbdir, leadName)
%READ_MITDB  Read one MIT-BIH Arrhythmia record (format 212) and its
%reference beat annotations (.atr) without any toolbox.
%   [x, fs, ann] = read_mitdb('100', 'data/mitdb')
%   x   : column vector of raw ADC samples (11-bit, 0..2047) for the lead
%         named leadName (default 'MLII')
%   fs  : sampling rate (360 Hz)
%   ann : struct with fields .samp (sample index, 1-based) and .code
%         (MIT numeric annotation code, e.g. 1 = N, 5 = V)

if nargin < 3, leadName = 'MLII'; end
rec = char(rec);

% ---- header -------------------------------------------------------------
fid = fopen(fullfile(dbdir, [rec '.hea']), 'r');
if fid < 0, error('read_mitdb:nofile', 'Cannot open header for %s', rec); end
first = fgetl(fid);
tok = strsplit(strtrim(first));
nsig = str2double(tok{2});
fs   = str2double(tok{3});
names = cell(nsig, 1);
for k = 1:nsig
    t = strsplit(strtrim(fgetl(fid)));
    names{k} = t{end};
end
fclose(fid);
lead = find(strcmp(names, leadName), 1);
if isempty(lead)
    error('read_mitdb:nolead', 'Record %s has no lead %s', rec, leadName);
end

% ---- signal (format 212: two 12-bit samples packed in 3 bytes) ----------
fid = fopen(fullfile(dbdir, [rec '.dat']), 'r');
b = fread(fid, inf, 'uint8=>double');
fclose(fid);
b = reshape(b(1:3*floor(numel(b)/3)), 3, []);
s1 = b(1,:) + 256*mod(b(2,:), 16);
s2 = b(3,:) + 256*floor(b(2,:)/16);
s1(s1 > 2047) = s1(s1 > 2047) - 4096;
s2(s2 > 2047) = s2(s2 > 2047) - 4096;
if lead == 1, x = s1(:); else, x = s2(:); end
x = min(max(x, 0), 2047);

% ---- annotations (MIT format, little-endian 16-bit words) ---------------
fid = fopen(fullfile(dbdir, [rec '.atr']), 'r');
w = fread(fid, inf, 'uint16=>double', 0, 'ieee-le');
fclose(fid);
samp = zeros(numel(w), 1); code = zeros(numel(w), 1);
n = 0; t = 0; i = 1;
while i <= numel(w)
    A = floor(w(i)/1024); I = mod(w(i), 1024);
    if A == 0 && I == 0, break; end
    if A == 59                       % SKIP: 32-bit interval follows
        t = t + w(i+1)*65536 + w(i+2);
        i = i + 3;
    elseif A == 63                   % AUX string of I bytes
        i = i + 1 + ceil(I/2);
    elseif A >= 60                   % NUM, SUB, CHN modifiers
        i = i + 1;
    else
        t = t + I; n = n + 1;
        samp(n) = t + 1;             % 1-based sample index
        code(n) = A;
        i = i + 1;
    end
end
ann.samp = samp(1:n);
ann.code = code(1:n);
end
