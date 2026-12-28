function A = agg(S, policy)
%AGG  Pool per-patient counts over the 22 DS2 records and turn them into
%rates for one experiment file S (loaded results/ecg_*.mat).
%   policy : 'pass' or 'drop'
if strcmp(policy, 'drop'), M = S.Mdrop; else, M = S.Mpass; end
f = @(name) squeeze(sum(M(:, :, strcmp(S.fields, name)), 1))';
c = @(name) sum(S.cleanM(:, strcmp(S.fields, name)));
hours = f('hours');
A.EbN0 = S.EbN0dB(:)';
A.Se   = f('tp') ./ (f('tp') + f('fn'));
A.PPV  = f('tp') ./ (f('tp') + f('fp'));
A.SeV  = f('tpV') ./ (f('tpV') + f('fnV'));
A.SeS  = f('tpS') ./ (f('tpS') + f('fnS'));
A.missPerH  = (f('fn') - c('fn')) ./ hours;      % extra missed beats per hour
A.falsePerH = (f('fp') - c('fp')) ./ hours;      % extra false beats per hour
A.hrBad = f('hrBad') ./ f('hrWin');
A.pauseFAperH = (f('pauseFA') - c('pauseFA')) ./ hours;
A.pauseMiss = 1 - f('pauseHit') ./ f('pauseTrue');
A.PRD = 100*sqrt(f('sse') ./ f('sst'));
cn = squeeze(sum(S.cnt, 1));
if size(cn, 2) ~= 5, cn = cn'; end
A.BER = cn(:, 2)' ./ cn(:, 1)';
A.PER = cn(:, 4)' ./ cn(:, 3)';
A.codedRate = cn(1, 5) / cn(1, 3);                 % coded bits per second
A.infoRate  = cn(1, 1) / cn(1, 3);
A.CN0 = A.EbN0 + 10*log10(S.info.R * A.codedRate); % required C/N0, dB-Hz
A.cleanSe = c('tp') / (c('tp') + c('fn'));
A.cleanPPV = c('tp') / (c('tp') + c('fp'));
end
