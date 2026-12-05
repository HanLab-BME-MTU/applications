function kinetics = analyzeFilopodiaForceKinetics(filoSamples, filopodia, dt, p)
%ANALYZEFILOPODIAFORCEKINETICS  Force build-up / hold / release kinetics of
%each filopodium tip. Called at the end of Process 5 (sampleMovieFilopodia).
%
% Only filopodia lasting >= MinKineticsLifetime_s (default 40 s) are analyzed.
% The tip traction magnitude F(t) is put on a regular frame grid (gaps filled
% linearly) and smoothed with a 3-frame mean. With F0 = 10th percentile,
% Fpeak = max and A = Fpeak - F0:
%   riseTime_s     10% -> 90% of A before the peak;  loadingRate = dF/riseTime (Pa/s)
%   holdTime_s     contiguous time around the peak with F >= F0 + 0.8 A
%   halfWidth_s    contiguous time around the peak with F >= F0 + 0.5 A
%   decayTime_s    90% -> 10% of A after the peak;   decayRate = dF/decayTime (Pa/s)
%   riseObserved / releaseObserved : false when the trace starts above 10% /
%                  never returns to 10% (the event is censored by the track)
%   riseFrac, holdFrac, decayFrac : fractions of the lifetime
%   lagForcePeakVsLmax_s : time of force peak minus time of maximal length
%   xcorrLag_s, xcorrPeak, xcorr0 : talin vs force cross-correlation.
%                  ccf(k) = corr(talin(t), force(t+k)); a POSITIVE lag means
%                  talin changes BEFORE force. ccfLags_s / ccf hold the curve.
%   talinCentroid  intensity centroid of talin along the shaft (0 tip, 1 base)
%   talinTipBaseRatio  mean tip talin / mean base talin
%   alignedT_s / alignedF : peak-aligned, amplitude-normalized force trace
% Sangyoon J. Han / 2026

% Lifetime threshold in SECONDS (MinKineticsLifetime_s, default 40 s; at least
% 10 frames), so movies with different frame intervals are filtered alike.
% Movies sampled slower than KineticsMaxDt_s (default 4 s) are skipped: tip
% force events are ~15 s wide and cannot be resolved there.
maxDt = gfd(p,'KineticsMaxDt_s',4);
minLife_s = gfd(p,'MinKineticsLifetime_s',[]);
if ~isempty(minLife_s) && minLife_s > 0
    minLife = max(10, ceil(minLife_s/dt));
else
    minLife = gfd(p,'MinKineticsLifetime',15);
end
K       = gfd(p,'KineticsMaxLag',10);          % frames
minOv   = 8;                                    % min overlapping points per lag

flds = {'filoIndex','tipTrackId','nFrames','lifetime_s','dt','baseline','peakForce','amplitude', ...
    'riseTime_s','loadingRate','holdTime_s','halfWidth_s','decayTime_s','decayRate', ...
    'riseObserved','releaseObserved','riseFrac','holdFrac','decayFrac', ...
    'lagForcePeakVsLmax_s','xcorrLag_s','xcorrPeak','xcorr0','ccfLags_s','ccf', ...
    'talinCentroid','talinTipBaseRatio','alignedT_s','alignedF'};
c = [flds; repmat({{}},1,numel(flds))];
kinetics = struct(c{:});

if dt > maxDt
    fprintf('Force kinetics: skipped, frame interval %.2f s > KineticsMaxDt_s = %.2f s.\n', dt, maxDt);
    return;
end
for f = 1:numel(filoSamples)
    s = filoSamples(f);
    fr = double(s.frames(:)'); F = double(s.tipForce(:)'); I = double(s.tipTalin(:)');
    if numel(fr) < minLife, continue; end
    [fu,iu] = unique(fr);
    g = fu(1):fu(end); n = numel(g);
    Fg = onGrid(fu, F(iu), g); Ig = onGrid(fu, I(iu), g);
    if nnz(isfinite(Fg)) < minLife, continue; end
    Fs = movmean(Fg, 3, 'omitnan');
    Fs = fillmissing(Fs,'nearest');
    t = (g - g(1))*dt;

    F0 = prctile(Fs,10); [Fpk,kp] = max(Fs); A = Fpk - F0;
    k = numel(kinetics) + 1;
    kinetics(k).filoIndex = f; kinetics(k).tipTrackId = s.tipTrackId;
    kinetics(k).nFrames = n; kinetics(k).lifetime_s = n*dt; kinetics(k).dt = dt;
    kinetics(k).baseline = F0; kinetics(k).peakForce = Fpk; kinetics(k).amplitude = A;
    nanF = {'riseTime_s','loadingRate','holdTime_s','halfWidth_s','decayTime_s','decayRate', ...
        'riseFrac','holdFrac','decayFrac','lagForcePeakVsLmax_s','xcorrLag_s','xcorrPeak', ...
        'xcorr0','talinCentroid','talinTipBaseRatio'};
    for q = 1:numel(nanF), kinetics(k).(nanF{q}) = NaN; end
    kinetics(k).riseObserved = false; kinetics(k).releaseObserved = false;
    kinetics(k).ccfLags_s = (-K:K)*dt; kinetics(k).ccf = nan(1,2*K+1);
    kinetics(k).alignedT_s = (g - g(kp))*dt; kinetics(k).alignedF = nan(1,n);

    T = n*dt;
    if A > 0
        l10 = F0 + 0.1*A; l50 = F0 + 0.5*A; l80 = F0 + 0.8*A; l90 = F0 + 0.9*A;
        kinetics(k).alignedF = (Fs - F0)/A;
        % rise: last point at/below 10% before the peak, then first point at/above 90%
        i10 = find(Fs(1:kp) <= l10, 1, 'last');
        if ~isempty(i10)
            i90 = i10 - 1 + find(Fs(i10:kp) >= l90, 1, 'first');
            if ~isempty(i90) && i90 > i10
                kinetics(k).riseObserved = true;
                kinetics(k).riseTime_s  = t(i90) - t(i10);
                kinetics(k).loadingRate = (Fs(i90) - Fs(i10))/kinetics(k).riseTime_s;
                kinetics(k).riseFrac    = kinetics(k).riseTime_s/T;
            end
        end
        % hold / half width: contiguous run around the peak
        [a8,b8] = runAround(Fs, kp, l80); kinetics(k).holdTime_s  = (b8-a8+1)*dt;
        [a5,b5] = runAround(Fs, kp, l50); kinetics(k).halfWidth_s = (b5-a5+1)*dt;
        kinetics(k).holdFrac = kinetics(k).holdTime_s/T;
        % decay: from the end of the >=90% run after the peak to the first point at/below 10%
        [~,c9] = runAround(Fs, kp, l90);
        j10 = c9 + find(Fs(c9+1:end) <= l10, 1, 'first');
        if ~isempty(j10)
            kinetics(k).releaseObserved = true;
            kinetics(k).decayTime_s = t(j10) - t(c9);
            kinetics(k).decayRate   = (Fs(c9) - Fs(j10))/kinetics(k).decayTime_s;
            kinetics(k).decayFrac   = kinetics(k).decayTime_s/T;
        end
    end

    % force peak relative to maximal length
    if f <= numel(filopodia) && numel(filopodia(f).L) == numel(s.frames)
        Lraw = double(filopodia(f).L(:)');
        Lg = onGrid(fu, Lraw(iu), g);
        if any(isfinite(Lg))
            [~,kL] = max(Lg);
            kinetics(k).lagForcePeakVsLmax_s = t(kp) - t(kL);
        end
    end

    % talin vs force cross-correlation (positive lag: talin leads force)
    ccf = nan(1,2*K+1);
    for lag = -K:K
        if lag >= 0, x = Ig(1:n-lag); y = Fg(1+lag:n);
        else,        x = Ig(1-lag:n); y = Fg(1:n+lag); end
        ok = isfinite(x) & isfinite(y);
        if nnz(ok) >= minOv
            x = x(ok) - mean(x(ok)); y = y(ok) - mean(y(ok));
            den = sqrt(sum(x.^2)*sum(y.^2));
            if den > 0, ccf(lag+K+1) = sum(x.*y)/den; end
        end
    end
    kinetics(k).ccf = ccf;
    if any(isfinite(ccf))
        [rmax,im] = max(ccf);                       % max ignores NaN
        kinetics(k).xcorrPeak  = rmax;
        kinetics(k).xcorrLag_s = (im - K - 1)*dt;
        kinetics(k).xcorr0     = ccf(K+1);
    end

    % talin localization along the shaft
    if isfield(s,'normTalinMean') && ~isempty(s.normTalinMean)
        pr = double(s.normTalinMean(:)); sN = double(s.normS(:));
        ok = isfinite(pr);
        if nnz(ok) >= 3
            w = pr(ok) - min(pr(ok));
            if sum(w) > 0, kinetics(k).talinCentroid = sum(sN(ok).*w)/sum(w); end
        end
    end
    mb = mean(double(s.baseTalin(isfinite(s.baseTalin))));
    mt = mean(I(isfinite(I)));
    if isfinite(mb) && mb > 0 && isfinite(mt), kinetics(k).talinTipBaseRatio = mt/mb; end
end
fprintf('Force kinetics: %d of %d filopodia with >= %d frames (%.1f s); rise observed in %d, release observed in %d.\n', ...
    numel(kinetics), numel(filoSamples), minLife, minLife*dt, nnz([kinetics.riseObserved]), nnz([kinetics.releaseObserved]));
end

% ===================================================================
function y = onGrid(fu, v, g)
% values v at (unique, increasing) frames fu -> regular frame grid g, linear gap fill
ok = isfinite(v);
y = nan(1,numel(g));
if nnz(ok) >= 2
    y = interp1(fu(ok), v(ok), g, 'linear', NaN);
elseif nnz(ok) == 1
    y(g == fu(ok)) = v(ok);
end
y = y(:)';
end

function [a,b] = runAround(F, kp, lvl)
% contiguous index range around kp where F >= lvl
a = kp; b = kp; n = numel(F);
while a > 1 && F(a-1) >= lvl, a = a - 1; end
while b < n && F(b+1) >= lvl, b = b + 1; end
end

function v = gfd(s,n,d), if isfield(s,n)&&~isempty(s.(n)), v=s.(n); else, v=d; end, end
