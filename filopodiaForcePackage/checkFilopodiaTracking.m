function [T, S] = checkFilopodiaTracking(MDorPath, varargin)
%CHECKFILOPODIATRACKING  How robustly are the tip, the base and the shaft
%adhesions of each filopodium followed over time? Reads the P4 output of one
%movie; nothing is changed on disk except the report folder it writes.
%
%   [T, S] = checkFilopodiaTracking(MD)
%   [T, S] = checkFilopodiaTracking(ML)     % or '/path/to/movieList.mat':
%       every movie is checked (figures saved, not shown); T is then a cell
%       of per-movie tables and S one table with a row per movie, also saved
%       as trackingCheck_allMovies.csv in the list's output folder.
%   [T, S] = checkFilopodiaTracking('/path/to/movieData.mat', 'MakeMovie', false)
%
% WHAT IS MEASURED (per filopodium, then summarized over the movie)
%  Continuity
%   nFrames, span, coverage   frames with the filopodium / frames from its
%                             first to its last appearance (1 = no gaps)
%   fracDetected              frames whose shaft is this frame's own trace
%                             (mode 'morph' or 'ridge'); the rest were filled
%                             in ('fitted' = neighbour frame's curve refitted,
%                             'anchored' = straight tip-base segment)
%  Tip
%   tipAxialStep_nm           frame-to-frame tip displacement ALONG the
%                             filopodium axis (growth or shrinkage, plus error)
%   tipLateralStep_nm         displacement ACROSS the axis. A real tip barely
%                             moves sideways between frames, so this is close
%                             to pure tracking error.
%   speedJumpFrac             fraction of steps whose length change per second
%                             exceeds MaxSpeed_nmps (physically implausible:
%                             the trace ended somewhere else, not growth)
%   sawtoothFrac              fraction of consecutive length changes that flip
%                             sign with both larger than 1 px (tip flicker)
%  Base
%   baseStep_nm               frame-to-frame base displacement (P4 keeps one
%                             persistent base, so this should be small and
%                             follow the cell edge)
%   baseDrift_nm              net base displacement first -> last frame
%  Shaft adhesions (talin puncta P4 assigned to this filopodium's path)
%   nShaftAdhMean             mean number per frame
%   shaftAdhLife_s            median lifetime of adhesion tracklets (puncta
%                             linked frame to frame within LinkDist px)
%   shaftAdhSpeed_nmps        median |displacement|/time of those tracklets
%                             (substrate-anchored adhesions should be ~0)
%
% OUTPUT (folder <P4 output>/trackingCheck, or 'OutputDir')
%   trackingCheck.csv / .mat  table T (one row per filopodium), summary S
%   trackingSummary.png       distributions of the measures above
%   trackingCountPerFrame.png number of filopodia in each frame over time
%   trackingExamples.png      length vs time of the NumExamples longest-lived
%                             filopodia (filled = detected, open = filled in)
%   trackingKymographs.png    (if P4 ran with the kymograph tip) kymographs of
%                             the same filopodia with the tip and base read
%                             from them
%   trackingTrajectories.png  tip and base trajectories on the first frame
%   trackingOverlay.avi       every frame with paths (one colour per
%                             filopodium, kept over time), tips (dot), bases
%                             (circle), shaft adhesions (x) and ids
%
% Parameters (name/value)
%   NumExamples 12, MaxSpeed_nmps 300, Band 4 (px, adhesion-to-path distance),
%   LinkDist 3 (px), MakeMovie true, MovieFrameStep 1, OutputDir '', Show true
% Sangyoon J. Han / 2026

ip = inputParser;
ip.addParameter('NumExamples', 12);
ip.addParameter('MaxSpeed_nmps', 300);
ip.addParameter('Band', 4);
ip.addParameter('LinkDist', 3);
ip.addParameter('MakeMovie', true);
ip.addParameter('MovieFrameStep', 1);
ip.addParameter('OutputDir', '');
ip.addParameter('Show', true);
ip.parse(varargin{:}); o = ip.Results;

% ---- a MovieList (object or movieList.mat path): run every movie, then
% print and save one line per movie so the movies can be compared
if ischar(MDorPath) || isstring(MDorPath)
    S0 = load(char(MDorPath)); f0 = fieldnames(S0);
    if isa(S0.(f0{1}), 'MovieList'), MDorPath = MovieList.load(char(MDorPath), 'askUser', false);
    else, MDorPath = MovieData.load(char(MDorPath)); end
end
if isa(MDorPath, 'MovieList')
    ML = MDorPath;
    % a list that was only load()-ed has no movies in memory yet
    movies = ML.movies_;
    if isempty(movies)
        try, ML.sanityCheck; movies = ML.movies_; catch, end %#ok<CTCH>
    end
    if isempty(movies)
        movies = cell(1, numel(ML.movieDataFile_));
        for iM = 1:numel(movies)
            try, movies{iM} = MovieData.load(ML.movieDataFile_{iM}); catch ME, fprintf('could not load %s: %s\n', ML.movieDataFile_{iM}, ME.message); end
        end
    end
    nM = numel(movies);
    if nM == 0, error('checkFilopodiaTracking:emptyList', 'This MovieList contains no movies.'); end
    T = cell(nM,1); Sall = cell(nM,1);
    for iM = 1:nM
        fprintf('\n##### movie %d of %d #####\n', iM, nM);
        try
            [T{iM}, Sall{iM}] = checkFilopodiaTracking(movies{iM}, varargin{:}, 'Show', false);
        catch ME
            fprintf('movie %d skipped: %s\n', iM, ME.message);
        end
    end
    flds = {'source','nFilopodia','lifetime_s_median','coverage_median','fracFramesDetected','tipLateralStep_nm_median', ...
        'tipLateralStep_nm_p95','tipAxialStep_nm_median','speedJumpFrac','sawtoothFrac_median','baseStep_nm_median', ...
        'baseDrift_nm_median','fracWithShaftAdh','shaftAdhLife_s_median','shaftAdhSpeed_nmps_median'};
    rows = cell(nM, numel(flds) + 1);
    for iM = 1:nM
        rows{iM,1} = iM;
        for c = 1:numel(flds)
            v = NaN; if c == 1, v = 'not run'; end
            if ~isempty(Sall{iM}) && isfield(Sall{iM}, flds{c}), v = Sall{iM}.(flds{c}); end
            rows{iM,c+1} = v;
        end
    end
    S = cell2table(rows, 'VariableNames', [{'movie'}, flds]);
    fprintf('\n=== all movies (tip sideways step = tracking error; lower is better) ===\n');
    fprintf('%5s %-8s %5s %8s %6s %8s %10s %10s %8s %8s %9s\n', 'movie', 'source', 'n', 'life(s)', 'cover', 'ownTrace', 'tipSide nm', 'p95 nm', 'jump %', 'saw %', 'base nm');
    for iM = 1:nM
        if isempty(Sall{iM}) || ~isfield(Sall{iM}, 'coverage_median'), fprintf('%5d %-8s\n', iM, 'not run'); continue; end
        q = Sall{iM};
        fprintf('%5d %-8s %5d %8.1f %6.2f %8.2f %10.0f %10.0f %8.1f %8.0f %9.0f\n', iM, q.source(1:min(8,end)), q.nFilopodia, q.lifetime_s_median, ...
            q.coverage_median, q.fracFramesDetected, q.tipLateralStep_nm_median, q.tipLateralStep_nm_p95, 100*q.speedJumpFrac, 100*q.sawtoothFrac_median, q.baseStep_nm_median);
    end
    outML = ML.outputDirectory_; if isempty(outML) || ~exist(outML,'dir'), outML = pwd; end
    try
        writetable(S, fullfile(outML, 'trackingCheck_allMovies.csv'));
        fprintf('Summary table: %s\n', fullfile(outML, 'trackingCheck_allMovies.csv'));
    catch ME
        fprintf('Could not write the summary table: %s\n', ME.message);
    end
    return;
end
MD = MDorPath;
iP4 = MD.getProcessIndex('FilopodiaClassificationProcess', 1, 0);
assert(~isempty(iP4), 'Run P4 (Filopodia Classification) first.');
p4 = MD.processes_{iP4};
iChan = p4.funParams_.ChannelIndex; if isempty(iChan), iChan = 1; end
f = '';
try, f = p4.outFilePaths_{1, iChan}; catch, end %#ok<CTCH>
if isempty(f) || exist(f,'file') ~= 2, f = fullfile(p4.funParams_.OutputDirectory, 'filoClassification.mat'); end
assert(exist(f,'file') == 2, 'P4 output not found: %s', f);
vars = who('-file', f);
L = load(f, 'filopodia', 'posByFrame');
filo = L.filopodia; posByFrame = L.posByFrame;
src = 'unknown (P4 output older than the morph option)';
if ismember('filopodiaSource', vars), s0 = load(f, 'filopodiaSource'); src = s0.filopodiaSource; end

dt  = MD.timeInterval_; if isempty(dt) || dt <= 0, dt = 1; warning('checkFilopodiaTracking:noDt', 'No time interval in the movie; using 1 s.'); end
pix = MD.pixelSize_;    if isempty(pix) || pix <= 0, pix = 1; warning('checkFilopodiaTracking:noPix', 'No pixel size in the movie; lengths are in px.'); end
nF  = MD.nFrames_;
nFilo = numel(filo);
outDir = o.OutputDir; if isempty(outDir), outDir = fullfile(fileparts(f), 'trackingCheck'); end
if ~exist(outDir, 'dir'), mkdir(outDir); end
fprintf('\n=== Filopodia tracking check ===\n%s\nsource: %s, %d filopodia, %d frames, dt %.2f s, pixel %.1f nm\n', MD.getFullPath(), src, nFilo, nF, dt, pix);
if nFilo == 0, T = table(); S = struct('nFilopodia', 0); fprintf('No filopodia in the P4 output.\n'); return; end

% ---- per-filopodium measures
nn = nan(nFilo,1);
R = struct('id',(1:nFilo)','nFrames',nn,'span',nn,'coverage',nn,'lifetime_s',nn,'fracDetected',nn, ...
    'L_nm_median',nn,'tipAxialStep_nm',nn,'tipLateralStep_nm',nn,'speedJumpFrac',nn,'sawtoothFrac',nn, ...
    'baseStep_nm',nn,'baseDrift_nm',nn,'nShaftAdhMean',nn,'shaftAdhLife_s',nn,'shaftAdhSpeed_nmps',nn);
allAx = []; allLat = []; allBase = []; allSpeed = []; allAdhLife = []; allAdhSpeed = [];
modeCount = struct('morph',0,'ridge',0,'kymo',0,'fitted',0,'anchored',0,'despiked',0,'other',0);
adhOf = cell(nFilo,1);          % per filopodium: cell over its frames of adhesion positions
for k = 1:nFilo
    fr  = double(filo(k).frames(:));
    tip = double(filo(k).tipPos); bs = double(filo(k).basePos);
    Lpx = double(filo(k).L(:));
    n = numel(fr);
    md = filo(k).shaftMode; if ~iscell(md), md = repmat({'other'}, 1, n); end
    det = false(n,1);
    for j = 1:n
        m = md{j}; if ~ischar(m), m = 'other'; end
        if isfield(modeCount, m), modeCount.(m) = modeCount.(m) + 1; else, modeCount.other = modeCount.other + 1; end
        det(j) = any(strcmp(m, {'morph','ridge','kymo'}));
    end
    R.nFrames(k) = n; R.span(k) = fr(end) - fr(1) + 1; R.coverage(k) = n/R.span(k);
    R.lifetime_s(k) = R.span(k)*dt; R.fracDetected(k) = mean(det);
    R.L_nm_median(k) = median(Lpx, 'omitnan')*pix;
    if n >= 2
        dfr = diff(fr); dtip = diff(tip, 1, 1); dbs = diff(bs, 1, 1);
        ax = tip(1:end-1,:) - bs(1:end-1,:); nrm = hypot(ax(:,1), ax(:,2)); nrm(nrm == 0) = NaN;
        ux = ax(:,1)./nrm; uy = ax(:,2)./nrm;
        axial = (dtip(:,1).*ux + dtip(:,2).*uy)*pix;            % + = away from the base
        lat   = (-dtip(:,1).*uy + dtip(:,2).*ux)*pix;
        bstep = hypot(dbs(:,1), dbs(:,2))*pix;
        dL = diff(Lpx); spd = abs(dL)*pix./(dfr*dt);
        R.tipAxialStep_nm(k)   = median(abs(axial), 'omitnan');
        R.tipLateralStep_nm(k) = median(abs(lat), 'omitnan');
        R.baseStep_nm(k)       = median(bstep, 'omitnan');
        R.baseDrift_nm(k)      = hypot(bs(end,1)-bs(1,1), bs(end,2)-bs(1,2))*pix;
        R.speedJumpFrac(k)     = mean(spd > o.MaxSpeed_nmps);
        if numel(dL) >= 2
            flip = sign(dL(1:end-1)).*sign(dL(2:end)) < 0 & abs(dL(1:end-1)) > 1 & abs(dL(2:end)) > 1;
            R.sawtoothFrac(k) = mean(flip);
        end
        allAx = [allAx; axial]; allLat = [allLat; lat]; allBase = [allBase; bstep]; allSpeed = [allSpeed; spd]; %#ok<AGROW>
    end
    % shaft adhesions of this filopodium: P4's shaft adhesions of each frame
    % that lie within Band px of this filopodium's path in that frame
    A = cell(n,1); cnt = zeros(n,1);
    for j = 1:n
        t = fr(j); A{j} = zeros(0,2);
        if t > numel(posByFrame.shaft) || isempty(posByFrame.shaft{t}), continue; end
        P = []; try, P = double(filo(k).shaftPath{j}); catch, end %#ok<CTCH>
        if size(P,1) < 2, continue; end
        Q = double(posByFrame.shaft{t});
        d = pointToPolyline(Q, P);
        A{j} = Q(d < o.Band, :); cnt(j) = size(A{j},1);
    end
    adhOf{k} = A;
    R.nShaftAdhMean(k) = mean(cnt);
    [lifeFr, spdPx] = linkTracklets(A, fr, o.LinkDist);
    if ~isempty(lifeFr)
        R.shaftAdhLife_s(k) = median(lifeFr)*dt;
        sp = spdPx(isfinite(spdPx))*pix/dt;
        if ~isempty(sp), R.shaftAdhSpeed_nmps(k) = median(sp); end
        allAdhLife = [allAdhLife; lifeFr(:)*dt]; allAdhSpeed = [allAdhSpeed; sp(:)]; %#ok<AGROW>
    end
end
T = struct2table(R);

% ---- summary
md0 = @(x) median(x, 'omitnan'); q = @(x,p) quantileLocal(x, p);
totM = modeCount.morph + modeCount.ridge + modeCount.kymo + modeCount.fitted + modeCount.anchored + modeCount.despiked + modeCount.other;
S = struct();
S.movie = MD.getFullPath(); S.source = src; S.nFilopodia = nFilo; S.dt_s = dt; S.pixel_nm = pix;
S.lifetime_s_median = md0(T.lifetime_s); S.nFrames_median = md0(T.nFrames);
S.coverage_median = md0(T.coverage); S.fracNoGaps = mean(T.coverage >= 0.999);
S.fracFramesDetected = (modeCount.morph + modeCount.ridge)/max(totM,1); S.fracFramesKymo = modeCount.kymo/max(totM,1);
S.fracFramesFitted = modeCount.fitted/max(totM,1); S.fracFramesAnchored = modeCount.anchored/max(totM,1);
S.fracFramesDespiked = modeCount.despiked/max(totM,1);
S.tipLateralStep_nm_median = md0(abs(allLat)); S.tipLateralStep_nm_p95 = q(abs(allLat), 0.95);
S.tipAxialStep_nm_median = md0(abs(allAx));    S.tipAxialStep_nm_p95 = q(abs(allAx), 0.95);
S.speedJumpFrac = mean(allSpeed > o.MaxSpeed_nmps); S.MaxSpeed_nmps = o.MaxSpeed_nmps;
S.sawtoothFrac_median = md0(T.sawtoothFrac);
S.baseStep_nm_median = md0(allBase); S.baseStep_nm_p95 = q(allBase, 0.95); S.baseDrift_nm_median = md0(T.baseDrift_nm);
S.fracWithShaftAdh = mean(T.nShaftAdhMean > 0); S.nShaftAdhMean = mean(T.nShaftAdhMean, 'omitnan');
S.shaftAdhLife_s_median = md0(allAdhLife); S.shaftAdhSpeed_nmps_median = md0(allAdhSpeed);

if isfield(filo, 'grade') && any(~cellfun(@isempty, {filo.grade}))
    gA = nnz(strcmp({filo.grade}, 'A')); gB = nnz(strcmp({filo.grade}, 'B'));
    S.nGradeA = gA; S.nGradeB = gB;
    % tip adhesion (P3 punctum) step, for the frames that have one in both
    adStep = [];
    for k = 1:nFilo
        ta = filo(k).tipAdhPos; fr = double(filo(k).frames(:));
        if size(ta,1) < 2, continue; end
        dd = hypot(diff(ta(:,1)), diff(ta(:,2)))*pix; dd = dd(diff(fr) == 1 & isfinite(dd));
        adStep = [adStep; dd(:)]; %#ok<AGROW>
    end
    S.tipAdhStep_nm_median = md0(adStep);
    S.fracFramesWithTipAdh = mean(arrayfun(@(q) mean(isfinite(q.tipAdhPos(:,1))), filo(~cellfun(@isempty, {filo.tipAdhPos}))));
    fprintf('\nGRADE  A (with P3 punctum track): %d   B (ridge only): %d\n', gA, gB);
    fprintf('  tip adhesion present in %.0f%% of frames; its frame-to-frame step: median %.0f nm\n', 100*S.fracFramesWithTipAdh, S.tipAdhStep_nm_median);
end
fprintf('\nCONTINUITY\n');
fprintf('  lifetime: median %.1f s (%g frames); coverage median %.2f; %.0f%% of filopodia have no gap\n', S.lifetime_s_median, S.nFrames_median, S.coverage_median, 100*S.fracNoGaps);
fprintf('  frames: %.0f%% own trace, %.0f%% refitted from a neighbour frame, %.0f%% straight segment, %.0f%% tip outlier replaced\n', 100*S.fracFramesDetected, 100*S.fracFramesFitted, 100*S.fracFramesAnchored, 100*S.fracFramesDespiked);
if S.fracFramesKymo > 0, fprintf('  %.0f%% of frames have tip and base read from the kymograph\n', 100*S.fracFramesKymo); end
fprintf('TIP (per frame-to-frame step)\n');
fprintf('  sideways: median %.0f nm, 95th pct %.0f nm   (%.1f / %.1f px)   <- tracking error\n', S.tipLateralStep_nm_median, S.tipLateralStep_nm_p95, S.tipLateralStep_nm_median/pix, S.tipLateralStep_nm_p95/pix);
fprintf('  along the axis: median %.0f nm, 95th pct %.0f nm   <- growth + error\n', S.tipAxialStep_nm_median, S.tipAxialStep_nm_p95);
fprintf('  length change faster than %g nm/s: %.1f%% of steps;  sign flips (sawtooth): median %.0f%% of steps per filopodium\n', o.MaxSpeed_nmps, 100*S.speedJumpFrac, 100*S.sawtoothFrac_median);
fprintf('BASE\n');
fprintf('  step: median %.0f nm, 95th pct %.0f nm;  net drift over life: median %.0f nm\n', S.baseStep_nm_median, S.baseStep_nm_p95, S.baseDrift_nm_median);
fprintf('SHAFT ADHESIONS\n');
if isempty(allAdhLife)
    fprintf('  none assigned to any filopodium in this movie\n');
else
    fprintf('  %.0f%% of filopodia have any; mean %.2f per filopodium per frame\n', 100*S.fracWithShaftAdh, S.nShaftAdhMean);
    fprintf('  tracklets: median life %.1f s, median speed %.1f nm/s\n', S.shaftAdhLife_s_median, S.shaftAdhSpeed_nmps_median);
end

writetable(T, fullfile(outDir, 'trackingCheck.csv'));
save(fullfile(outDir, 'trackingCheck.mat'), 'T', 'S');

vis = 'off'; if o.Show, vis = 'on'; end

% ---- figure 1: distributions
h1 = figure('Color','w','Visible',vis,'Position',[100 100 1300 700]);
subplot(2,4,1); histogram(T.lifetime_s, 20); xlabel('lifetime (s)'); ylabel('filopodia'); title('lifetime');
subplot(2,4,2); histogram(T.coverage, 0:0.05:1.0001); xlabel('coverage'); title('frames present / span');
subplot(2,4,3); bar([S.fracFramesDetected S.fracFramesFitted S.fracFramesAnchored]); set(gca,'XTickLabel',{'own trace','refitted','straight'}); ylabel('fraction of frames'); title('shaft per frame'); ylim([0 1]);
subplot(2,4,4); histClip(abs(allLat), 25); xlabel('nm'); title('tip sideways step (error)');
subplot(2,4,5); histClip(allAx, 31); xlabel('nm (+ = growth)'); title('tip step along axis');
subplot(2,4,6); histClip(allSpeed, 30); hold on; yl = ylim; plot(o.MaxSpeed_nmps*[1 1], yl, 'r--'); hold off; xlabel('|dL/dt| (nm/s)'); title('length change rate');
subplot(2,4,7); histClip(allBase, 25); xlabel('nm'); title('base step');
subplot(2,4,8);
if isempty(allAdhLife), axis off; text(0.05, 0.5, 'no shaft adhesions');
else, histClip(allAdhLife, 20); xlabel('s'); title('shaft adhesion tracklet life'); end
annotation(h1, 'textbox', [0 0.955 1 0.045], 'String', sprintf('%s   (%s, %d filopodia)', MD.getFullPath(), src, nFilo), 'EdgeColor','none','HorizontalAlignment','center','Interpreter','none','FontSize',8);
saveFig(h1, fullfile(outDir, 'trackingSummary.png'));

% ---- filopodia per frame: a real population changes slowly, so sudden
% steps mean filopodia are being switched on and off by the detection
cntF = zeros(1, nF);
for k = 1:nFilo
    fr = double(filo(k).frames(:)); fr = fr(fr >= 1 & fr <= nF);
    cntF(fr) = cntF(fr) + 1;
end
dC = abs(diff(cntF));
S.countPerFrame_median = median(cntF); S.countPerFrame_min = min(cntF); S.countPerFrame_max = max(cntF);
S.countStep_median = median(dC); S.countStep_max = max([dC 0]);
fprintf('COUNT PER FRAME\n  median %g (range %g to %g); change between consecutive frames: median %g, largest %g\n', ...
    S.countPerFrame_median, S.countPerFrame_min, S.countPerFrame_max, S.countStep_median, S.countStep_max);
hc = figure('Color','w','Visible',vis,'Position',[160 160 900 320]);
plot((0:nF-1)*dt, cntF, '-', 'Color', [0 0.45 0.74], 'LineWidth', 1); xlabel('time (s)'); ylabel('filopodia in the frame');
title('number of filopodia per frame'); ylim([0 max(cntF)*1.1 + 1]);
saveFig(hc, fullfile(outDir, 'trackingCountPerFrame.png'));
if ~o.Show, close(hc); end

% ---- figure 2: length vs time of the longest-lived filopodia
[~, ord] = sort(T.nFrames, 'descend'); ex = ord(1:min(o.NumExamples, nFilo));
nc = ceil(sqrt(numel(ex))); nr = ceil(numel(ex)/nc);
h2 = figure('Color','w','Visible',vis,'Position',[120 80 1300 800]);
for a = 1:numel(ex)
    k = ex(a); fr = double(filo(k).frames(:)); Lnm = double(filo(k).L(:))*pix;
    md = filo(k).shaftMode; det = false(numel(fr),1);
    if iscell(md), for j = 1:numel(fr), det(j) = any(strcmp(md{j}, {'morph','ridge','kymo'})); end, end
    subplot(nr, nc, a); plot(fr*dt, Lnm, '-', 'Color', [0.6 0.6 0.6]); hold on;
    plot(fr(det)*dt, Lnm(det), 'o', 'MarkerSize', 3, 'MarkerFaceColor', [0 0.45 0.74], 'MarkerEdgeColor', [0 0.45 0.74]);
    plot(fr(~det)*dt, Lnm(~det), 'o', 'MarkerSize', 3, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.85 0.33 0.1]);
    hold off; title(sprintf('#%d', k), 'FontSize', 8);
    if a > (nr-1)*nc, xlabel('time (s)'); end
    if mod(a-1, nc) == 0, ylabel('length (nm)'); end
end
annotation(h2, 'textbox', [0 0.955 1 0.045], 'String', 'length vs time, longest-lived filopodia (filled = own trace in that frame, open = filled in)', 'EdgeColor','none','HorizontalAlignment','center','FontSize',9);
saveFig(h2, fullfile(outDir, 'trackingExamples.png'));

% ---- kymographs of the same examples (only if P4 ran with TipRefine = 'kymograph')
if isfield(filo, 'kymo') && any(arrayfun(@(q) ~isempty(q.kymo), filo(ex)))
    hk = figure('Color','w','Visible',vis,'Position',[130 70 1300 800]);
    for a = 1:numel(ex)
        K = filo(ex(a)).kymo; subplot(nr, nc, a);
        if isempty(K), axis off; title(sprintf('#%d (not refined)', ex(a)), 'FontSize', 8); continue; end
        Ek = double(K.E); sAx = ((1:size(Ek,1)) - K.refBaseIdx)*pix;
        imagesc(K.frames*dt, sAx, Ek); axis xy; colormap(gca, gray); hold on;
        tI = double(K.tipIdx); bI = double(K.baseIdx); tI(~K.ok) = NaN;
        plot(K.frames*dt, (tI - K.refBaseIdx)*pix, 'r-', 'LineWidth', 1);
        plot(K.frames*dt, (bI - K.refBaseIdx)*pix, 'c-', 'LineWidth', 1);
        hold off; title(sprintf('#%d', ex(a)), 'FontSize', 8);
        if a > (nr-1)*nc, xlabel('time (s)'); end
        if mod(a-1, nc) == 0, ylabel('position along path (nm)'); end
    end
    annotation(hk, 'textbox', [0 0.955 1 0.045], 'String', 'kymographs along the reference path (red = tip, cyan = base / cell edge)', 'EdgeColor','none','HorizontalAlignment','center','FontSize',9);
    saveFig(hk, fullfile(outDir, 'trackingKymographs.png'));
    if ~o.Show, close(hk); end
end

% ---- figure 3: trajectories on the first frame
cmap = lines(7);
img1 = loadFilopodiaImage(MD, iChan, 1);
h3 = figure('Color','w','Visible',vis,'Position',[140 60 900 900]);
ax3 = axes('Parent', h3); imshow(img1, stretchLim(img1), 'Parent', ax3); hold(ax3, 'on');
try, ax3.Toolbar.Visible = 'off'; catch, end %#ok<CTCH>
for k = 1:nFilo
    c = cmap(mod(k-1,7)+1,:);
    tip = double(filo(k).tipPos); bs = double(filo(k).basePos);
    plot(ax3, tip(:,1), tip(:,2), '-', 'Color', c, 'LineWidth', 1);
    plot(ax3, tip(end,1), tip(end,2), '.', 'Color', c, 'MarkerSize', 10);
    plot(ax3, bs(:,1), bs(:,2), '-', 'Color', c, 'LineWidth', 2);
    plot(ax3, bs(1,1), bs(1,2), 'o', 'Color', c, 'MarkerSize', 4);
end
hold(ax3, 'off'); title(ax3, 'tip trajectories (thin, dot = last frame) and base trajectories (thick, circle = first frame), on frame 1');
saveFig(h3, fullfile(outDir, 'trackingTrajectories.png'));

% ---- overlay movie
if o.MakeMovie
    % per frame: which filopodia are present, and at which index
    present = cell(1, nF);
    for k = 1:nFilo
        fr = double(filo(k).frames(:));
        for j = 1:numel(fr)
            if fr(j) >= 1 && fr(j) <= nF, present{fr(j)}(end+1,:) = [k j]; end
        end
    end
    mvFile = fullfile(outDir, 'trackingOverlay.avi');
    vw = VideoWriter(mvFile, 'Motion JPEG AVI'); vw.FrameRate = 8; vw.Quality = 90; open(vw);
    hm = figure('Color','k','Visible','off','Position',[50 50 900 900]);
    axm = axes('Parent', hm, 'Position', [0 0 1 1]);
    frames = 1:max(1, round(o.MovieFrameStep)):nF;
    fprintf('Writing overlay movie (%d frames)...\n', numel(frames));
    lim = [];
    for t = frames
        im = loadFilopodiaImage(MD, iChan, t);
        if isempty(lim), lim = stretchLim(im); end
        cla(axm); imshow(im, lim, 'Parent', axm); hold(axm, 'on');
        pr = present{t};
        for a = 1:size(pr,1)
            k = pr(a,1); j = pr(a,2); c = cmap(mod(k-1,7)+1,:);
            P = []; try, P = double(filo(k).shaftPath{j}); catch, end %#ok<CTCH>
            md = filo(k).shaftMode; ls = '-';
            if iscell(md) && ~any(strcmp(md{j}, {'morph','ridge'})), ls = ':'; end      % dotted = filled-in frame
            if size(P,1) >= 2, plot(axm, P(:,1), P(:,2), ls, 'Color', c, 'LineWidth', 1.5); end
            tp = double(filo(k).tipPos(j,:)); bp = double(filo(k).basePos(j,:));
            plot(axm, tp(1), tp(2), '.', 'Color', c, 'MarkerSize', 14);
            plot(axm, bp(1), bp(2), 'o', 'Color', c, 'MarkerSize', 5, 'LineWidth', 1);
            text(axm, tp(1)+3, tp(2)-3, sprintf('%d', k), 'Color', c, 'FontSize', 7);
            Aj = adhOf{k}{j};
            if ~isempty(Aj), plot(axm, Aj(:,1), Aj(:,2), 'x', 'Color', c, 'MarkerSize', 5, 'LineWidth', 1); end
        end
        text(axm, 8, 14, sprintf('frame %d   %.1f s', t, (t-1)*dt), 'Color', 'w', 'FontSize', 10);
        hold(axm, 'off'); drawnow;
        writeVideo(vw, getframe(hm));
    end
    close(vw); close(hm);
    fprintf('Overlay movie: %s\n', mvFile);
end
if ~o.Show, close(h1); close(h2); close(h3); end
fprintf('Report folder: %s\n', outDir);
end

% ===================================================================
function d = pointToPolyline(Q, P)
% distance (px) from each point in Q (n x 2) to the polyline P (m x 2)
n = size(Q,1); d = inf(n,1);
for s = 1:size(P,1)-1
    a = P(s,:); b = P(s+1,:); ab = b - a; L2 = sum(ab.^2);
    if L2 == 0, tt = zeros(n,1); else, tt = min(max(((Q(:,1)-a(1))*ab(1) + (Q(:,2)-a(2))*ab(2))/L2, 0), 1); end
    d = min(d, hypot(Q(:,1) - (a(1) + tt*ab(1)), Q(:,2) - (a(2) + tt*ab(2))));
end
end

% ===================================================================
function [lifeFr, spdPx] = linkTracklets(A, fr, linkDist)
% Greedy frame-to-frame linking of the adhesion positions of one filopodium.
% A{j}: positions in the j-th frame of the filopodium, fr(j) its frame number.
% lifeFr: tracklet life in frames; spdPx: net displacement / life (px per
% frame; NaN for single-frame tracklets).
lifeFr = zeros(0,1); spdPx = zeros(0,1);
trk = zeros(0,5);                 % x, y, startFrame, x0, y0 (and last frame kept separately)
lastFr = zeros(0,1);
for j = 1:numel(A)
    Q = A{j}; used = false(size(Q,1),1);
    cont = false(size(trk,1),1);
    if j > 1 && fr(j) - fr(j-1) == 1 && ~isempty(trk) && ~isempty(Q)
        D = hypot(trk(:,1) - Q(:,1)', trk(:,2) - Q(:,2)');
        [dv, ord] = sort(D(:));
        for z = 1:numel(ord)
            if dv(z) > linkDist, break; end
            [io, iq] = ind2sub(size(D), ord(z));
            if cont(io) || used(iq), continue; end
            cont(io) = true; used(iq) = true;
            trk(io,1:2) = Q(iq,:); lastFr(io) = fr(j);
        end
    end
    % close the tracklets that were not continued
    for io = find(~cont)'
        n = lastFr(io) - trk(io,3) + 1;
        lifeFr(end+1,1) = n; %#ok<AGROW>
        if n > 1, spdPx(end+1,1) = hypot(trk(io,1)-trk(io,4), trk(io,2)-trk(io,5))/(n-1); else, spdPx(end+1,1) = NaN; end %#ok<AGROW>
    end
    trk = trk(cont,:); lastFr = lastFr(cont);
    % start new tracklets
    for iq = find(~used)'
        trk(end+1,:) = [Q(iq,:), fr(j), Q(iq,:)]; lastFr(end+1,1) = fr(j); %#ok<AGROW>
    end
end
for io = 1:size(trk,1)
    n = lastFr(io) - trk(io,3) + 1;
    lifeFr(end+1,1) = n; %#ok<AGROW>
    if n > 1, spdPx(end+1,1) = hypot(trk(io,1)-trk(io,4), trk(io,2)-trk(io,5))/(n-1); else, spdPx(end+1,1) = NaN; end %#ok<AGROW>
end
end

% ===================================================================
function v = quantileLocal(x, p)
x = sort(x(isfinite(x))); if isempty(x), v = NaN; return; end
v = x(max(1, min(numel(x), round(p*numel(x)))));
end

function histClip(x, nb)
% histogram clipped at the 99th percentile so a few outliers do not flatten it
x = x(isfinite(x)); if isempty(x), axis off; text(0.05, 0.5, 'no data'); return; end
lo = quantileLocal(x, 0.01); hi = quantileLocal(x, 0.99);
if ~(hi > lo), lo = min(x); hi = max(x) + eps; end
histogram(min(max(x, lo), hi), linspace(lo, hi, nb+1)); ylabel('count');
end

function lim = stretchLim(im)
v = sort(double(im(:))); v = v(isfinite(v));
lim = [v(max(1, round(0.01*numel(v)))), v(max(1, round(0.998*numel(v))))];
if ~(lim(2) > lim(1)), lim = [min(v) max(v) + 1]; end
end

function saveFig(h, fn)
try
    exportgraphics(h, fn, 'Resolution', 150);
catch
    print(h, fn, '-dpng', '-r150');
end
end
