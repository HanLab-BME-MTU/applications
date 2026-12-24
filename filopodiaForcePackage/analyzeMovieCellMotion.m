function analyzeMovieCellMotion(movieData)
%ANALYZEMOVIECELLMOTION  P7: whole-cell motion from the P1 body masks.
%
% Per frame: cell area, edge velocity at every boundary pixel (signed distance
% maps at t-w and t+w; + = protrusion), protruding / retracting fraction of the
% perimeter, and a sector x time edge-velocity map.
%
% Global contraction (Celine's criterion: the whole cell body retracts without
% recovering, likely imaging stress) is separated from normal local edge
% dynamics: a frame is "contracting" when, over ContractWindow_s, the smoothed
% area shrinks faster than ContractRate_pctPerMin AND the retracting minus
% protruding perimeter fraction is at least ContractNetRetr. Runs of at least
% MinEpisode_s that lose at least ContractAreaDrop of the area are
% episodes; an episode is "no recovery" when less than NoRecoveryFrac of the
% area lost comes back by the end of the movie. The movie is flagged
% globalContraction if any episode has no recovery; suggestedFrames are the
% frames before its onset. During contraction, sectors that still protrude
% are kept (sectorProtruding) so edge regions that stay dynamic can be used.
%
% Output: <OutputDirectory>/cellMotion.mat (struct cellMotion), cellMotion.csv,
% cellMotion.png. Sangyoon J. Han / 2026

iProc = movieData.getProcessIndex('FilopodiaCellMotionProcess', 1, 0);
proc = movieData.processes_{iProc};
p = proc.funParams_; iChan = p.ChannelIndex;
iSeg = p.SegProcessIndex;
if isempty(iSeg), iSeg = movieData.getProcessIndex('FilopodiaSegmentationProcess', 1, 0); end
segDir = movieData.processes_{iSeg}.funParams_.OutputDirectory;

nF = movieData.nFrames_; dt = movieData.timeInterval_; pix = movieData.pixelSize_; % s, nm
w = max(1, round(p.VelHalfWindow_s / dt));

% ---- masks
M = cell(1, nF);
for t = 1:nF
    S = load(fullfile(segDir, sprintf('filoSeg_frame_%04d.mat', t)), 'bodyMask');
    M{t} = logical(S.bodyMask);
end
[H, W] = size(M{1}); border = ~imerode(true(H, W), ones(3));
area = cellfun(@nnz, M) * (pix/1000)^2;                       % um^2
phi = cell(1, nF);
for t = 1:nF, phi{t} = single(bwdist(~M{t}) - bwdist(M{t})); end   % px, + inside

% fixed sector frame: centroid of the time-union-weighted masks
acc = zeros(H, W); for t = 1:nF, acc = acc + M{t}; end
[yy, xx] = ndgrid(1:H, 1:W); cx = sum(xx(:).*acc(:))/sum(acc(:)); cy = sum(yy(:).*acc(:))/sum(acc(:));
nS = p.NSectors; edges = linspace(-pi, pi, nS+1);

medV = nan(1, nF); fracProt = nan(1, nF); fracRetr = nan(1, nF); perim = nan(1, nF);
sectorV = nan(nS, nF);
for t = 1:nF
    tm = max(1, t-w); tp = min(nF, t+w); if tp == tm, continue; end
    b = find(bwperim(M{t}) & ~border);   % boundary, not the image border
    b = b(:); if isempty(b), continue; end
    v = double(phi{tp}(b) - phi{tm}(b)) * pix / ((tp - tm) * dt);  % nm/s
    perim(t) = numel(b) * pix / 1000;
    medV(t) = median(v); fracProt(t) = mean(v > p.EdgeVelThresh_nmps); fracRetr(t) = mean(v < -p.EdgeVelThresh_nmps);
    [by, bx] = ind2sub([H W], b); s = discretize(atan2(by - cy, bx - cx), edges);
    sectorV(:, t) = accumarray(s, v, [nS 1], @median, NaN);
end

% ---- global contraction episodes
kS = max(1, round(p.AreaSmooth_s / dt)); As = movmean(area, kS, 'omitnan');
h = max(1, round(p.ContractWindow_s / dt / 2));
rate = nan(1, nF); net = movmean(fracRetr - fracProt, 2*h+1, 'omitnan');
for t = 1:nF
    a = max(1, t-h); c = min(nF, t+h); if c - a < h, continue; end
    rate(t) = 100 * (As(c) - As(a)) / As(a) / ((c - a) * dt / 60);   % % per min
end
contracting = rate <= -p.ContractRate_pctPerMin & net >= p.ContractNetRetr;
d = diff([0 contracting 0]); st = find(d == 1); en = find(d == -1) - 1;
minLen = max(1, round(p.MinEpisode_s / dt));
ep = zeros(0, 4);   % [start end areaDropFrac recoverFrac]
for k = 1:numel(st)
    if en(k) - st(k) + 1 < minLen, contracting(st(k):en(k)) = false; continue; end
    amax = max(As(1:en(k)));
    [amin, im] = min(As(st(k):end)); im = im + st(k) - 1;
    drop = amax - amin;
    if drop / amax < p.ContractAreaDrop, contracting(st(k):en(k)) = false; continue; end
    rec = (max(As(im:end)) - amin) / max(drop, eps);
    ep(end+1, :) = [st(k) en(k) drop/amax rec]; %#ok<AGROW>
end
noRec = ~isempty(ep) & any(ep(:,4) < p.NoRecoveryFrac);
if noRec
    onset = ep(find(ep(:,4) < p.NoRecoveryFrac, 1), 1);
    suggested = 1:max(1, onset - 1);
else
    onset = NaN; suggested = 1:nF;
end

cm = struct();
cm.frames = 1:nF; cm.time_s = (0:nF-1) * dt;
cm.area_um2 = area; cm.areaSmooth_um2 = As; cm.areaRel = As / As(1);
cm.perimeter_um = perim; cm.medEdgeVel_nmps = medV; cm.fracProt = fracProt; cm.fracRetr = fracRetr;
cm.sectorVel_nmps = sectorV; cm.sectorAngle = (edges(1:end-1) + edges(2:end)) / 2; cm.centroid = [cx cy];
cm.sectorProtruding = sectorV > p.EdgeVelThresh_nmps;
cm.areaRate_pctPerMin = rate; cm.netRetrWindow = net; cm.contracting = contracting;
cm.episodes = ep; cm.globalContraction = noRec; cm.onsetFrame = onset; cm.suggestedFrames = suggested;
cm.params = p;

outDir = p.OutputDirectory; mkdirRobust(outDir);
outFile = fullfile(outDir, 'cellMotion.mat'); cellMotion = cm; save(outFile, 'cellMotion');
T = table(cm.frames', cm.time_s', area', As', perim', medV', fracProt', fracRetr', rate', net', contracting', ...
    'VariableNames', {'frame','time_s','area_um2','areaSmooth_um2','perimeter_um','medEdgeVel_nmps','fracProt','fracRetr','areaRate_pctPerMin','netRetrWindow','contracting'});
writetable(T, fullfile(outDir, 'cellMotion.csv'));
outFilePaths = cell(1, numel(movieData.channels_)); outFilePaths{1, iChan} = outFile;
proc.setOutFilePaths(outFilePaths);
fprintf('Cell motion: area %.0f -> %.0f um^2 (%.0f%%), %d contraction episode(s), global contraction %d', ...
    As(1), As(end), 100*(As(end)/As(1) - 1), size(ep,1), noRec);
if noRec, fprintf(' from frame %d', onset); end
fprintf('\n');

if p.MakeFigures, plotCellMotion(cm, fullfile(outDir, 'cellMotion.png'), movieData); end
end

function plotCellMotion(cm, fn, MD)
f = figure('Visible', 'off', 'Position', [50 50 900 760], 'Color', 'w');
t = cm.time_s;
shade = @(ax) arrayfun(@(k) patch(ax, t(cm.episodes(k,[1 2 2 1])), [0 0 1 1]*0 + ax.YLim([1 1 2 2]), ...
    [0.85 0.85 0.85], 'EdgeColor', 'none', 'FaceAlpha', 0.6), 1:size(cm.episodes,1));
ax1 = subplot(3,1,1); plot(t, cm.area_um2 / cm.areaSmooth_um2(1), 'Color', [0.6 0.6 0.6]); hold on;
plot(t, cm.areaRel, 'k', 'LineWidth', 2); ylabel('Area / initial'); box off;
ylim(ax1, [min(0.8, min(cm.areaRel)-0.02) max(1.1, max(cm.areaRel)+0.02)]); shade(ax1); uistack(findobj(ax1,'Type','line'),'top');
[~, nm] = fileparts(MD.movieDataPath_);
ttl = sprintf('%s | global contraction: %d', strrep(nm,'_','\_'), cm.globalContraction);
if cm.globalContraction, ttl = sprintf('%s (from frame %d)', ttl, cm.onsetFrame); end
title(ttl, 'FontWeight', 'normal');
ax2 = subplot(3,1,2); hP = plot(t, cm.fracProt, 'Color', [0.13 0.40 0.67], 'LineWidth', 2); hold on;
hR = plot(t, cm.fracRetr, 'Color', [0.70 0.09 0.17], 'LineWidth', 2); ylim([0 1]); box off;
ylabel('Fraction of perimeter'); shade(ax2); uistack(findobj(ax2,'Type','line'),'top');
legend([hP hR], {'protruding','retracting'}, 'Box', 'off', 'Location', 'northeast');
ax3 = subplot(3,1,3); V = cm.sectorVel_nmps; lim = prctile(abs(V(:)), 95); if ~isfinite(lim) || lim == 0, lim = 1; end
imagesc(t, rad2deg(cm.sectorAngle), V, 'AlphaData', isfinite(V)); set(ax3, 'YDir', 'normal'); caxis([-lim lim]);
n = 128; r = [linspace(0.13,0.93,n/2) linspace(0.93,0.70,n/2)]'; g = [linspace(0.40,0.93,n/2) linspace(0.93,0.09,n/2)]'; b = [linspace(0.67,0.93,n/2) linspace(0.93,0.17,n/2)]';
colormap(ax3, [r g b]); cb = colorbar; cb.Label.String = 'Edge velocity (nm/s), + protrusion';
ylabel('Sector angle (deg)'); xlabel('Time (s)'); box off;
linkaxes([ax1 ax2 ax3], 'x'); xlim(ax1, [t(1) t(end)]);
print(f, fn, '-dpng', '-r130'); close(f);
end
