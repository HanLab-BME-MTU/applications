function [filo, dbg] = previewFilopodiaMorph(MD, fr, varargin)
%PREVIEWFILOPODIAMORPH  Run the morphology-based filopodia detection
%(detectFilopodiaMorph) on one frame of a movie and show the result. For
%testing the method before it is wired into the package; nothing is saved.
%
%   previewFilopodiaMorph(MD)                      % middle frame, defaults
%   previewFilopodiaMorph(MD, 30)
%   previewFilopodiaMorph(MD, 30, 'NullPct',99.5, 'MaxGap',15, 'BumpRadius',15)
%   previewFilopodiaMorph(MD, 30, 'UseSteerable',false)   % raw line contrast instead of the P1 steerable response
%   [filo, dbg] = previewFilopodiaMorph('/path/to/movieData.mat', 30);
%
% Uses the P1 channel and body mask (P1 must have been run for the frame) and
% the bleed-through-corrected image. Any detectFilopodiaMorph parameter can be
% given as a name/value pair.
%   'TemporalWin', n  ridge maps are averaged over n frames on each side
%   (default 1, i.e. 3 frames; 0 = this frame only). Same default as the P4 run.
%   'Probe', [xBase yBase xTip yTip]  prints the detection statistic along that
%   line (use the data cursor to read the coordinates of a missed filopodium)
%   and says whether a seed was found near its base.
%   'ShowRidge', true  opens a second figure with the steerable response as the
%   detector sees it and the ridge pixels: red = strong, green = kept by
%   hysteresis, yellow = weak only. Zoom is linked to the first figure.
%   'Probe', 'click'  the same, but you click the points on the figure (base
%   first, then along the filopodium to the tip; Enter to finish). 'toCell' in
%   the printout is the distance of each point from the body mask (0 = on it).
% Display: cyan = cell body, colored lines = filopodia (base -> tip), filled
% dot = tip, small circle = base, grey + = seeds that did not give a filopodium.
% Sangyoon J. Han / 2026

if ischar(MD) || isstring(MD), MD = MovieData.load(char(MD)); end
if nargin < 2 || isempty(fr), fr = max(1, round(MD.nFrames_/2)); end
p = struct(); probe = []; showRidge = false;
for k = 1:2:numel(varargin)
    if strcmpi(varargin{k},'Probe'), probe = varargin{k+1};
    elseif strcmpi(varargin{k},'ShowRidge'), showRidge = varargin{k+1};
    else, p.(varargin{k}) = varargin{k+1}; end
end

ip = MD.getProcessIndex('FilopodiaSegmentationProcess',1,0);
assert(~isempty(ip), 'Run P1 (segmentation) first.');
pr = MD.processes_{ip};
iChan = pr.funParams_.ChannelIndex(1);
fn = fullfile(pr.funParams_.OutputDirectory, sprintf('filoSeg_frame_%04d.mat', fr));
assert(exist(fn,'file') == 2, 'P1 output for frame %d not found.', fr);
vars = who('-file', fn);
S = load(fn, vars{ismember(vars, {'bodyMask','res','theta'})});
if ~isfield(S,'res'), S.res = []; end
if ~isfield(S,'theta'), S.theta = []; end
[img, info] = loadFilopodiaImage(MD, iChan, fr);
% ridge maps averaged coherently over fr-TemporalWin..fr+TemporalWin, as in the P4 run
tWin = 1; if isfield(p,'TemporalWin') && ~isempty(p.TemporalWin), tWin = p.TemporalWin; end
if tWin > 0 && ~isempty(S.res) && ~isempty(S.theta)
    [~, S.res, S.theta] = loadFilopodiaRidge(pr.funParams_.OutputDirectory, fr, tWin);
end

tic; [filo, dbg] = detectFilopodiaMorph(img, S.bodyMask, p, S.res, S.theta); tEl = toc;

figure('Color','w'); ax = axes;
lo = prctile(img(:),1); hi = prctile(img(:),99.7);
imshow(img, [lo hi], 'Parent', ax); hold(ax,'on');
B = bwboundaries(S.bodyMask);
for b = 1:numel(B), plot(ax, B{b}(:,2), B{b}(:,1), 'c-', 'LineWidth', 1); end
if ~isempty(dbg.seeds)
    notR = true(size(dbg.seeds,1),1);
    if isfield(dbg,'seedType') && numel(dbg.seedType) == numel(notR), notR = ~strcmp(dbg.seedType(:),'ridge'); end
    plot(ax, dbg.seeds(notR,1), dbg.seeds(notR,2), '+', 'Color', [0.6 0.6 0.6], 'MarkerSize', 5);   % boundary seeds only
end
cm = lines(7);
for k = 1:numel(filo)
    c = cm(mod(k-1,7)+1,:);
    plot(ax, filo(k).path(:,1), filo(k).path(:,2), '-', 'Color', c, 'LineWidth', 1.5);
    plot(ax, filo(k).tipPos(1), filo(k).tipPos(2), '.', 'Color', c, 'MarkerSize', 14);
    plot(ax, filo(k).basePos(1), filo(k).basePos(2), 'o', 'Color', c, 'MarkerSize', 4);
end
if (ischar(probe) || isstring(probe)) && strcmpi(probe,'click')
    title(ax, 'click along the missed filopodium from BASE to TIP (2 or more points), then press Enter');
    [cx, cy] = ginput; probe = [cx(:) cy(:)];
elseif numel(probe) == 4
    probe = reshape(probe, 2, 2)';
end
dB = bwdist(S.bodyMask);
for iSeg = 1:size(probe,1)-1
    if isempty(dbg.zfun), break; end
    % PROBE: why is a filopodium (base x1 y1 -> tip x2 y2) found or missed?
    b0 = probe(iSeg,:); t0 = probe(iSeg+1,:);
    a0 = atan2(t0(2)-b0(2), t0(1)-b0(1)); Lpr = hypot(t0(1)-b0(1), t0(2)-b0(2));
    plot(ax, [b0(1) t0(1)], [b0(2) t0(2)], 'w--', 'LineWidth', 1);
    fprintf('\n--- PROBE along base (%.0f,%.0f) -> tip (%.0f,%.0f), length %.0f px, direction %.0f deg ---\n', b0, t0, Lpr, rad2deg(a0));
    fprintf('threshold thrHi = %.2f (z). Scales [LookAhead SideOffset]: %s\n', dbg.thrHi, mat2str(dbg.scales));
    fprintf('%8s %8s %8s   %s\n', 'dist(px)', 'toCell', 'z max', 'z per scale (fine -> coarse)');
    for sd0 = 0:4:max(0, Lpr-4)
        pos = b0 + sd0*[cos(a0) sin(a0)];
        [zm, zs] = dbg.zfun(pos, a0);
        flag = ''; if zm >= dbg.thrHi, flag = '  *'; end
        dHere = dB(min(max(round(pos(2)),1),size(dB,1)), min(max(round(pos(1)),1),size(dB,2)));
        fprintf('%8.0f %8.1f %8.2f   %s%s\n', sd0, dHere, zm, sprintf('%6.2f ', zs), flag);
    end
    if ~isempty(dbg.seeds)
        [dsd, ks] = min(hypot(dbg.seeds(:,1)-b0(1), dbg.seeds(:,2)-b0(2)));
        fprintf('nearest seed is %.1f px from the base, at (%.0f,%.0f).\n', dsd, dbg.seeds(ks,:));
        if iSeg == 1 && isfield(dbg,'seedFate') && ~isempty(dbg.seedFate)
            % candidates (boundary seeds and ridge segments) within 15 px of
            % ANY point of the clicked line, with what happened to each
            cl = [0; cumsum(hypot(diff(probe(:,1)), diff(probe(:,2))))];
            np = max(2, ceil(cl(end)/3));
            [clu, iu] = unique(cl);
            if numel(clu) >= 2
                qx = interp1(clu, probe(iu,1), linspace(0, clu(end), np)); qy = interp1(clu, probe(iu,2), linspace(0, clu(end), np));
            else
                qx = probe(1,1); qy = probe(1,2);
            end
            dAll = min(hypot(dbg.seeds(:,1) - qx(:)', dbg.seeds(:,2) - qy(:)'), [], 2);
            fprintf('candidates within 15 px of the clicked line (true direction at the base %.0f deg):\n', rad2deg(a0));
            for kk = find(dAll <= 15)'
                if isfinite(dbg.seedDir(kk))
                    dtxt = sprintf('direction %.0f deg (%.0f deg off)', rad2deg(dbg.seedDir(kk)), rad2deg(atan2(sin(dbg.seedDir(kk)-a0), cos(dbg.seedDir(kk)-a0))));
                else
                    dtxt = 'no direction';
                end
                fprintf('   (%.0f,%.0f) %s, %.1f px from the line, %s: %s\n', dbg.seeds(kk,:), dbg.seedType{kk}, dAll(kk), dtxt, dbg.seedFate{kk});
            end
        end
    else
        fprintf('no seeds at all.\n');
    end
    % best direction at the base, to compare with the true one
    aa = a0 + deg2rad(-90:5:90); zz = dbg.zfun(b0 + 2*[cos(a0) sin(a0)], aa);
    [zb, kb] = max(zz);
    fprintf('at the base, the best direction within +/-90 deg is %.0f deg off the true one (z = %.2f; z along the true one = %.2f).\n', ...
        rad2deg(aa(kb)-a0), zb, zz(aa==a0));
    fprintf('(* = above threshold. A row of * means the signal is detectable and the problem is seeding or direction; few * means the signal is too weak for these scales.)\n');
end
hold(ax,'off');
if showRidge && isfield(dbg,'R')
    % what the detector sees: the (rim-gated) steerable response, with the
    % ridge pixels after non-maximum suppression. yellow = weak, red = strong,
    % green = kept by hysteresis (weak connected to strong).
    figure('Color','w'); ax2 = axes;
    rv = dbg.R(dbg.R > 0);
    imshow(dbg.R, [0 prctile(rv, 99.5)], 'Parent', ax2); hold(ax2,'on');
    for b = 1:numel(B), plot(ax2, B{b}(:,2), B{b}(:,1), 'c-', 'LineWidth', 1); end
    [yy,xx] = find(dbg.weakMask & ~dbg.ridgeMask); plot(ax2, xx, yy, '.', 'Color', [1 0.9 0], 'MarkerSize', 3);
    [yy,xx] = find(dbg.ridgeMask);  plot(ax2, xx, yy, '.', 'Color', [0 0.9 0], 'MarkerSize', 4);
    [yy,xx] = find(dbg.strongMask); plot(ax2, xx, yy, '.', 'Color', [1 0 0], 'MarkerSize', 4);
    hold(ax2,'off');
    title(ax2, sprintf('steerable response (frame %d): red = strong (> %.3g), green = kept by hysteresis, yellow = weak only (> %.3g)', fr, dbg.tHi, dbg.tLo), 'Interpreter','none');
    linkaxes([ax ax2]);
end
nB = nnz(strcmp({filo.seedType},'bump')); nR = nnz(strcmp({filo.seedType},'ridge'));
title(ax, sprintf('frame %d: %d filopodia (%d from bumps, %d from edge scan, %d from ridge segments), %.1f s', ...
    fr, numel(filo), nB, numel(filo)-nB-nR, nR, tEl), 'Interpreter','none');
if dbg.steerable, fprintf('evidence: P1 steerable ridge response (oriented).\n'); else, fprintf('evidence: raw line contrast (no steerable output used).\n'); end
fprintf('thrHi = %.2f, thrLo = %.2f (null n = %d); bleed-through corrected = %d (alpha %.3f)\n', ...
    dbg.thrHi, dbg.thrLo, dbg.nullN, info.corrected, info.alpha);
if ~isempty(filo)
    fprintf('length (px): median %.1f, max %.1f; score median %.2f\n', median([filo.L]), max([filo.L]), median([filo.score]));
end
end
