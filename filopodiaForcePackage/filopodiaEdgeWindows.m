function E = filopodiaEdgeWindows(MD, varargin)
%FILOPODIAEDGEWINDOWS Edge-centred protrusion/retraction analysis of traction
% using the Windowing package on the FilopodiaForcePackage cell-body mask.
%
%   E = filopodiaEdgeWindows(MD)
%   E = filopodiaEdgeWindows(MD, 'WindowSize_um', 1, 'NBands', 3, 'Overwrite', true)
%
% Steps
%   1. P1 bodyMask (filopodia removed) -> tif masks -> ExternalSegmentationProcess
%   2. WindowingPackage: ProtrusionProcess, WindowingProcess (ConstantNumber,
%      start point propagated), ProtrusionSamplingProcess. Run as they are.
%   3. Traction per window from TFMPackage forceField (same linear interpolation
%      of the vector components as FilopodiaSamplingProcess): mean |t| and mean
%      inward-normal component, in Pa, plus the far background of each frame
%      (median |t| at force nodes > FarDist_um from the body, away from shafts).
%   4. Filopodium tag: a window slice carries a filopodium in frame t when a P4
%      filopodium base lies within FiloRadius_um of its edge segment.
%
% Output (also saved to <movie>/FilopodiaForcePackage/EdgeWindows/edgeWindows.mat)
%   E.vel_nmps   nSlice x nFrames edge velocity along the normal (+ = protrusion)
%   E.vel_pxpf   same in pixels/frame (input to the event detector)
%   E.trac       nSlice x nFrames x nBands mean |t| (Pa)
%   E.tracIn     nSlice x nFrames x nBands mean inward component (Pa)
%   E.farMed     1 x nFrames far background (Pa)
%   E.filoTag    nSlice x nFrames logical
%   E.dt, E.pix, E.params
%
% Event alignment: see alignEdgeWindowEvents.m
%
% Sangyoon Han lab, 2026-12. Uses the Windowing package without modifying it.

ip = inputParser;
ip.addParameter('WindowSize_um', 1.0);
ip.addParameter('WindowDepth_um', 1.0);
ip.addParameter('NBands', 3);
ip.addParameter('FiloRadius_um', 0.5);
ip.addParameter('FarDist_um', 5);
ip.addParameter('Overwrite', false);
ip.addParameter('Verbose', true);
ip.addParameter('SkipWindowing', false);   % reuse existing protrusion/windows, redo sampling only
ip.parse(varargin{:});
prm = ip.Results;

if ischar(MD) || isstring(MD), MD = MovieData.load(char(MD), 'askUser', false); end
pix = MD.pixelSize_; dt = MD.timeInterval_; nF = MD.nFrames_;
FP = fullfile(MD.outputDirectory_, 'FilopodiaForcePackage');
if ~exist(FP, 'dir'), FP = fullfile(MD.movieDataPath_, 'FilopodiaForcePackage'); end
outDir = fullfile(FP, 'EdgeWindows'); if ~exist(outDir, 'dir'), mkdir(outDir); end
outFile = fullfile(outDir, 'edgeWindows.mat');
if exist(outFile, 'file') && ~prm.Overwrite
    E = load(outFile); E = E.E; return
end

iSeg = MD.getProcessIndex('FilopodiaSegmentationProcess', 1, false);
assert(~isempty(iSeg), 'Run FilopodiaSegmentationProcess (P1) first.');
segDir = MD.processes_{iSeg}.funParams_.OutputDirectory;
iChan = MD.processes_{iSeg}.funParams_.ChannelIndex(1);
vprintf(prm.Verbose, 'EdgeWindows: %s\n  pix %.1f nm, dt %.2f s, %d frames\n', MD.movieDataPath_, pix, dt, nF);

%% 1. body masks -> ExternalSegmentationProcess
maskDir = fullfile(outDir, 'bodyMasks');
if ~exist(maskDir, 'dir'), mkdir(maskDir); end
for t = 1:nF
    f = fullfile(maskDir, sprintf('bodyMask_%04d.tif', t));
    if exist(f, 'file') && ~prm.Overwrite, continue; end
    s = load(fullfile(segDir, sprintf('filoSeg_frame_%04d.mat', t)), 'bodyMask');
    imwrite(uint8(cleanBodyMask(s.bodyMask))*255, f);
end
iExt = findProc(MD, 'ExternalSegmentationProcess', outDir);
if isempty(iExt)
    MD.addProcess(ExternalSegmentationProcess(MD, outDir)); iExt = numel(MD.processes_);
end
pe = MD.processes_{iExt}.funParams_;
pe.ChannelIndex = iChan; pe.InputData = cell(numel(MD.channels_), 1); pe.InputData{iChan} = maskDir;
pe.OutputDirectory = fullfile(outDir, 'externalSegmentation');
MD.processes_{iExt}.setPara(pe);
if ~prm.SkipWindowing, MD.processes_{iExt}.run(); end
vprintf(prm.Verbose, '  masks imported (process %d)\n', iExt);

%% 2. Windowing package
iPkg = [];
for k = 1:numel(MD.packages_)
    if isa(MD.packages_{k}, 'WindowingPackage') && startsWith(MD.packages_{k}.outputDirectory_, outDir)
        iPkg = k;
    end
end
if isempty(iPkg)
    MD.addPackage(WindowingPackage(MD, outDir)); iPkg = numel(MD.packages_);
end
pkg = MD.packages_{iPkg};
for k = 1:3
    if isempty(pkg.processes_{k}), pkg.createDefaultProcess(k); end
end
wPx = max(3, round(prm.WindowSize_um*1000/pix)); dPx = max(3, round(prm.WindowDepth_um*1000/pix));

pp = pkg.processes_{1}.funParams_;               % ProtrusionProcess
pp.ChannelIndex = iChan; pp.SegProcessIndex = iExt;
pp.BatchMode = false;   % BatchMode=true breaks getMovieProtrusion (wtBar undefined inside parfor)
pkg.processes_{1}.setPara(pp);
if ~prm.SkipWindowing, pkg.processes_{1}.run(); end
vprintf(prm.Verbose, '  protrusion done\n');

pw = pkg.processes_{2}.funParams_;               % WindowingProcess
pw.ChannelIndex = iChan; pw.SegProcessIndex = iExt; pw.MethodName = 'ConstantNumber';
pw.ParaSize = wPx; pw.PerpSize = dPx; pw.StartPointPropag = true; pw.BatchMode = true;
pkg.processes_{2}.setPara(pw);
if ~prm.SkipWindowing, pkg.processes_{2}.run(); end
vprintf(prm.Verbose, '  windows done (%d px wide, %d px deep)\n', wPx, dPx);

ps = pkg.processes_{3}.funParams_; ps.BatchMode = true;   % ProtrusionSamplingProcess
pkg.processes_{3}.setPara(ps);
if ~prm.SkipWindowing, pkg.processes_{3}.run(); end
prot = pkg.processes_{3}.loadChannelOutput;
MD.save();
vel = prot.avgNormal;                            % pixels / frame, + = protrusion
nS = size(vel, 1);
vprintf(prm.Verbose, '  protrusion sampled: %d slices\n', nS);

%% 3. traction per window, 4. filopodium tag
% No TFM (e.g. no reference image): edge kinematics and filopodium tags only,
% traction stays NaN.
FF = []; ffFile = fullfile(MD.outputDirectory_, 'TFMPackage', 'forceField', 'forceField.mat');
iF = MD.getProcessIndex('ForceFieldCalculationProcess', 1, false);
if ~exist(ffFile, 'file') && ~isempty(iF)
    ffFile = fullfile(MD.processes_{iF}.funParams_.OutputDirectory, 'forceField.mat');
end
if exist(ffFile, 'file')
    Ff = load(ffFile); if isfield(Ff, 'forceField'), FF = Ff.forceField; end
end
if isempty(FF), vprintf(prm.Verbose, '  no forceField: kinematics only\n'); end
fil = [];
cf = fullfile(FP, 'FilopodiaClassification', 'filoClassification.mat');
if exist(cf, 'file'), C = load(cf, 'filopodia'); fil = C.filopodia; end

nB = prm.NBands;
trac = nan(nS, nF, nB); tracIn = trac; farMed = nan(1, nF); filoTag = false(nS, nF); borderTag = false(nS, nF);
winProc = pkg.processes_{2};
rFilo = prm.FiloRadius_um*1000/pix;
for t = 1:nF
    sg = load(fullfile(segDir, sprintf('filoSeg_frame_%04d.mat', t)), 'bodyMask', 'shaftMask');
    body = sg.bodyMask; [H, W] = size(body);
    hasF = t <= numel(FF) && ~isempty(FF(t).pos);
    if hasF
        p = double(FF(t).pos); v = double(FF(t).vec); g = all(isfinite(v), 2); p = p(g,:); v = v(g,:);
        hasF = size(p,1) >= 10;
    end
    if hasF
        Ix = scatteredInterpolant(p(:,1), p(:,2), v(:,1), 'linear', 'none');
        Iy = scatteredInterpolant(p(:,1), p(:,2), v(:,2), 'linear', 'none');
        [XX, YY] = meshgrid(1:W, 1:H); tx = Ix(XX, YY); ty = Iy(XX, YY);
        % inward normal from the distance transform of the body
        dIn = bwdist(~body); dIn = imgaussfilt(dIn, 2); [gx, gy] = gradient(dIn);
        gn = hypot(gx, gy); gn(gn == 0) = NaN; nx = gx./gn; ny = gy./gn;
        tMag = hypot(tx, ty); tInw = tx.*nx + ty.*ny;
        % far background
        dB = bwdist(body)*pix/1000;
        nearF = imdilate(sg.shaftMask | body, strel('disk', max(1, round(1000/pix))));
        okP = ~nearF; e = 10; okP([1:e end-e+1:end], :) = false; okP(:, [1:e end-e+1:end]) = false;
        li = sub2ind([H W], min(max(round(p(:,2)),1),H), min(max(round(p(:,1)),1),W));
        far = dB(li) > prm.FarDist_um & okP(li);
        if any(far), farMed(t) = median(hypot(v(far,1), v(far,2))); end
    end
    % windows of this frame
    try, win = winProc.loadChannelOutput(t); catch, continue; end
    ns = min(nS, numel(win));
    if hasF
        allIn = true(H, W);
        sM = sampleImageWindows(win, tMag, allIn); sI = sampleImageWindows(win, tInw, allIn);
        % sampleImageWindows returns nSlices x nBands
        ns = min(nS, size(sM.avg, 1)); nb = min(nB, size(sM.avg, 2));
        trac(1:ns, t, 1:nb) = reshape(sM.avg(1:ns, 1:nb), [ns 1 nb]);
        tracIn(1:ns, t, 1:nb) = reshape(sI.avg(1:ns, 1:nb), [ns 1 nb]);
    end
    % filopodium bases in this frame
    B = zeros(0, 2);
    for k = 1:numel(fil)
        j = find(fil(k).frames == t, 1);
        if ~isempty(j) && all(isfinite(fil(k).basePos(j,:))), B(end+1,:) = double(fil(k).basePos(j,:)); end %#ok<AGROW>
    end
    for s = 1:min(ns, numel(win))
        if isempty(win{s}) || isempty(win{s}{1}), continue; end
        c = win{s}{1}{end}; if size(c,1) == 2 && size(c,2) ~= 2, c = c'; end
        % window edge on the image border (cleared ring) is not a cell edge
        borderTag(s, t) = any(c(:,1) <= 3 | c(:,2) <= 3 | c(:,1) >= W-2 | c(:,2) >= H-2);
        if ~isempty(B)
            filoTag(s, t) = any(min(pdist2(B, c), [], 2) <= rFilo);
        end
    end
end
vel(borderTag(:, 1:size(vel,2))) = NaN;

E = struct('vel_pxpf', vel, 'vel_nmps', vel*pix/dt, 'trac', trac, 'tracIn', tracIn, ...
    'farMed', farMed, 'filoTag', filoTag, 'borderTag', borderTag, 'dt', dt, 'pix', pix, 'nFrames', nF, ...
    'windowPx', [wPx dPx], 'params', prm, 'moviePath', MD.movieDataPath_, ...
    'hasForce', ~isempty(FF), 'created', datestr(now, 'yyyy-mm-dd HH:MM'));
save(outFile, 'E', '-v7.3');
vprintf(prm.Verbose, '  saved %s\n', outFile);
end

function m = cleanBodyMask(m)
% One object with a closed outline: largest component, holes filled, and the
% outermost pixel ring cleared so a cell touching the image border still has a
% closed contour (windows on that artificial edge are flagged as border later).
m = logical(m);
m([1 end], :) = false; m(:, [1 end]) = false;
m = imfill(m, 'holes');
cc = bwconncomp(m);
if cc.NumObjects > 1
    [~, k] = max(cellfun(@numel, cc.PixelIdxList));
    m = false(size(m)); m(cc.PixelIdxList{k}) = true;
end
end

function i = findProc(MD, cls, outDir)
i = [];
for k = 1:numel(MD.processes_)
    pr = MD.processes_{k};
    if isa(pr, cls) && isfield(pr.funParams_, 'OutputDirectory') && startsWith(pr.funParams_.OutputDirectory, outDir)
        i = k;
    end
end
end

function vprintf(v, varargin)
if v, fprintf(varargin{:}); end
end
