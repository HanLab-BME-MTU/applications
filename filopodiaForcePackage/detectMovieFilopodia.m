function detectMovieFilopodia(movieData)
%DETECTMOVIEFILOPODIA  Process 2 wrapper. Detect talin adhesions.
%
% Two modes (DetectMode):
%   'all' (default for multi-frame movies): detect EVERY talin adhesion
%       punctum near the cell edge as a point feature, without deciding which
%       is a tip. All adhesions (tip + shaft + base) go into a u-track-ready
%       movieInfo so that nothing is pre-selected and tip adhesions cannot be
%       underestimated. Tip/base/shaft roles are assigned AFTER tracking
%       (Process 4) from the tracked adhesions.
%   'tip' (default for single-frame movies): for a standalone frame with no
%       tracking, pick one tip adhesion per filopodium and trace its shaft to
%       the body (legacy behavior), so filopodia can be compared directly.
%   'morph': morphology-based detection (detectFilopodiaMorph). Filopodia are
%       found as oriented steerable ridges leaving the cell, WITHOUT needing a
%       talin punctum; the feature that is tracked is the true tip of each
%       traced filopodium (it moves when the filopodium extends or retracts).
%       Use for movies whose talin image has few or dim puncta. The output is
%       in the same format as 'all' (adhesionInfo + movieInfo, one entry per
%       tip) plus morphInfo{frame} with base, tip and path of every
%       filopodium, which P4 uses directly as the shaft. Detector parameters
%       can be overridden with the struct funParams.Morph.
%
% Frames run in parallel (parfor) with a progress bar.
% Sangyoon J. Han / 2026

%% process & params
iProc = movieData.getProcessIndex('FilopodiaDetectionProcess', 1, 0);
assert(~isempty(iProc), 'No FilopodiaDetectionProcess found.');
proc = movieData.processes_{iProc};
p = parseProcessParams(proc);
iChan = p.ChannelIndex;

% resolve detect mode
mode = lower(p.DetectMode);
if strcmp(mode,'auto'), if movieData.nFrames_ > 1, mode = 'all'; else, mode = 'tip'; end; end

% locate P1 output
iSeg = p.SegProcessIndex;
if isempty(iSeg), iSeg = movieData.getProcessIndex('FilopodiaSegmentationProcess', 1, 0); end
assert(~isempty(iSeg), 'FilopodiaSegmentationProcess must be run first.');
segProc   = movieData.processes_{iSeg};
segOutDir = segProc.funParams_.OutputDirectory;
assert(exist(segOutDir, 'dir') == 7, 'P1 output dir not found: %s', segOutDir);

segFiles  = dir(fullfile(segOutDir, 'filoSeg_frame_*.mat'));
segFrames = cellfun(@(n) sscanf(n, 'filoSeg_frame_%d.mat'), {segFiles.name});
frames = p.ProcessFrames; if isempty(frames), frames = 1:movieData.nFrames_; end
frames = intersect(frames, segFrames);
assert(~isempty(frames), 'No frames have P1 output. Run P1 first.');

sigma = p.PSFsigma;
psArgs = {'Alpha', p.Alpha};
if ~isempty(p.ConfRadius), psArgs = [psArgs, {'ConfRadius', p.ConfRadius}]; end
if ~isempty(p.WindowSize), psArgs = [psArgs, {'WindowSize', p.WindowSize}]; end

%% I/O
inFilePaths = cell(1, numel(movieData.channels_));
inFilePaths{1, iChan} = segOutDir;
proc.setInFilePaths(inFilePaths);
outDir = p.OutputDirectory; mkdirRobust(outDir);
outFile = fullfile(outDir, 'filoDetection.mat');
outFilePaths = cell(1, numel(movieData.channels_));
outFilePaths{1, iChan} = outFile;
proc.setOutFilePaths(outFilePaths);

%% preload images (avoid BioFormatsReader contention in parfor)
nF = movieData.nFrames_;  nProc = numel(frames);
chan = movieData.channels_(iChan);
fprintf('Detection mode: %s.  Loading %d frames...\n', mode, nProc);
imgs = cell(1, nProc);
for k = 1:nProc, imgs{k} = loadFilopodiaImage(movieData, iChan, frames(k)); end   % bead bleed-through removed

progressText(0, 'Filopodia detection', 'Filopodia detection');
dq = parallel.pool.DataQueue;
afterEach(dq, @(~) progressTick(nProc));

adhCell  = cell(1, nProc);     % all-adhesion mode output
filoCell = cell(1, nProc);     % tip mode output
miCell   = cell(1, nProc);
morphCell = cell(1, nProc);    % morph mode: per-frame filopodia (base, tip, path)
punctaCell = cell(1, nProc);   % morph mode: talin puncta (not tracked; P4 assigns them to shafts)

parfor k = 1:nProc
    t = frames(k);
    img = imgs{k};
    s = loadSegFrame(fullfile(segOutDir, sprintf('filoSeg_frame_%04d.mat', t)));
    if strcmp(mode,'morph')
        [adh, mi, fm, pn] = detectMorphFrame(img, s, p, t, sigma, psArgs);
        adhCell{k} = adh;  miCell{k} = mi;  morphCell{k} = fm;  punctaCell{k} = pn;
    elseif strcmp(mode,'all')
        [adh, mi] = detectAdhesionsAll(img, s.bodyMask, s.res, s.shaftMask, sigma, psArgs, p, t);
        adhCell{k} = adh;  miCell{k} = mi;
    else
        [fi, mi] = detectTips(img, s.bodyMask, s.res, s.theta, sigma, psArgs, p, t);
        filoCell{k} = fi;  miCell{k} = mi;
    end
    send(dq, 1);
end

%% assemble outputs indexed by absolute frame
movieInfo(1:nF) = struct('xCoord', [], 'yCoord', [], 'amp', []);
for k = 1:nProc
    if ~isempty(miCell{k}), movieInfo(frames(k)) = miCell{k}; end
end

if any(strcmp(mode,{'all','morph'}))
    adhesionInfo = cell(1, nF); morphInfo = cell(1, nF); punctaInfo = cell(1, nF);
    for k = 1:nProc
        adhesionInfo{frames(k)} = adhCell{k}; morphInfo{frames(k)} = morphCell{k}; punctaInfo{frames(k)} = punctaCell{k};
    end
    % 'morph' output has the 'all' format (P3 to P6 read it unchanged);
    % tipSource tells P4 that morphInfo holds the shaft of every tip.
    detectMode = 'all';
    if strcmp(mode,'morph'), tipSource = 'morph'; else, tipSource = 'punctum'; end
    save(outFile, 'movieInfo', 'adhesionInfo', 'detectMode', 'tipSource', 'morphInfo', 'punctaInfo', '-v7.3');
    if strcmp(mode,'morph')
        nPer = cellfun(@numel, morphCell);
        fprintf('Morphology detection: %d filopodia per frame (median; range %d to %d).\n', round(median(nPer)), min(nPer), max(nPer));
    end
else
    filoInfo = cell(1, nF);
    for k = 1:nProc, filoInfo{frames(k)} = filoCell{k}; end
    detectMode = 'tip';
    save(outFile, 'movieInfo', 'filoInfo', 'detectMode', '-v7.3');
end

progressText(1, 'Filopodia detection');
fprintf('Filopodia detection done (mode=%s). Frames: %s\n', mode, mat2str(frames));
end

% ===================================================================
function v = getfielddef(s, name, default)
% Return s.(name) if it exists, otherwise default. Lets old funParams run.
if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = default; end
end

% ===================================================================
function s = loadSegFrame(fname)
% Isolate load() in a function so it is safe inside the parfor body
% regardless of MATLAB transparency analysis.
s = load(fname);
end

% ===================================================================
function progressTick(N)
persistent c
if isempty(c), c = 0; end
c = c + 1;
progressText(c / N, 'Filopodia detection');
if c >= N, c = []; end
end

% ===================================================================
function [adh, mi, fm, pn] = detectMorphFrame(img, s, p, t, sigma, psArgs)
% Morphology mode: filopodia from detectFilopodiaMorph; one feature per
% filopodium at its tip, in the same adhesionInfo/movieInfo format as 'all'.
% Talin puncta are detected as well (pn, same struct format) but are NOT
% tracked: P4 assigns those lying on a filopodium's path as shaft adhesions.
adh = struct('pos',{}, 'amp',{}, 'dist',{}, 'res',{}, 'source',{}, 'frame',{});
pn  = adh;
mi  = struct('xCoord', [], 'yCoord', [], 'amp', []);
[Hq, Wq] = size(s.bodyMask);
sdq = bwdist(s.bodyMask) - bwdist(~s.bodyMask);
pstruct = pointSourceDetection(img, sigma, psArgs{:});
if ~isempty(pstruct) && ~isempty(pstruct.x)
    qx = pstruct.x(:); qy = pstruct.y(:); qa = pstruct.A(:);
    rq = sub2ind([Hq Wq], min(max(round(qy),1),Hq), min(max(round(qx),1),Wq));
    kq = find(sdq(rq) >= -getfielddef(p,'BaseInsideBand',4) & sdq(rq) <= getfielddef(p,'TipMaxDistFromBody',130));
    for i = 1:numel(kq)
        pn(i).pos = [qx(kq(i)) qy(kq(i))]; pn(i).amp = double(qa(kq(i)));
        pn(i).dist = double(sdq(rq(kq(i)))); pn(i).res = NaN; pn(i).source = 1; pn(i).frame = t;
    end
end
res = []; theta = [];
if isfield(s,'res'), res = s.res; end
if isfield(s,'theta'), theta = s.theta; end
fm = detectFilopodiaMorph(img, s.bodyMask, getfielddef(p,'Morph',struct()), res, theta);
n = numel(fm);
if n == 0, return; end
[H, W] = size(s.bodyMask);
sd = bwdist(s.bodyMask) - bwdist(~s.bodyMask);
tips = cat(1, fm.tipPos);
rc = sub2ind([H W], min(max(round(tips(:,2)),1),H), min(max(round(tips(:,1)),1),W));
amp = double(img(rc)); amp = amp(:);
for i = 1:n
    adh(i).pos = tips(i,:); adh(i).amp = amp(i);
    adh(i).dist = double(sd(rc(i)));
    if isempty(res), adh(i).res = NaN; else, adh(i).res = double(res(rc(i))); end
    adh(i).source = 3;            % 3 = morphology tip
    adh(i).frame = t;
end
mi.xCoord = [tips(:,1), zeros(n,1)];
mi.yCoord = [tips(:,2), zeros(n,1)];
mi.amp    = [amp, zeros(n,1)];
end

% ===================================================================
function [adh, mi] = detectAdhesionsAll(img, bodyMask, res, shaftMask, sigma, psArgs, p, t)
% Detect ALL talin adhesion puncta near the cell edge as point features,
% then augment with ridge-tip candidates (distal ends of the body-connected
% steerable ridge) so that dim tip adhesions missed by pointSourceDetection
% are still seeded for tracking.
adh = struct('pos',{}, 'amp',{}, 'dist',{}, 'res',{}, 'source',{}, 'frame',{});
mi  = struct('xCoord', [], 'yCoord', [], 'amp', []);
[H, W] = size(bodyMask);

% signed distance to body edge: + outside, - inside
sd = bwdist(bodyMask) - bwdist(~bodyMask);

% --- (1) bright talin puncta ---
px = []; py = []; pa = [];
pstruct = pointSourceDetection(img, sigma, psArgs{:});
if ~isempty(pstruct) && ~isempty(pstruct.x)
    px = pstruct.x(:); py = pstruct.y(:); pa = pstruct.A(:);
    baseIn = getfielddef(p,'BaseInsideBand', 4);
    tipMax = getfielddef(p,'TipMaxDistFromBody', 130);
    rc = sub2ind([H W], min(max(round(py),1),H), min(max(round(px),1),W));
    keep = (sd(rc) >= -baseIn) & (sd(rc) <= tipMax);
    px = px(keep); py = py(keep); pa = pa(keep);
end

% --- (2) ridge-tip candidates from the main (body-connected) shaftMask ---
% Read params defensively so an older funParams (missing these fields) still runs.
useRidge = ~isfield(p,'UseRidgeTips')      || p.UseRidgeTips;
minRidge = getfielddef(p,'MinRidgeArea',       15);
minReach = getfielddef(p,'RidgeTipMinReach',    6);
minBranch= getfielddef(p,'RidgeTipMinBranch',  12);
gapBridge= getfielddef(p,'RidgeTipGapBridge',   4);
mergeR   = getfielddef(p,'RidgeTipMergeRadius', 5);
dedupR   = getfielddef(p,'RidgeTipDedupRadius', 5);
rtx = []; rty = [];
if useRidge && ~isempty(shaftMask) && any(shaftMask(:))
    % distal endpoints of every ridge branch (multiple tips per component)
    rt = filopodiaRidgeTips(bodyMask, shaftMask, minRidge, minBranch, minReach, gapBridge, mergeR);
    if ~isempty(rt), rtx = rt(:,1); rty = rt(:,2); end
    % drop ridge tips that duplicate an existing punctum (within dedup radius)
    if ~isempty(rtx) && ~isempty(px)
        keepR = true(numel(rtx),1);
        for i = 1:numel(rtx)
            if min((px-rtx(i)).^2 + (py-rty(i)).^2) < dedupR^2
                keepR(i) = false;
            end
        end
        rtx = rtx(keepR); rty = rty(keepR);
    end
end

% --- combine puncta + ridge tips ---
allx = [px; rtx]; ally = [py; rty];
src  = [ones(numel(px),1); 2*ones(numel(rtx),1)];   % 1=punctum, 2=ridge tip
if isempty(allx), return; end
rcA = sub2ind([H W], min(max(round(ally),1),H), min(max(round(allx),1),W));
amp = [pa; img(rcA(numel(px)+1:end))];               % ridge tips: raw intensity as amp
dk  = sd(rcA);
rk  = res(rcA);

n = numel(allx);
for i = 1:n
    adh(i).pos = [allx(i), ally(i)]; adh(i).amp = amp(i);
    adh(i).dist = dk(i); adh(i).res = rk(i);
    adh(i).source = src(i); adh(i).frame = t;
end
mi.xCoord = [allx, zeros(n,1)];
mi.yCoord = [ally, zeros(n,1)];
mi.amp    = [amp,  zeros(n,1)];
end

% ===================================================================
function [fi, mi] = detectTips(img, bodyMask, res, theta, sigma, psArgs, p, t)
% Single-frame mode: one tip adhesion per filopodium + shaft trace to body.
fi = struct('tipPos',{}, 'tipAmp',{}, 'basePos',{}, 'baseAmp',{}, ...
    'centerline',{}, 'arc',{}, 'length',{}, 'shaftMeanInt',{}, 'frame',{});
mi = struct('xCoord', [], 'yCoord', [], 'amp', []);
[H, W] = size(bodyMask);

pstruct = pointSourceDetection(img, sigma, psArgs{:});
if isempty(pstruct) || isempty(pstruct.x), return; end
px = pstruct.x(:); py = pstruct.y(:); pa = pstruct.A(:);

rc = sub2ind([H W], min(max(round(py),1),H), min(max(round(px),1),W));
inBody  = bodyMask(rc);
distOut = bwdist(bodyMask);
dPt = distOut(rc);
isTip = (~inBody) & (dPt > p.BaseSearchBand) & (dPt <= p.TipMaxDistFromBody);
if ~any(isTip), return; end
tipXY = [px(isTip), py(isTip)];  tipA = pa(isTip);  tipD = dPt(isTip);

[~, ord] = sort(tipD, 'descend');
tipXY = tipXY(ord,:); tipA = tipA(ord); tipD = tipD(ord);
blockedMask = false(H, W);
absR = max(1, round(p.ShaftAbsorbRadius));

for it = 1:size(tipXY, 1)
    tcol = min(max(round(tipXY(it,1)),1),W);
    trow = min(max(round(tipXY(it,2)),1),H);
    if blockedMask(trow, tcol), continue; end
    Rhint = tipD(it) * 1.8 + 15;
    [cl, arc, len, basePos, ok] = traceFilopodiaToBody(res, theta, ...
        bodyMask, tipXY(it,:), p, blockedMask, Rhint);
    if ~ok || len < p.MinFiloLength, continue; end
    idxLine = sub2ind([H W], min(max(round(cl(:,2)),1),H), min(max(round(cl(:,1)),1),W));
    nPts = size(cl,1);
    keepFrom = max(1, round((1 - p.CarveDistalFrac) * nPts));
    carve = false(H, W); carve(idxLine(keepFrom:end)) = true;
    if absR > 0, carve = imdilate(carve, strel('disk', absR)); end
    blockedMask = blockedMask | carve;
    bpx = min(max(round(basePos(1)),1),W); bpy = min(max(round(basePos(2)),1),H);
    e = numel(fi) + 1;
    fi(e).tipPos = tipXY(it,:); fi(e).tipAmp = tipA(it);
    fi(e).basePos = basePos;    fi(e).baseAmp = img(bpy, bpx);
    fi(e).centerline = cl; fi(e).arc = arc;
    fi(e).length = len;   fi(e).shaftMeanInt = mean(img(idxLine));
    fi(e).frame = t;
end
if ~isempty(fi)
    tips = cat(1, fi.tipPos);
    mi.xCoord = [tips(:,1), zeros(size(tips,1),1)];
    mi.yCoord = [tips(:,2), zeros(size(tips,1),1)];
    mi.amp    = [cat(1,fi.tipAmp), zeros(numel(fi),1)];
end
end
