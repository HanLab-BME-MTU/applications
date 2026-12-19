function classifyMovieFilopodia(movieData)
%CLASSIFYMOVIEFILOPODIA  Process 4. Assemble filopodia with temporally
%consistent directions.
%
% Steps:
%   1. Per-frame shaft tracing with traceFilopodiaShafts (the same function the
%      P4 settings preview calls): steerable-ridge-guided geodesic path from
%      each tip to the body (follows curved shafts, no edge-normal gate),
%      scored straight-ray fallback.
%   2. Persistent base: each filopodium keeps ONE base for its whole life (the
%      site supported by most frames), which only follows the motion of the
%      cell edge; curved paths are kept only if they end at that base.
%   3. Merge: tip tracks lying on a longer filopodium's shaft (several tips
%      detected on one filopodium) are merged into it and counted as shaft
%      adhesions.
%   4. Assembly: base(t), L(t) = arc length of the shaft path, shaft adhesions.
% Sangyoon J. Han / 2026

%% process & params
iProc = movieData.getProcessIndex('FilopodiaClassificationProcess', 1, 0);
assert(~isempty(iProc), 'No FilopodiaClassificationProcess found.');
proc = movieData.processes_{iProc};
p = parseProcessParams(proc);
iChan = p.ChannelIndex;

iSeg = p.SegProcessIndex; if isempty(iSeg), iSeg = movieData.getProcessIndex('FilopodiaSegmentationProcess',1,0); end
iDet = p.DetProcessIndex; if isempty(iDet), iDet = movieData.getProcessIndex('FilopodiaDetectionProcess',1,0); end
iTrk = p.TrkProcessIndex; if isempty(iTrk), iTrk = movieData.getProcessIndex('FilopodiaTrackingProcess',1,0); end
assert(~isempty(iSeg)&&~isempty(iDet)&&~isempty(iTrk), 'Processes 1-3 must be run first.');
segProc = movieData.processes_{iSeg};
detProc = movieData.processes_{iDet};
trkProc = movieData.processes_{iTrk};
segOutDir = segProc.funParams_.OutputDirectory;

detFile = detProc.outFilePaths_{1,iChan};
if isempty(detFile)||exist(detFile,'file')~=2, detFile = fullfile(detProc.funParams_.OutputDirectory,'filoDetection.mat'); end
srcMode0 = lower(getfielddef(p,'FilopodiaSource','punctum'));
if exist(detFile,'file')==2 && ismember('adhesionInfo', who('-file', detFile))
    Sdet = load(detFile,'adhesionInfo'); adhesionInfo = Sdet.adhesionInfo;
elseif any(strcmp(srcMode0,{'morph','path'}))
    % morph filopodia do not need P2; its puncta are only used as shaft adhesions
    adhesionInfo = {};
    warning('FilopodiaClassification:noAdhesionInfo', ...
        ['The P2 output of this movie has no adhesionInfo (P2 was run in ''tip'' mode or with an older version). ' ...
         'Filopodia are detected anyway (morph), but they will have NO shaft adhesions. Force-run P2 (DetectMode auto) to get them.']);
else
    error('FilopodiaClassification:noAdhesionInfo', ...
        ['The P2 output of this movie has no adhesionInfo (P2 was run in ''tip'' mode or with an older version). ' ...
         'Force-run P2 (DetectMode auto or all) and P3, then run P4 again.']);
end
% FilopodiaSource:
%   'punctum' (default): a filopodium is a tracked talin punctum (P2/P3) that
%       qualifies as a tip; its shaft is traced from the tip to the body.
%   'morph': filopodia are detected here, in every frame, from the P1
%       steerable ridge response (detectFilopodiaMorph; no punctum needed) and
%       linked over time by their base. P2/P3 are unchanged: their talin
%       puncta are then only the ADHESIONS, assigned to the filopodia they
%       lie on (shaft adhesions).
%   'hybrid': both. Morph filopodia AND tracked punctum tips, each traced its
%       own way, then merged by the usual rule (a tip lying on a longer
%       filopodium's shaft belongs to it). Recovers filopodia whose shaft is
%       too dim for the ridge detector but whose tip adhesion is bright, and
%       lengthens a morph stub to the tip punctum beyond it.
srcMode  = lower(getfielddef(p,'FilopodiaSource','punctum'));
isMorph  = any(strcmp(srcMode,{'morph','hybrid'}));
isHybrid = strcmp(srcMode,'hybrid');
%   'path': a filopodium is a PATH WITH A LIFETIME (buildFilopodiaPathTracks):
%       detected once per ~10 s window on time-averaged ridge maps, linked by
%       path overlap, glued and anchored by the P3 punctum tracks lying on it,
%       and read in every frame along the path (base = edge crossing, tip =
%       end of the ridge, never short of the most distal tracked punctum).
isPath   = strcmp(srcMode,'path');
pathX    = [];
morphInfo = {};
shaftSrc = adhesionInfo;          % puncta that can be assigned to shafts

trkFile = trkProc.outFilePaths_{1,iChan};
if isempty(trkFile)||exist(trkFile,'file')~=2, trkFile = fullfile(trkProc.funParams_.OutputDirectory,'filoTracks.mat'); end
trkVars = {}; if exist(trkFile,'file')==2, trkVars = who('-file', trkFile); end
if all(ismember({'adhesionTracks','tracksFinal'}, trkVars))
    Strk = load(trkFile,'adhesionTracks','tracksFinal');
    adhesionTracks = Strk.adhesionTracks; tracksFinalAll = Strk.tracksFinal;
elseif any(strcmp(srcMode0,{'morph','path'}))
    % morph filopodia are linked here, P3 tracks are not needed (path source: without them every filopodium is grade B)
    adhesionTracks = struct('trackId',{},'frames',{},'featIdx',{},'pos',{},'dist',{}); tracksFinalAll = [];
    fprintf('No usable P3 tracks for this movie; not needed for the morph source.\n');
else
    error('FilopodiaClassification:noTracks', 'P3 output (adhesionTracks) not found. Force-run P2 and P3, then run P4 again.');
end

%% I/O
inFilePaths = cell(1,numel(movieData.channels_)); inFilePaths{1,iChan} = trkFile;
proc.setInFilePaths(inFilePaths);
outDir = p.OutputDirectory; mkdirRobust(outDir);
outFile = fullfile(outDir,'filoClassification.mat');
outFilePaths = cell(1,numel(movieData.channels_)); outFilePaths{1,iChan} = outFile;
proc.setOutFilePaths(outFilePaths);

%% preload P1 maps
nF = movieData.nFrames_;
bodyByFrame  = cell(1,nF); thetaByFrame = cell(1,nF);
distByFrame  = cell(1,nF); resByFrame   = cell(1,nF);
shaftByFrame_ = cell(1,nF);   % P1 shaftMask (ridge binary)
nearRidgeByFrame = cell(1,nF); % shaftMask dilated by SupportTol (ridge evidence)
supSE = strel('disk',max(0,round(getfielddef(p,'SupportTol',2))));
for t = 1:nF
    fn = fullfile(segOutDir,sprintf('filoSeg_frame_%04d.mat',t));
    if exist(fn,'file')~=2, continue; end
    s = load(fn,'bodyMask','theta','res','shaftMask');
    bodyByFrame{t}=s.bodyMask; thetaByFrame{t}=s.theta;
    distByFrame{t}=bwdist(s.bodyMask); resByFrame{t}=s.res;
    if isfield(s,'shaftMask')
        shaftByFrame_{t} = s.shaftMask & ~s.bodyMask;
    else
        % fallback: threshold res at median+1*mad
        rv = s.res(~s.bodyMask); thr = median(rv)+1.4826*mad(rv,1);
        shaftByFrame_{t} = s.res > thr & ~s.bodyMask;
    end
    nearRidgeByFrame{t} = imdilate(shaftByFrame_{t}, supSE);
end

%% morph source: detect filopodia per frame and link them over time
fromMorph = false(1, numel(adhesionTracks));   % per track: morph filopodium (true) or tracked punctum (false)
if isPath
    [adhesionTracks, pathX, shaftSrc] = buildFilopodiaPathTracks(movieData, segOutDir, p, nF, ...
        bodyByFrame, resByFrame, thetaByFrame, distByFrame, adhesionTracks);
    fromMorph = true(1, numel(adhesionTracks));
    tracksFinalAll = tracksFinalAll([]);
end
if isMorph
    punctaTracks = adhesionTracks;
    [adhesionTracks, morphInfo] = morphDetectAndLink(movieData, iChan, segOutDir, p, nF, distByFrame);
    fromMorph = true(1, numel(adhesionTracks));
    if isHybrid
        % append the P3 punctum tracks (same fields; ids offset so they stay unique)
        nM = numel(adhesionTracks);
        for i = 1:numel(punctaTracks)
            adhesionTracks(nM+i).trackId = 100000 + punctaTracks(i).trackId;
            adhesionTracks(nM+i).frames  = punctaTracks(i).frames;
            adhesionTracks(nM+i).featIdx = punctaTracks(i).featIdx;
            adhesionTracks(nM+i).pos     = double(punctaTracks(i).pos);
            adhesionTracks(nM+i).dist    = double(punctaTracks(i).dist);
        end
        fromMorph = [true(1,nM), false(1,numel(punctaTracks))];
        fprintf('Hybrid source: %d morph filopodium tracks + %d punctum tracks.\n', nM, numel(punctaTracks));
    end
    tracksFinalAll = tracksFinalAll([]);     % u-track tracks are puncta, not filopodia: no tip-track overlay
end

%% tip eligibility
nTr = numel(adhesionTracks);
% Minimum tip lifetime is set in SECONDS (MinTipLifetime_s) so that movies
% acquired at different frame intervals are filtered alike; at least 3 frames
% are always required. Legacy MinTipLifetime (frames) is used only if the
% seconds value is absent.
dtLife = movieData.timeInterval_; if isempty(dtLife) || dtLife <= 0, dtLife = 1; end
minLife_s = getfielddef(p,'MinTipLifetime_s',[]);
if ~isempty(minLife_s) && minLife_s > 0
    minLife = max(3, ceil(minLife_s/dtLife));
    fprintf('Min tip lifetime: %.1f s requested -> %d frames at %.2f s/frame (%.1f s effective).\n', ...
        minLife_s, minLife, dtLife, minLife*dtLife);
    if minLife*dtLife > 1.25*minLife_s
        warning('FilopodiaClassification:lifetimeFloor', ...
            'Frame interval %.2f s: the 3-frame floor makes the effective minimum lifetime %.1f s (> %.1f s requested).', ...
            dtLife, minLife*dtLife, minLife_s);
    end
else
    minLife = getfielddef(p,'MinTipLifetime',5);
end
linFrac   = getfielddef(p,'MinLinearFrac',0.85);
minSpread = getfielddef(p,'MinTrajSpread',3);
minTipDist= getfielddef(p,'MinTipDist',6);
tipEligible = false(1,nTr); nShortLife = 0; nNearBody = 0;
for i = 1:nTr
    tr = adhesionTracks(i);
    if numel(tr.frames)<minLife, nShortLife = nShortLife + 1; continue; end
    if max(tr.dist)<minTipDist, nNearBody = nNearBody + 1; continue; end
    P2 = tr.pos-mean(tr.pos,1);
    ev = sort(eig((P2'*P2)/max(1,size(P2,1)-1)),'descend');
    % (the straight-trajectory test is for punctum tips; a path-source tip is
    % the end of a ridge and needs no such test)
    if isPath || sqrt(sum(ev))<minSpread || ev(1)/max(sum(ev),eps)>=linFrac
        tipEligible(i) = true;
    end
end
tipIdx = find(tipEligible);
tipTracks = adhesionTracks(tipIdx);
fprintf('Tip eligibility: %d of %d tracks; %d shorter than %d frames, %d never farther than %g px from the cell (MinTipDist)\n', ...
    numel(tipIdx), nTr, nShortLife, minLife, nNearBody, minTipDist);

%% adhesionInfo coverage (P2 may cover fewer frames than the movie)
nAdhF = numel(shaftSrc);
if nAdhF < nF
    warning('FilopodiaClassification:frameMismatch', ...
        'adhesion list has %d frames but movie has %d; using %d.', nAdhF, nF, nAdhF);
end

%% PASS A: per-frame shaft tracing (shared with the preview)
% traceFilopodiaShafts follows the P1 steerable ridge corridor to the body
% (curved shafts, no edge-normal assumption) and falls back to a scored
% straight ray. Tip merging is done at track level below, so it is off here.
nTip = numel(tipTracks);
pw = p; pw.MergeTips = false;
obs = cell(1,nF);                      % frame -> [tipIdx j]
for f = 1:nTip
    for j = 1:numel(tipTracks(f).frames)
        t = tipTracks(f).frames(j);
        if t>=1 && t<=nF, obs{t}(end+1,:) = [f j]; end %#ok<AGROW>
    end
end
tr1 = repmat({[]},1,nTip);             % per tip: struct array over its frames
for f = 1:nTip, tr1{f} = repmat(struct('ok',false,'path',[],'L',NaN,'ang',NaN,'mode','none','support',NaN), numel(tipTracks(f).frames),1); end
tipFromMorph = fromMorph(tipIdx);
if isPath
    % shafts come ready from the path builder: nothing is traced per frame
    for f = 1:nTip
        g = tipIdx(f);
        for j = 1:numel(tipTracks(f).frames)
            Pj = pathX(g).paths{j};
            mdj = 'kymo'; if pathX(g).filled(j), mdj = 'kymofill'; end      % kymofill = end interpolated in time
            tr1{f}(j) = struct('ok',true,'path',Pj,'L',sum(hypot(diff(Pj(:,1)), diff(Pj(:,2)))), ...
                'ang',atan2(Pj(end,2)-Pj(1,2), Pj(end,1)-Pj(1,1)),'mode',mdj,'support',NaN);
        end
    end
    obs = cell(1,nF);
end
if isMorph, fprintf('Morph source: shafts of morph filopodia are their per-frame traces.\n'); end
fprintf('Pass A: tracing shafts for %d tip tracks over %d frames...\n', nTip, nF);
progressText(0,'Pass A: shaft tracing','Filopodia P4 pass A');
for t = 1:nF
    if ~isempty(obs{t}) && ~isempty(bodyByFrame{t})
        xy = zeros(size(obs{t},1),2);  % double
        for q = 1:size(obs{t},1), xy(q,:) = double(tipTracks(obs{t}(q,1)).pos(obs{t}(q,2),:)); end
        isM = tipFromMorph(obs{t}(:,1)); isM = isM(:);
        if any(isM)
            % morph tracks: shaft = the filopodium traced in this frame (path
            % stored base -> tip; P4 paths run tip -> base). Frames where the
            % track was gap-closed have no detection and get the persistent
            % base below.
            fm = []; if t <= numel(morphInfo), fm = morphInfo{t}; end
            if ~isempty(fm)
                mt = cat(1, fm.tipPos);
                for q = find(isM)'
                    [dm, km] = min(hypot(mt(:,1)-xy(q,1), mt(:,2)-xy(q,2)));
                    if dm > 2, continue; end
                    Pm = flipud(double(fm(km).path));
                    tr1{obs{t}(q,1)}(obs{t}(q,2)) = struct('ok',true,'path',Pm,'L',double(fm(km).L), ...
                        'ang',atan2(Pm(end,2)-Pm(1,2), Pm(end,1)-Pm(1,1)),'mode','morph','support',NaN);
                end
            end
        end
        qp = find(~isM)';
        if ~isempty(qp)
            % punctum tracks: shaft traced from the tip to the body
            o = traceFilopodiaShafts(xy(qp,:), bodyByFrame{t}, thetaByFrame{t}, resByFrame{t}, shaftByFrame_{t}, pw);
            for a = 1:numel(qp)
                q = qp(a);
                tr1{obs{t}(q,1)}(obs{t}(q,2)) = struct('ok',o(a).ok,'path',o(a).path,'L',o(a).L,'ang',o(a).ang,'mode',o(a).mode,'support',NaN);
            end
        end
    end
    progressText(t/nF,'Pass A: shaft tracing');
end

%% temporal consistency: ONE persistent base per filopodium
% Per-frame tracing is independent, so the same filopodium can attach to one
% site of the cell edge in one frame and to another in the next. A real base
% does not hop, so each track gets a single base that is kept for its whole
% life:
%   1. SEED: among the traced frames, the base position supported by the most
%      frames (within BaseJumpTol) is the filopodium's base; the frame at the
%      center of that cluster is the seed.
%   2. PROPAGATE forward and backward in time from the seed: the base at the
%      next frame is the previous base snapped to the nearest cell-edge pixel
%      of that frame (search radius 3*BaseJumpTol). The base therefore moves
%      only as the edge itself moves and can never jump to another site.
%   3. SHAFT: consistent shape over the whole life (all curved or all
%      straight), see CONSISTENT SHAPE below.
bTol   = getfielddef(p,'BaseJumpTol',6);
rFrac  = getfielddef(p,'RidgeTrackFrac',0.5);
maxLen = getfielddef(p,'MaxShaftLen',200);
minTipD= getfielddef(p,'MinTipDist',6);
nRebased = 0;
for f = 1:nTip
    if isPath, continue; end          % path source: base and shape are already consistent by construction
    T = tr1{f}; okj = find([T.ok]); okj = okj(:); n = numel(okj);
    if n < 2, continue; end
    B = zeros(n,2);
    for q = 1:n, B(q,:) = double(T(okj(q)).path(end,:)); end
    % seed = base with the most traced frames within bTol (ties: closest to the cluster median)
    D = hypot(B(:,1) - B(:,1)', B(:,2) - B(:,2)');
    cnt = sum(D <= bTol, 2);
    cand = find(cnt == max(cnt));
    med = median(B(D(cand(1),:) <= bTol, :), 1);
    [~,ii] = min(hypot(B(cand,1)-med(1), B(cand,2)-med(2)));
    seedQ = cand(ii); jSeed = okj(seedQ);
    nAll = numel(T);
    baseJ = nan(nAll,2); baseJ(jSeed,:) = B(seedQ,:);
    order = [jSeed+1:nAll, jSeed-1:-1:1];
    for j = order
        if j > jSeed, prev = baseJ(j-1,:); else, prev = baseJ(j+1,:); end
        t = tipTracks(f).frames(j);
        if t<1 || t>nF || isempty(bodyByFrame{t}), baseJ(j,:) = prev; continue; end
        baseJ(j,:) = snapToEdge(prev, bodyByFrame{t}, 3*bTol);
    end
    % CONSISTENT SHAPE: a filopodium is either curved in every frame or
    % straight in every frame. goodJ = frames with a curved (ridge/morph) path
    % that ends at the persistent base. If they are at least RidgeTrackFrac of
    % the traced frames the track is CURVED: those frames keep their path and
    % every other frame borrows the path of the nearest good frame, refitted
    % (rotation + scaling) to its own tip and base. Otherwise the track is
    % STRAIGHT: every frame is the segment tip -> base.
    goodJ = false(nAll,1);
    for j = 1:nAll
        if T(j).ok && any(strcmp(T(j).mode,{'ridge','morph'})) && size(T(j).path,1) >= 2
            goodJ(j) = hypot(T(j).path(end,1)-baseJ(j,1), T(j).path(end,2)-baseJ(j,2)) <= bTol;
        end
    end
    curvedTrack = nnz(goodJ) >= max(1, rFrac*n);
    jGood = find(goodJ);
    for j = 1:nAll
        t = tipTracks(f).frames(j);
        if t<1 || t>nF || isempty(bodyByFrame{t}), continue; end
        bs = baseJ(j,:);
        x0 = double(tipTracks(f).pos(j,1)); y0 = double(tipTracks(f).pos(j,2));
        if curvedTrack && goodJ(j), continue; end
        if T(j).ok && hypot(T(j).path(end,1)-bs(1), T(j).path(end,2)-bs(2)) > bTol, nRebased = nRebased + 1; end
        Lb = hypot(bs(1)-x0, bs(2)-y0);
        [Hb,Wb] = size(bodyByFrame{t});
        tipIn = bodyByFrame{t}(min(max(round(y0),1),Hb), min(max(round(x0),1),Wb));
        if tipIn || Lb > maxLen || Lb < 1 || (~T(j).ok && Lb < minTipD)
            tr1{f}(j).ok = false; tr1{f}(j).path = []; tr1{f}(j).L = NaN; tr1{f}(j).mode = 'none';
            continue;
        end
        Pn = [x0 y0; bs]; md = 'anchored';
        if curvedTrack
            [~,ii] = min(abs(jGood - j));
            Pr = double(T(jGood(ii)).path);
            zr = complex(Pr(:,1)-Pr(1,1), Pr(:,2)-Pr(1,2));
            if abs(zr(end)) >= 1
                zn = zr * (complex(bs(1)-x0, bs(2)-y0) / zr(end));     % tip -> tip, base -> base
                Pn = [x0 + real(zn), y0 + imag(zn)]; md = 'fitted';
            end
        end
        tr1{f}(j).ok = true; tr1{f}(j).path = Pn;
        tr1{f}(j).L = sum(hypot(diff(Pn(:,1)), diff(Pn(:,2))));
        tr1{f}(j).ang = atan2(bs(2)-y0, bs(1)-x0); tr1{f}(j).mode = md;
    end
end
fprintf('Persistent base: %d filopodium-frames re-attached to their track''s base.\n', nRebased);

%% tip outliers: isolated jumps of the tip
% In a single frame a trace can stop early (a dim stretch) or run on along a
% neighbour, so the length jumps for that frame and comes back. A frame is an
% outlier if its length differs from the median of its DespikeHalfWin
% neighbours on each side by more than DespikeMAD robust SDs of those
% neighbours (and by more than DespikeMinPx). Its tip is then interpolated in
% time between the nearest accepted frames and its shaft is the path of the
% nearest accepted frame refitted to that tip and to its own base (mode
% 'despiked'). Sustained changes (growth, retraction, a real step that lasts)
% are not outliers by this test and are kept. DespikeHalfWin 0 switches it off.
dsWin = getfielddef(p,'DespikeHalfWin',2); dsK = getfielddef(p,'DespikeMAD',3); dsMin = getfielddef(p,'DespikeMinPx',3);
nSpike = 0; nTipFr = 0;
if dsWin > 0
    for f = 1:nTip
        if isPath, continue; end      % path source: the length is already median-filtered in time
        T = tr1{f}; okj = find([T.ok]); n = numel(okj);
        if n < 5, continue; end
        Lv  = double([T(okj).L]);
        frv = double(tipTracks(f).frames(okj)); frv = frv(:)';
        tp  = double(tipTracks(f).pos(okj,:));
        out = false(1,n);
        for a = 1:n
            nb = max(1,a-dsWin):min(n,a+dsWin); nb(nb == a) = [];
            m0 = median(Lv(nb)); s0 = 1.4826*median(abs(Lv(nb) - m0));
            out(a) = abs(Lv(a) - m0) > max(dsMin, dsK*s0);
        end
        nTipFr = nTipFr + n;
        gi = find(~out);
        if ~any(out) || numel(gi) < 2, continue; end
        for a = find(out)
            j = okj(a);
            if frv(a) > frv(gi(1)) && frv(a) < frv(gi(end))
                tipNew = [interp1(frv(gi), tp(gi,1), frv(a)), interp1(frv(gi), tp(gi,2), frv(a))];
            else
                [~,i0] = min(abs(frv(gi) - frv(a))); tipNew = tp(gi(i0),:);
            end
            [~,ii] = min(abs(gi - a)); Pr = double(T(okj(gi(ii))).path);        % tip -> base
            bs = double(T(j).path(end,:));
            Pn = [tipNew; bs];
            zr = complex(Pr(:,1)-Pr(1,1), Pr(:,2)-Pr(1,2));
            if abs(zr(end)) >= 1
                zn = zr * (complex(bs(1)-tipNew(1), bs(2)-tipNew(2)) / zr(end));
                Pn = [tipNew(1) + real(zn), tipNew(2) + imag(zn)];
            end
            tr1{f}(j).path = Pn; tr1{f}(j).L = sum(hypot(diff(Pn(:,1)), diff(Pn(:,2))));
            tr1{f}(j).ang = atan2(bs(2)-tipNew(2), bs(1)-tipNew(1)); tr1{f}(j).mode = 'despiked';
            tipTracks(f).pos(j,:) = tipNew;
            nSpike = nSpike + 1;
        end
    end
end
fprintf('Tip outliers: %d of %d filopodium-frames (%.1f%%) had an isolated tip jump and were replaced.\n', nSpike, nTipFr, 100*nSpike/max(nTipFr,1));

%% tip refinement by kymograph (TipRefine = 'kymograph'; morph tracks)
% Per-frame traces end at slightly different places in every frame, and in a
% dense fan they can run on along a neighbour, so the tip (and the length)
% jitters. Instead of trusting each frame's own end point, the tip is read
% along ONE fixed reference path per filopodium:
%   reference path  the trace of the frame with the 90th-percentile length,
%                   extended straight at both ends (into the cell and beyond
%                   the tip)
%   kymograph       ridge response oriented along that path (max over +/-2 px
%                   across it), for every frame from the first to the last
%                   appearance (missed frames included); smoothed 5 px along
%                   the path and 3 frames in time
%   base(t)         where the path crosses the cell edge in that frame
%   tip(t)          last point above threshold going out from the base (gaps
%                   up to KymoGapPx allowed); threshold = median + KymoK
%                   robust SDs of the kymograph beyond the reference tip
%                   (background sampled on the same line); then a 5-frame
%                   running median over time
% A track whose own tips lie off the reference path (it swings sideways) is
% left as it was.
kymoByTip = cell(nTip,1);
if isPath
    for f = 1:nTip, kymoByTip{f} = pathX(tipIdx(f)).kymo; end
elseif strcmpi(getfielddef(p,'TipRefine','none'),'kymograph')
    nRef = 0; nSkipK = 0;
    for f = 1:nTip
        if ~tipFromMorph(f) || isempty(tr1{f}), continue; end
        [trN, trkN, K] = kymoRefineTrack(tr1{f}, tipTracks(f), bodyByFrame, resByFrame, thetaByFrame, distByFrame, nF, p);
        if isempty(K), nSkipK = nSkipK + 1; continue; end
        tr1{f} = trN; tipTracks(f) = trkN; kymoByTip{f} = K; nRef = nRef + 1;
    end
    fprintf('Kymograph tip refinement: %d filopodium tracks refined, %d left as they were.\n', nRef, nSkipK);
end

%% ridge support of every final shaft (evidence that a shaft is really there)
% Fraction of each path lying on the P1 ridge mask. A long connection drawn
% across dark background has low support whatever its length, so tracks are
% rejected on this evidence (MinShaftSupport) instead of a tight length cap.
minSup = getfielddef(p,'MinShaftSupport',0.5);
% (not applied to morph tracks: they already passed their own null-calibrated ridge evidence test)
for f = 1:nTip
    for j = 1:numel(tr1{f})
        if tr1{f}(j).ok
            t = tipTracks(f).frames(j);
            tr1{f}(j).support = pathRidgeSupport(tr1{f}(j).path, nearRidgeByFrame{t});
        end
    end
end
nLowSup = 0;

%% accept tracks (reach fraction), collect per-frame results
dt  = movieData.timeInterval_; if isempty(dt), dt=1; end
pix = movieData.pixelSize_;    if isempty(pix), pix=1; end
sw  = max(1,round(getfielddef(p,'VelSmoothWin',3)));
reachFrac = getfielddef(p,'MinReachFrac',0.5);
band      = getfielddef(p,'ShaftBand',4);
mergeD    = getfielddef(p,'MergeDist',5);
mergeFrac = getfielddef(p,'MergeFrac',0.5);
H = size(bodyByFrame{find(~cellfun(@isempty,bodyByFrame),1)},1);
W = size(bodyByFrame{find(~cellfun(@isempty,bodyByFrame),1)},2);

keep = false(1,nTip); fr = cell(1,nTip); L = cell(1,nTip); tipP = cell(1,nTip);
baseP = cell(1,nTip); pth = cell(1,nTip); mode = cell(1,nTip); angs = nan(1,nTip); supC = cell(1,nTip);
okC = cell(1,nTip);     % per tip: indices (into its track) of the frames that were kept
for f = 1:nTip
    T = tr1{f}; okj = find([T.ok]);
    if isempty(okj) || numel(okj)/numel(T) < reachFrac, continue; end
    sup = [T(okj).support]; sup = sup(isfinite(sup));
    if ~tipFromMorph(f) && ~isempty(sup) && median(sup) < minSup, nLowSup = nLowSup + 1; continue; end
    keep(f) = true; supC{f} = [T(okj).support]; okC{f} = okj;
    fr{f} = tipTracks(f).frames(okj);
    tipP{f} = double(tipTracks(f).pos(okj,:));
    L{f} = [T(okj).L];
    baseP{f} = zeros(numel(okj),2);
    for q = 1:numel(okj)
        Pq = T(okj(q)).path;
        if ~isnumeric(Pq) || size(Pq,2) ~= 2 || isempty(Pq)
            error('FilopodiaClassification:badPath', ...
                'tip track %d frame idx %d: path is class %s size %s (expected Nx2 numeric), mode %s', ...
                f, okj(q), class(Pq), mat2str(size(Pq)), T(okj(q)).mode);
        end
        baseP{f}(q,:) = double(Pq(end,:));
    end
    pth{f} = cellfun(@double,{T(okj).path},'unif',false); mode{f} = {T(okj).mode};
    a = [T(okj).ang]; angs(f) = atan2(mean(sin(a)),mean(cos(a)));
end

%% merge tip tracks that lie on another filopodium's shaft
% Several adhesion tips are often detected along one filopodium. For each
% pair (longer = parent), if the shorter track sits on the parent's path
% (within MergeDist, not beyond the parent's end) in >= MergeFrac of their
% common frames, it is the same filopodium: the longer track is kept, and the
% shorter one becomes a shaft adhesion.
mergedInto = zeros(1,nTip); mergedIds = cell(1,nTip);
if getfielddef(p,'MergeTips',true)
    kk = find(keep);
    medL = nan(1,nTip); for f = kk, medL(f) = median(L{f}); end
    [~,o] = sort(medL(kk),'descend'); kk = kk(o);
    for a = 1:numel(kk)
        A = kk(a);
        for b = a+1:numel(kk)
            B = kk(b);
            if mergedInto(B)~=0 || mergedInto(A)~=0, continue; end
            [com,ia,ib] = intersect(fr{A},fr{B});
            if numel(com) < min(3,numel(fr{B})), continue; end
            if min(hypot(tipP{A}(ia(1),1)-tipP{B}(ib(1),1), tipP{A}(ia(1),2)-tipP{B}(ib(1),2))) > maxLen, continue; end
            nOn = 0;
            for q = 1:numel(com)
                [d,sp] = pathDistance(tipP{B}(ib(q),:), pth{A}{ia(q)});
                if d <= mergeD && sp <= L{A}(ia(q)) + mergeD, nOn = nOn+1; end
            end
            if nOn/numel(com) >= mergeFrac
                mergedInto(B) = A;
                mergedIds{A}(end+1) = adhesionTracks(tipIdx(B)).trackId;
            end
        end
    end
end
fprintf('  -> %d filopodia traced; %d merged into longer neighbors; %d rejected for low ridge support (< %.2f)\n', ...
    nnz(keep&~mergedInto), nnz(mergedInto), nLowSup, minSup);

%% PASS B: per-frame outputs (tip/base/shaft adhesions) for accepted filopodia
posByFrame.tip   = cell(1,nF); posByFrame.base  = cell(1,nF);
posByFrame.shaft = cell(1,nF); shaftByFrame     = cell(1,nF);
for t=1:nF
    posByFrame.tip{t}=zeros(0,2); posByFrame.base{t}=zeros(0,2);
    posByFrame.shaft{t}=zeros(0,2); shaftByFrame{t}=zeros(0,2);
end
roleByTrack = repmat({'background'},1,nTr);
filopodia = struct('tipTrackId',{},'frames',{},'tipPos',{},'basePos',{}, ...
    'L',{},'L_nm',{},'velocity_nmps',{},'lifetime',{},'ang',{}, ...
    'shaftPath',{},'shaftMode',{},'mergedTrackIds',{},'shaftSupport',{},'kymo',{}, ...
    'grade',{},'tipAdhPos',{},'tipAdhTrackId',{},'adhTrackIds',{}, ...
    'pathSrc',{},'pathWin',{},'pathChain',{},'pathFromDup',{});
progressText(0,'Pass B: assembling','Filopodia P4 pass B');
accIdx = find(keep & mergedInto==0);
% A filopodium must reach MinMaxLength_nm at least once in its life. Shorter
% ones (mostly a few px at the cell edge, with no filopodium visible along
% the path in a sample of 30 on KO-Soft 5 and WT-Soft 5, 2026-12-19) are
% dropped from the output and so from all quantification.
minMaxL = getfielddef(p,'MinMaxLength_nm',1000);
if minMaxL > 0
    maxLnm = cellfun(@(x) max([x(:); 0]), L(accIdx))*pix;
    nShort = nnz(maxLnm < minMaxL); accIdx = accIdx(maxLnm >= minMaxL);
    fprintf('Min length: %d filopodia never reached %g nm and were dropped (MinMaxLength_nm).\n', nShort, minMaxL);
end
for ff = 1:numel(accIdx)
    f = accIdx(ff);
    globalIdx = tipIdx(f);
    roleByTrack{globalIdx} = 'tip';
    Lf = L{f}; Lsm = smoothLocal(Lf,sw);
    n = numel(filopodia)+1;
    filopodia(n).tipTrackId    = adhesionTracks(globalIdx).trackId;
    filopodia(n).frames        = fr{f};
    filopodia(n).tipPos        = tipP{f};
    filopodia(n).basePos       = baseP{f};
    filopodia(n).L             = Lf;
    filopodia(n).L_nm          = Lf*pix;
    filopodia(n).velocity_nmps = gradient(Lsm)/dt*pix;
    filopodia(n).lifetime      = numel(fr{f});
    filopodia(n).ang           = angs(f);
    filopodia(n).shaftPath     = pth{f};
    filopodia(n).shaftMode     = mode{f};
    filopodia(n).mergedTrackIds= mergedIds{f};
    filopodia(n).shaftSupport  = supC{f};
    filopodia(n).kymo          = kymoByTip{f};    % kymograph used for the tip (empty unless TipRefine = 'kymograph')
    % path source: grade ('A' = has P3 punctum tracks, 'B' = ridge only), the
    % tip adhesion (most distal attached P3 punctum) per frame, and the ids of
    % all attached P3 tracks. Empty for the other sources.
    filopodia(n).grade = ''; filopodia(n).tipAdhPos = []; filopodia(n).tipAdhTrackId = []; filopodia(n).adhTrackIds = [];
    if isPath
        g = tipIdx(f); okSel = okC{f};
        filopodia(n).grade = pathX(g).grade; filopodia(n).adhTrackIds = pathX(g).adhTrackIds;
        filopodia(n).tipAdhPos = pathX(g).tipAdhPos(okSel,:); filopodia(n).tipAdhTrackId = pathX(g).tipAdhId(okSel);
        % DIAGNOSTIC: origin of the path read in each frame (buildFilopodiaPathTracks)
        filopodia(n).pathSrc = pathX(g).src(okSel); filopodia(n).pathWin = pathX(g).pathWin(okSel);
        filopodia(n).pathChain = pathX(g).pathChain(okSel); filopodia(n).pathFromDup = pathX(g).fromDup(okSel);
    end
    for j = 1:numel(fr{f})
        t = fr{f}(j); P = pth{f}{j}; x0 = tipP{f}(j,1); y0 = tipP{f}(j,2);
        posByFrame.tip{t}(end+1,:)  = [x0 y0];
        posByFrame.base{t}(end+1,:) = baseP{f}(j,:);
        shaftByFrame{t} = [shaftByFrame{t}; P; nan(1,2)];
        if t <= nAdhF && ~isempty(shaftSrc{t})
            adh = shaftSrc{t};
            if ~isstruct(adh) || ~isfield(adh,'pos') || ~isfield(adh,'dist')
                error('FilopodiaClassification:badAdhesionInfo', ...
                    'adhesionInfo{%d} is class %s size %s (expected struct array with pos, dist)', ...
                    t, class(adh), mat2str(size(adh)));
            end
            % keep only adhesions with a valid 1x2 pos and scalar dist so Af and dAf stay aligned
            nAdh = numel(adh);
            okA = false(nAdh,1);
            for kk = 1:nAdh
                okA(kk) = numel(adh(kk).pos)==2 && numel(adh(kk).dist)==1;
            end
            adh = adh(okA);
            if isempty(adh), continue; end
            Af = reshape(double([adh.pos]),2,[])'; dAf = double([adh.dist])';
            di = distByFrame{t}(min(max(round(y0),1),H),min(max(round(x0),1),W));
            [d,sp] = pathDistance(Af,P);
            if ~(isscalar(di) && isequal(size(d),[size(Af,1) 1]) && isequal(size(sp),size(d)) && isequal(size(dAf),size(d)))
                error('FilopodiaClassification:sizeMismatch', ...
                    ['shaft adhesion sizes: frame %d filopodium %d: Af %s, d %s, sp %s, dAf %s, di %s, ' ...
                     'path %s, adhesionInfo struct %s'], t, f, mat2str(size(Af)), mat2str(size(d)), ...
                    mat2str(size(sp)), mat2str(size(dAf)), mat2str(size(di)), mat2str(size(P)), mat2str(size(shaftSrc{t})));
            end
            onl = (d<band) & (sp>1) & (sp<Lf(j)) & (dAf<di);
            posByFrame.shaft{t} = [posByFrame.shaft{t}; Af(onl,:)];
        end
    end
    progressText(ff/max(1,numel(accIdx)),'Pass B: assembling');
end

% tip tracks (u-track format) for TracksDisplay
acceptIdx = find(strcmp(roleByTrack,'tip'));
if ~isempty(acceptIdx)&&~isempty(tracksFinalAll)
    safe=acceptIdx(acceptIdx<=numel(tracksFinalAll));
    tipTrks=tracksFinalAll(safe);
else, tipTrks=tracksFinalAll([]); end

tipTracks = tipTrks; %#ok
filopodiaSource = srcMode;
save(outFile,'filopodia','tipTracks','roleByTrack','posByFrame','shaftByFrame','filopodiaSource','morphInfo','-v7.3');
fprintf('Classification done: %d filopodia (of %d tip-eligible tracks).\n', numel(filopodia), numel(tipIdx));
end

% ===================================================================
function [trk, morphInfo] = morphDetectAndLink(movieData, iChan, segOutDir, p, nF, distByFrame)
% Morph source. (1) detectFilopodiaMorph on every frame (parfor) from the P1
% steerable response; (2) link the filopodia of consecutive frames into
% tracks. Identity is carried by the BASE (it only moves with the cell edge):
% a filopodium continues a track if its base is within LinkBaseTol and its tip
% within LinkTipTol of the track's last observation (at most LinkGapFrames
% missed frames); the cheapest pairs (base distance + 0.5 tip distance) are
% assigned first. Returns tracks in the adhesionTracks format (pos = tip).
mp    = getfielddef(p,'Morph',struct());
linkB = getfielddef(p,'LinkBaseTol',12);
linkT = getfielddef(p,'LinkTipTol',40);
gapF  = getfielddef(p,'LinkGapFrames',2);
needImg = ~getfielddef(mp,'UseSteerable',true);   % the image is only used without the steerable response
tWin  = getfielddef(mp,'TemporalWin',1);          % frames on each side for the temporal (tensor) average of the ridge maps
imgs = cell(1,nF);
if needImg
    for t = 1:nF, imgs{t} = loadFilopodiaImage(movieData, iChan, t); end
end
morphInfo = cell(1,nF);
fprintf('Morph source: detecting filopodia in %d frames...\n', nF);
% progress bar with estimated time remaining (updated on the client as the
% parfor workers finish frames)
morphProgress('start', nF);
dq = parallel.pool.DataQueue;
afterEach(dq, @(~) morphProgress('tick', nF));
parfor t = 1:nF
    fm = [];
    % ridge maps averaged coherently over t-tWin..t+tWin (see loadFilopodiaRidge)
    [bm, rs, th] = loadFilopodiaRidge(segOutDir, t, tWin);
    if ~isempty(bm) && (needImg || (~isempty(rs) && ~isempty(th)))
        if needImg, im = imgs{t}; else, im = double(rs); end   % placeholder: not used in steerable mode
        fm = detectFilopodiaMorph(im, bm, mp, rs, th);
    end
    morphInfo{t} = fm;
    send(dq, 1);
end
morphProgress('done', nF);
nPer = cellfun(@numel, morphInfo);
fprintf('  %d filopodia per frame (median; range %d to %d).\n', round(median(nPer)), min(nPer), max(nPer));

frm = {}; fidx = {}; nT = 0;
lastBase = zeros(0,2); lastTip = zeros(0,2); lastFrame = zeros(0,1);
for t = 1:nF
    fm = morphInfo{t};
    if isempty(fm), continue; end
    nb = numel(fm); B = cat(1, fm.basePos); Tp = cat(1, fm.tipPos);
    assigned = zeros(nb,1);
    act = find(lastFrame < t & t - lastFrame <= gapF + 1);
    if ~isempty(act)
        dB = hypot(lastBase(act,1) - B(:,1)',  lastBase(act,2) - B(:,2)');     % nAct x nb
        dT = hypot(lastTip(act,1)  - Tp(:,1)', lastTip(act,2)  - Tp(:,2)');
        C = dB + 0.5*dT; C(dB > linkB | dT > linkT) = Inf;
        [cs, ord] = sort(C(:));
        usedA = false(numel(act),1);
        for q = 1:numel(ord)
            if ~isfinite(cs(q)), break; end
            [ia, ib] = ind2sub(size(C), ord(q));
            if usedA(ia) || assigned(ib) ~= 0, continue; end
            usedA(ia) = true; assigned(ib) = act(ia);
        end
    end
    for k = 1:nb
        id = assigned(k);
        if id == 0, nT = nT + 1; id = nT; frm{id} = []; fidx{id} = []; end %#ok<AGROW>
        frm{id}(end+1) = t; fidx{id}(end+1) = k;
        lastBase(id,:) = B(k,:); lastTip(id,:) = Tp(k,:); lastFrame(id,1) = t;
    end
end
trk = struct('trackId',{}, 'frames',{}, 'featIdx',{}, 'pos',{}, 'dist',{});
for i = 1:nT
    n = numel(frm{i}); pos = zeros(n,2); dist = zeros(1,n);
    for j = 1:n
        pos(j,:) = double(morphInfo{frm{i}(j)}(fidx{i}(j)).tipPos);
        D = distByFrame{frm{i}(j)}; [H,W] = size(D);
        dist(j) = double(D(min(max(round(pos(j,2)),1),H), min(max(round(pos(j,1)),1),W)));
    end
    trk(i).trackId = i; trk(i).frames = frm{i}; trk(i).featIdx = fidx{i}; trk(i).pos = pos; trk(i).dist = dist;
end
fprintf('  linked into %d filopodium tracks (median length %d frames).\n', nT, round(median(cellfun(@numel, frm))));
end

function morphProgress(action, N)
% waitbar + command-window line with elapsed and estimated remaining time
persistent c t0 h lastPrint
switch action
    case 'start'
        c = 0; t0 = tic; lastPrint = 0;
        try, h = waitbar(0, sprintf('Morph filopodia detection: 0 / %d frames', N), 'Name', 'Filopodia P4 (morph)'); catch, h = []; end
    case 'tick'
        if isempty(c), return; end
        c = c + 1;
        el = toc(t0); rem = el/c*(N - c);
        msg = sprintf('Morph filopodia detection: %d / %d frames, elapsed %s, about %s left', c, N, fmtTime(el), fmtTime(rem));
        try, if ~isempty(h) && isvalid(h), waitbar(c/N, h, msg); end, catch, end
        if el - lastPrint >= 30 || c == N, fprintf('  %s\n', msg); lastPrint = el; end
    case 'done'
        try, if ~isempty(h) && isvalid(h), close(h); end, catch, end
        c = []; h = [];
end
end

function s = fmtTime(sec)
sec = max(0, round(sec));
if sec >= 3600, s = sprintf('%d h %02d min', floor(sec/3600), floor(mod(sec,3600)/60));
elseif sec >= 60, s = sprintf('%d min %02d s', floor(sec/60), mod(sec,60));
else, s = sprintf('%d s', sec); end
end

function s = loadSegForMorph(fn)
% load() isolated for parfor
s = struct('bodyMask',[],'res',[],'theta',[]);
v = who('-file', fn);
S = load(fn, v{ismember(v, {'bodyMask','res','theta'})});
for nm = fieldnames(S)', s.(nm{1}) = S.(nm{1}); end
end

% ===================================================================
function [tr, trk, K] = kymoRefineTrack(tr, trk, bodyByFrame, resByFrame, thetaByFrame, distByFrame, nF, p)
% Tip and base of one filopodium track re-read from a kymograph along a fixed
% reference path (see the main function). K is empty if the track was left
% unchanged.
K = [];
extIn  = getfielddef(p,'KymoExtendIn',15);    % px the reference path is extended into the cell
kK     = getfielddef(p,'KymoK',3);            % threshold = median + KymoK robust SDs of the background
gapPx  = getfielddef(p,'KymoGapPx',8);        % px below threshold tolerated along the path
latTol = getfielddef(p,'KymoLateralTol',4);   % px; own tips farther than this from the path = swinging
okj = find([tr.ok]);
if numel(okj) < 5, return; end
md  = {tr(okj).mode};
own = okj(ismember(md, {'morph','ridge'})); if numel(own) < 3, own = okj; end
Ls = double([tr(own).L]); [~,o] = sort(Ls);
jr = own(o(max(1, round(0.9*numel(o)))));
Pref = flipud(double(tr(jr).path));                           % base -> tip
if size(Pref,1) < 2, return; end
cum = [0; cumsum(hypot(diff(Pref(:,1)), diff(Pref(:,2))))];
if cum(end) < 5, return; end
[cumU, iu] = unique(cum);
s = (0:1:floor(cum(end)))';
P = [interp1(cumU, Pref(iu,1), s), interp1(cumU, Pref(iu,2), s)];
nP = size(P,1); k = min(nP, 8);
u0 = P(1,:) - P(k,:);           n0 = norm(u0); if n0 == 0, return; end, u0 = u0/n0;   % into the cell
u1 = P(end,:) - P(end-k+1,:);   n1 = norm(u1); if n1 == 0, return; end, u1 = u1/n1;   % beyond the tip
extOut = round(min(60, max(20, 0.5*nP)));
Q = [P(1,:) + (extIn:-1:1)'.*u0; P; P(end,:) + (1:extOut)'.*u1];
nQ = size(Q,1); iRefBase = extIn + 1; iRefTip = extIn + nP;
ang = atan2(gradient(Q(:,2)), gradient(Q(:,1)));
% own tips must lie on the reference path
tipsOwn = double(trk.pos(own,:));
dTip = min(hypot(tipsOwn(:,1) - Q(:,1)', tipsOwn(:,2) - Q(:,2)'), [], 2);
if median(dTip) > latTol, return; end

frAll = double(trk.frames(okj));
frames = max(1, min(frAll)):min(nF, max(frAll)); nFr = numel(frames);
E = nan(nQ, nFr); inB = false(nQ, nFr);
for c = 1:nFr
    t = frames(c);
    if isempty(resByFrame{t}) || isempty(thetaByFrame{t}) || isempty(bodyByFrame{t}), continue; end
    R = max(double(resByFrame{t}), 0); Th = double(thetaByFrame{t}); [H,W] = size(R);
    e = -inf(nQ,1);
    for off = -2:2
        xq = Q(:,1) - off*sin(ang); yq = Q(:,2) + off*cos(ang);
        val = xq >= 1 & yq >= 1 & xq <= W & yq <= H;
        idx = sub2ind([H W], min(max(round(yq),1),H), min(max(round(xq),1),W));
        eo = R(idx).*cos(Th(idx) - ang).^2; eo(~val | ~isfinite(eo)) = -inf;
        e = max(e, eo);
    end
    e(~isfinite(e)) = NaN; E(:,c) = e;
    xc = Q(:,1); yc = Q(:,2); val = xc >= 1 & yc >= 1 & xc <= W & yc <= H;
    idx = sub2ind([H W], min(max(round(yc),1),H), min(max(round(xc),1),W));
    inB(:,c) = bodyByFrame{t}(idx) & val;
end
if all(isnan(E(:))), return; end
Es = movmean(movmean(E, 5, 1, 'omitnan'), 3, 2, 'omitnan');
bgRows = min(nQ, iRefTip + 5):nQ;
bg = Es(bgRows, :); bg = bg(isfinite(bg));
if numel(bg) < 20, return; end
m0 = median(bg); s0 = 1.4826*median(abs(bg - m0));
if ~(s0 > 0), s0 = std(bg); end
thr = m0 + kK*s0;

baseI = nan(1,nFr); tipI = nan(1,nFr);
iSearch = min(nQ, iRefBase + round(0.5*nP));          % the edge crossing is looked for in the proximal half
for c = 1:nFr
    if all(isnan(Es(:,c))), continue; end
    b = find(inB(1:iSearch,c), 1, 'last');
    if isempty(b), b = iRefBase; end
    baseI(c) = b;
end
baseI = round(movmedian(baseI, 5, 'omitnan'));
for c = 1:nFr
    b = baseI(c);
    if ~isfinite(b), continue; end
    above = Es(:,c) >= thr; ti = b; g = 0;
    for q = b+1:nQ
        if above(q), ti = q; g = 0; else, g = g + 1; if g > gapPx, break; end, end
    end
    if ti - b >= 2, tipI(c) = ti; end
end
tipI = movmedian(tipI, 5, 'omitnan');
okc = isfinite(tipI) & isfinite(baseI) & (tipI - baseI >= 2);
if nnz(okc) < 3, return; end
tipI = round(tipI);

one = struct('ok',false,'path',[],'L',NaN,'ang',NaN,'mode','none','support',NaN);
trNew = repmat(one, 1, nFr);
pos = nan(nFr,2); dst = nan(1,nFr);
for c = find(okc)
    Pc = Q(tipI(c):-1:baseI(c), :);                               % tip -> base
    trNew(c).ok = true; trNew(c).path = Pc; trNew(c).L = tipI(c) - baseI(c);
    trNew(c).ang = atan2(Pc(end,2)-Pc(1,2), Pc(end,1)-Pc(1,1)); trNew(c).mode = 'kymo';
    pos(c,:) = Pc(1,:);
    D = distByFrame{frames(c)};
    if ~isempty(D), dst(c) = double(D(min(max(round(Pc(1,2)),1),size(D,1)), min(max(round(Pc(1,1)),1),size(D,2)))); end
end
tr = trNew;
trk.frames = frames; trk.pos = pos; trk.dist = dst;
if isfield(trk,'featIdx'), trk.featIdx = zeros(1,nFr); end
K = struct('E',single(Es),'frames',frames,'tipIdx',tipI,'baseIdx',baseI,'ok',okc,'thr',thr,'refBaseIdx',iRefBase,'refTipIdx',iRefTip);
end

% ===================================================================
function b = snapToEdge(prev, body, R)
% nearest cell-edge pixel (body pixel with a non-body 4-neighbor) to prev,
% searched within R px; returns prev unchanged if no edge is in range.
b = prev;
[H,W] = size(body);
cx = round(prev(1)); cy = round(prev(2)); R = ceil(R);
rr = max(1,cy-R):min(H,cy+R); cc = max(1,cx-R):min(W,cx+R);
if isempty(rr) || isempty(cc), return; end
sub = body(rr,cc);
er = sub;
er(2:end,:)   = er(2:end,:)   & sub(1:end-1,:);
er(1:end-1,:) = er(1:end-1,:) & sub(2:end,:);
er(:,2:end)   = er(:,2:end)   & sub(:,1:end-1);
er(:,1:end-1) = er(:,1:end-1) & sub(:,2:end);
edgeM = sub & ~er;
% window borders are not edges unless they are image borders... drop them
edgeM([1 end],:) = edgeM([1 end],:) & false; edgeM(:,[1 end]) = edgeM(:,[1 end]) & false;
if ~any(edgeM(:)), return; end
[XX,YY] = meshgrid(cc, rr);
d = hypot(XX - prev(1), YY - prev(2)); d(~edgeM) = inf;
[dm,k] = min(d(:));
if isfinite(dm), b = [XX(k) YY(k)]; end
end

function v = getfielddef(s,name,default)
if isfield(s,name)&&~isempty(s.(name)), v=s.(name); else, v=default; end
end
function y = smoothLocal(x,w)
if w<=1||numel(x)<3, y=x; return; end
k=ones(1,w)/w; y=conv(x,k,'same');
h=floor(w/2);
for i=1:min(h,numel(x))
    y(i)=mean(x(1:min(numel(x),i+h)));
    y(end-i+1)=mean(x(max(1,end-i+1-h):end));
end
end
