function classifyMovieFilopodia(movieData)
%CLASSIFYMOVIEFILOPODIA  Process 4. Assemble filopodia with temporally
%consistent directions.
%
% Steps:
%   1. Per-frame shaft tracing with traceFilopodiaShafts (the same function the
%      P4 settings preview calls): steerable-ridge-guided geodesic path from
%      each tip to the body (follows curved shafts, no edge-normal gate),
%      scored straight-ray fallback.
%   2. Temporal consistency: the base of each filopodium is anchored over time
%      (running median); only consistently ridge-traced tracks keep curved
%      paths, all other frames are straight shafts toward the anchored base.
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
Sdet = load(detFile,'adhesionInfo'); adhesionInfo = Sdet.adhesionInfo;

trkFile = trkProc.outFilePaths_{1,iChan};
if isempty(trkFile)||exist(trkFile,'file')~=2, trkFile = fullfile(trkProc.funParams_.OutputDirectory,'filoTracks.mat'); end
Strk = load(trkFile,'adhesionTracks','tracksFinal');
adhesionTracks = Strk.adhesionTracks; tracksFinalAll = Strk.tracksFinal;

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
tipEligible = false(1,nTr);
for i = 1:nTr
    tr = adhesionTracks(i);
    if numel(tr.frames)<minLife || max(tr.dist)<minTipDist, continue; end
    P2 = tr.pos-mean(tr.pos,1);
    ev = sort(eig((P2'*P2)/max(1,size(P2,1)-1)),'descend');
    if sqrt(sum(ev))<minSpread || ev(1)/max(sum(ev),eps)>=linFrac
        tipEligible(i) = true;
    end
end
tipIdx = find(tipEligible);
tipTracks = adhesionTracks(tipIdx);

%% adhesionInfo coverage (P2 may cover fewer frames than the movie)
nAdhF = numel(adhesionInfo);
if nAdhF < nF
    warning('FilopodiaClassification:frameMismatch', ...
        'adhesionInfo has %d frames but movie has %d; using %d.', nAdhF, nF, nAdhF);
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
fprintf('Pass A: tracing shafts for %d tip tracks over %d frames...\n', nTip, nF);
progressText(0,'Pass A: shaft tracing','Filopodia P4 pass A');
for t = 1:nF
    if ~isempty(obs{t}) && ~isempty(bodyByFrame{t})
        xy = zeros(size(obs{t},1),2);  % double
        for q = 1:size(obs{t},1), xy(q,:) = double(tipTracks(obs{t}(q,1)).pos(obs{t}(q,2),:)); end
        o = traceFilopodiaShafts(xy, bodyByFrame{t}, thetaByFrame{t}, resByFrame{t}, shaftByFrame_{t}, pw);
        for q = 1:size(obs{t},1)
            tr1{obs{t}(q,1)}(obs{t}(q,2)) = struct('ok',o(q).ok,'path',o(q).path,'L',o(q).L,'ang',o(q).ang,'mode',o(q).mode,'support',NaN);
        end
    end
    progressText(t/nF,'Pass A: shaft tracing');
end

%% temporal consistency: anchor each filopodium's base over time
% Per-frame tracing is independent, so the ridge corridor (which changes with
% noise every frame) makes the same filopodium flip between a curved and a
% straight shaft and makes its base jump. A real base sits almost still on
% the cell edge, so:
%   1. anchor(t) = running median (BaseSmoothWin frames) of the traced bases;
%   2. a track is a "ridge track" only if >= RidgeTrackFrac of its frames were
%      ridge-traced; in a ridge track, ridge paths whose base is within
%      BaseJumpTol of the anchor are kept as traced;
%   3. every other frame (straight tracks, outlier bases, failed frames) is
%      re-cast as a straight shaft from the tip toward the anchor.
bw     = max(1,round(getfielddef(p,'BaseSmoothWin',7)));
bTol   = getfielddef(p,'BaseJumpTol',6);
rFrac  = getfielddef(p,'RidgeTrackFrac',0.5);
maxLen = getfielddef(p,'MaxShaftLen',200);
minTipD= getfielddef(p,'MinTipDist',6);
for f = 1:nTip
    T = tr1{f}; okj = find([T.ok]); okj = okj(:); n = numel(okj);
    if n < 3, continue; end
    B = zeros(n,2);
    for q = 1:n, B(q,:) = double(T(okj(q)).path(end,:)); end
    Bs = movmedian(B, bw, 1);                         % n x 2 anchors
    ridgeTrack = mean(strcmp({T(okj).mode},'ridge')) >= rFrac;
    nAll = numel(T);
    qAll = interp1(okj, (1:n)', (1:nAll)', 'nearest', 'extrap');   % nearest ok frame
    for j = 1:nAll
        t = tipTracks(f).frames(j);
        if t<1 || t>nF || isempty(bodyByFrame{t}), continue; end
        anchor = Bs(qAll(j),:);
        x0 = double(tipTracks(f).pos(j,1)); y0 = double(tipTracks(f).pos(j,2));
        if T(j).ok
            dev = hypot(T(j).path(end,1)-anchor(1), T(j).path(end,2)-anchor(2));
            if ridgeTrack && strcmp(T(j).mode,'ridge') && dev <= bTol, continue; end
        end
        dA = hypot(anchor(1)-x0, anchor(2)-y0);
        if dA < 1, continue; end
        a = atan2(anchor(2)-y0, anchor(1)-x0);
        [bs,Lb] = castRayToBody(x0,y0,a,bodyByFrame{t},maxLen);
        if isempty(bs) || abs(Lb-dA) > 2*bTol, continue; end      % body is not where the anchor says
        if ~T(j).ok && Lb < minTipD, continue; end                % do not revive tips at the edge
        tr1{f}(j).ok = true; tr1{f}(j).path = [x0 y0; bs];
        tr1{f}(j).L = Lb; tr1{f}(j).ang = a; tr1{f}(j).mode = 'anchored';
    end
end

%% ridge support of every final shaft (evidence that a shaft is really there)
% Fraction of each path lying on the P1 ridge mask. A long connection drawn
% across dark background has low support whatever its length, so tracks are
% rejected on this evidence (MinShaftSupport) instead of a tight length cap.
minSup = getfielddef(p,'MinShaftSupport',0.5);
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
for f = 1:nTip
    T = tr1{f}; okj = find([T.ok]);
    if isempty(okj) || numel(okj)/numel(T) < reachFrac, continue; end
    sup = [T(okj).support]; sup = sup(isfinite(sup));
    if ~isempty(sup) && median(sup) < minSup, nLowSup = nLowSup + 1; continue; end
    keep(f) = true; supC{f} = [T(okj).support];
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
    'shaftPath',{},'shaftMode',{},'mergedTrackIds',{},'shaftSupport',{});
progressText(0,'Pass B: assembling','Filopodia P4 pass B');
accIdx = find(keep & mergedInto==0);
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
    for j = 1:numel(fr{f})
        t = fr{f}(j); P = pth{f}{j}; x0 = tipP{f}(j,1); y0 = tipP{f}(j,2);
        posByFrame.tip{t}(end+1,:)  = [x0 y0];
        posByFrame.base{t}(end+1,:) = baseP{f}(j,:);
        shaftByFrame{t} = [shaftByFrame{t}; P; nan(1,2)];
        if t <= nAdhF && ~isempty(adhesionInfo{t})
            adh = adhesionInfo{t};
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
                    mat2str(size(sp)), mat2str(size(dAf)), mat2str(size(di)), mat2str(size(P)), mat2str(size(adhesionInfo{t})));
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
save(outFile,'filopodia','tipTracks','roleByTrack','posByFrame','shaftByFrame','-v7.3');
fprintf('Classification done: %d filopodia (of %d tip-eligible tracks).\n', numel(filopodia), numel(tipIdx));
end

% ===================================================================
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
