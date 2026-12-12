function [filo, dbg] = detectFilopodiaMorph(img, bodyMask, p, res, theta)
%DETECTFILOPODIAMORPH  Morphology-based filopodia detection for one frame:
%finds filopodia as thin lines of signal that leave the cell body, without
%needing a bright punctum at the tip.
%
%   [filo, dbg] = detectFilopodiaMorph(img, bodyMask, p)
%   [filo, dbg] = detectFilopodiaMorph(img, bodyMask, p, res, theta)
%
% STEERABLE MODE (res and theta given; recommended). res and theta are the P1
% outputs of the multiscale steerable ridge filter: res = ridge strength,
% theta = filopodium axis orientation (mod pi). The shaft evidence for a
% point and a direction a is then the mean over the next LookAhead px of
%       res * cos^2(theta - a)
% i.e. ridge strength counted only where the ridge is oriented along the
% direction being followed. (Computed as (R + A cos2a + B sin2a)/2 with
% A = R cos2theta, B = R sin2theta, so it interpolates linearly.) The
% response within EdgeMargin px of the body is ignored (the rim of the cell
% gives a ridge response parallel to the edge). Everything else (null
% calibration, seeds, tracing, no branches) is as described below, with this
% statistic in place of the line contrast. Without res/theta the line
% contrast of item 1 is used.
%
% METHOD
%  1. SHAFT EVIDENCE. For a point and a direction, the contrast is the mean
%     intensity over the next LookAhead px along the direction minus the
%     BRIGHTER of two parallel lines SideOffset px to either side. A real
%     shaft is brighter than both sides; the blurred rim of the cell body is
%     brighter than only one, so traces cannot run along the cell edge.
%  2. NULL. The same contrast at random points and directions in the
%     background (far from the cell) gives the noise distribution. Its
%     NullPct percentile (99) is the detection threshold thrHi and its LowPct
%     percentile (90) the continuation threshold thrLo, so thresholds adapt
%     to every image.
%  3. SEEDS on the body boundary:
%     a) bumps: parts of the body removed by a morphological opening of
%        radius BumpRadius (small convex protrusions); the seed is the bump's
%        outermost point, the direction its axis (attachment -> outermost);
%     b) boundary scan: every BoundaryStep px, contrast along the outward
%        normal +/- SeedAngleTol; local maxima above thrHi are seeds.
%  4. TRACE outward from each seed in steps of Step px. At each step the
%     direction turns toward the best one within +/- AngleTol by at most
%     TurnRate deg/px (total deviation from the start limited to MaxDev), and
%     the signal is judged along the direction actually taken. While contrast is
%     below thrHi the trace coasts straight for up to MaxGap px (dim stretch,
%     or a gap before a tip punctum); the tip is the end of the last stretch
%     with significant signal.
%  5. Keep traces of length >= MinLen that get at least
%     max(MinReach, ReachFrac*L) away from the body somewhere along the way.
%     A trace may pass over the cell for up to BodyCross px if signal resumes
%     beyond it (filopodium lying along the cell). NO BRANCHES: traces are ranked by evidence (score x L); one
%     that starts within BaseMinSep of a better trace's base, shares more
%     than 30% of its path with it, ends at the same tip, or crosses it
%     (closer than CrossDist) is removed.
%  6. (steerable mode) RIM: within RimWidth px of the body only the ridge
%     response oriented away from the cell is counted, so the blurred cell
%     edge cannot carry a trace. CONCAVITY: a trace whose straight
%     continuation beyond the tip hits the cell within
%     max(MaxGap, AheadClearFrac*L) px is dropped (it bridges a notch).
%
% p fields (px unless noted; all optional): SmoothSigma 1,
%   Scales [6 3; 12 4; 20 6] (rows [LookAhead SideOffset]; the contrast is
%   z-scored per scale and the maximum over scales is used), Step 2, AngleTol 15 (deg), SeedAngleTol 60, MaxDev 60, TurnRate 1.5 (deg/px),
%   MaxGap 10, MinLen 6, MaxLen 400, BumpRadius 12, BoundaryStep 3,
%   SeedMinSep 8, BaseMinSep 8, ReachFrac 0, MinReach 5, BodyCross 0 (px a trace may pass over the cell; 0 = never),
%   NullPct 99, LowPct 90, MergeDist 4, RimWidth 6, AheadClearFrac 0
%   (0 = off), CrossDist 2, TipPct (= NullPct; background percentile for the
%   1-px tip extension), RidgeCandidates true, ConnectDist 12 (px; a ridge
%   piece this close to the cell is always joined to it), ConnectFrac 1 and
%   MaxConnect 60 (a piece may also be joined along its own direction across
%   up to ConnectFrac x its straight length, at most MaxConnect px),
%   MinRidgeFrac 0.5,
%   MaxTort 1.15 and TortWin 20 (a ridge path is cut where a TortWin-px
%   stretch is longer than MaxTort x its chord),
%   CohLen 10 and CohSigma 3 (px; half-length of the line average and
%   smoothing of the orientation field for the coherence-enhanced response),
%   StrongScore 1.5 (score above which a candidate may share a base region
%   with a better one), NullQuietFrac 0.5 (fraction of the far field, the
%   part with the least ridge energy, used for the background null),
%   ResumeFactor 1.5 (signal must exceed this multiple of
%   the threshold to continue a trace after a gap longer than 4 px)
% filo(k): basePos [x y], tipPos, path (N x 2, base -> tip), L (px, arc
%   length), ang (rad, base -> tip), score (mean contrast / thrHi),
%   fracSignal (fraction of steps above thrHi), seedType ('bump'|'edge'|'ridge')
% dbg: thrHi, thrLo (z units), seeds (n x 2), nullN, scales, zfun
% Sangyoon J. Han / 2026

if nargin < 3 || isempty(p), p = struct(); end
if nargin < 5, res = []; theta = []; end
useSteer = ~isempty(res) && ~isempty(theta) && gf(p,'UseSteerable',true);
sg   = gf(p,'SmoothSigma',1);
SC   = gf(p,'Scales',[6 3; 12 4; 20 6]);   % rows: [LookAhead SideOffset] (px), fine -> coarse
eMrg = gf(p,'EdgeMargin',2);
LA   = max(SC(:,1)); sw = max(SC(:,2));
st   = gf(p,'Step',2);          aTol = gf(p,'AngleTol',15);   sTol = gf(p,'SeedAngleTol',60);
mDev = gf(p,'MaxDev',60);       mGap = gf(p,'MaxGap',10);     minL = gf(p,'MinLen',6);
maxL = gf(p,'MaxLen',400);      Rb   = gf(p,'BumpRadius',12); bStep = gf(p,'BoundaryStep',3);
sSep = gf(p,'SeedMinSep',8);    bSep = gf(p,'BaseMinSep',8);  rFrac = gf(p,'ReachFrac',0); minReach = gf(p,'MinReach',5);
pHi  = gf(p,'NullPct',99);      pLo  = gf(p,'LowPct',90);     mrg = gf(p,'MergeDist',4);
rimW = gf(p,'RimWidth',6);      aheadF = gf(p,'AheadClearFrac',0);  xDist = gf(p,'CrossDist',2);
resumeF = gf(p,'ResumeFactor',1.5);
bCross = gf(p,'BodyCross',0);        tRate = gf(p,'TurnRate',1.5);

filo = struct('basePos',{},'tipPos',{},'path',{},'L',{},'ang',{},'score',{},'fracSignal',{},'seedType',{});
dbg = struct('thrHi',NaN,'thrLo',NaN,'seeds',zeros(0,2),'nullN',0,'scales',[],'zfun',[],'steerable',false,'seedDir',[],'seedType',{{}},'seedFate',{{}});
img = double(img); body = logical(bodyMask);
if ~any(body(:)), return; end
[H,W] = size(img);
I = imgaussfilt(img, max(sg, 0.01));
dOut = double(bwdist(body));
phi = imgaussfilt(dOut - double(bwdist(~body)), 2);      % > 0 outside
[gx,gy] = gradient(phi);                                 % outward normal field
if useSteer
    R = max(double(res),0); R(dOut <= eMrg) = 0;         % ignore the body and its rim
    T = double(theta);
    % rim: within RimWidth px of the body keep only the part of the ridge
    % response that points away from the cell (cos^2 of the angle between
    % the ridge axis and the outward normal). The blurred cell edge gives a
    % ridge PARALLEL to the edge, which is what made traces run along it.
    if rimW > eMrg
        rim = dOut > eMrg & dOut <= rimW;
        an = atan2(gy, gx);
        wRim = cos(T - an).^2;
        R(rim) = R(rim).*wRim(rim);
    end
    % interpolants built once per frame (far faster than interp2 on the full
    % image at every call); queried as F(y, x), NaN outside the image
    FR  = griddedInterpolant(R,            'linear', 'none');
    FRa = griddedInterpolant(R.*cos(2*T),  'linear', 'none');
    FRb = griddedInterpolant(R.*sin(2*T),  'linear', 'none');
    rawf = @(pos, ang, LAq, swq) steerLine(FR, FRa, FRb, pos, ang, LAq);
    seedOff = eMrg + 1;
else
    rawf = @(pos, ang, LAq, swq) lineContrast(I, pos, ang, LAq, swq);
    seedOff = 2;
end

% ---- 2. null distribution in the background, per scale
% Each scale's contrast is converted to a z-score with its own background
% median and spread; the statistic used everywhere is the MAX z over scales
% (narrow/short filters for sharp thin shafts, wide/long ones for faint or
% blurred shafts). Thresholds are percentiles of that same statistic in the
% background, so they stay calibrated whatever the scales are.
bgIdx = find(dOut > max(30, 2*LA) & dOut < Inf);
rng(1);                                                   % reproducible thresholds
nN = min(4000, numel(bgIdx));
if nN < 200
    bgIdx = find(~body & dOut > LA + sw); nN = min(4000, numel(bgIdx));
end
if nN < 50, return; end
% QUIET BACKGROUND: the far field is not always empty (a neighbouring cell,
% long filopodia, debris). Those inflate the percentiles and hide real
% filopodia. In steerable mode the null is therefore drawn only from the
% quieter part of the far field: pixels whose local ridge energy (R smoothed
% with sigma 6) is below its NullQuietFrac quantile there (default 0.5; 1 =
% use all of it, the previous behaviour).
qFrac = gf(p,'NullQuietFrac',0.5);
if useSteer && qFrac < 1 && numel(bgIdx) >= 400
    Es = imgaussfilt(R, 6);
    ev = sort(Es(bgIdx));
    quiet = bgIdx(Es(bgIdx) <= ev(max(1, round(qFrac*numel(ev)))));
    if numel(quiet) >= 200, bgIdx = quiet; nN = min(4000, numel(bgIdx)); end
end
pick = bgIdx(randperm(numel(bgIdx), nN));
[py,px] = ind2sub([H W], pick);
th = 2*pi*rand(nN,1);
nS = size(SC,1);
CN = nan(nN, nS); ct = nan(nN,1);
for k = 1:nN
    for q = 1:nS
        CN(k,q) = rawf([px(k) py(k)], th(k), SC(q,1), SC(q,2));
    end
    ct(k) = rawf([px(k) py(k)], th(k), 3, SC(1,2));     % short filter for the tip end
end
mu = nan(1,nS); sd = nan(1,nS);
for q = 1:nS
    v = CN(isfinite(CN(:,q)),q);
    if numel(v) < 50, return; end
    mu(q) = median(v); sd(q) = max(1.4826*median(abs(v - mu(q))), eps);
end
zn = max((CN - mu)./sd, [], 2);
zn = sort(zn(isfinite(zn)));
if numel(zn) < 50, return; end
thrHi = zn(max(1, round(pHi/100*numel(zn))));
thrLo = zn(max(1, round(pLo/100*numel(zn))));
ct = sort(ct(isfinite(ct)));
% The tip is extended 1 px at a time with a short (3 px) filter. Its threshold
% is the SAME strict background percentile as the detection threshold (TipPct,
% default NullPct). It used to be the loose LowPct (90), which noise passes one
% time in ten, so every trace grew by up to the look-ahead beyond its signal.
pTip = gf(p,'TipPct',pHi);
thrTip = ct(max(1, round(pTip/100*numel(ct))));
zfun = @(pos, ang) lineZ(rawf, pos, ang, SC, mu, sd);
dbg.thrHi = thrHi; dbg.thrLo = thrLo; dbg.nullN = numel(zn);
dbg.steerable = useSteer; dbg.scales = SC; dbg.zfun = zfun;       % [zmax, zPerScale] = dbg.zfun(pos, ang)

% ---- 3a. bump seeds
seeds = zeros(0,2); sdir = zeros(0,1); stype = {}; sval = zeros(0,1);
opened = imopen(body, strel('disk', max(1,round(Rb))));
resid = body & ~opened;
if any(resid(:))
    CC = bwconncomp(resid);
    dOp = double(bwdist(opened));
    nearOp = imdilate(opened, strel('disk',1));
    for c = 1:CC.NumObjects
        ix = CC.PixelIdxList{c};
        if numel(ix) < 5, continue; end
        [~,m] = max(dOp(ix));
        [ty,tx] = ind2sub([H W], ix(m));
        an = ix(nearOp(ix));
        if isempty(an)
            a0 = atan2(gy(ty,tx), gx(ty,tx));
        else
            [ay,ax] = ind2sub([H W], an);
            a0 = atan2(ty - mean(ay), tx - mean(ax));
        end
        % The bump axis is only a guess (a filopodium base often makes a tiny,
        % low bump whose axis is meaningless): take the direction with the
        % strongest evidence within +/-90 deg of the outward normal, and keep
        % the axis only when nothing there is significant.
        an0 = atan2(gy(ty,tx), gx(ty,tx));
        if ~isfinite(an0), an0 = a0; end
        aC = an0 + deg2rad(-90:5:90);
        cvB = zfun([tx ty] + seedOff*[cos(an0) sin(an0)], aC);
        [bvB,kB] = max(cvB);
        if isfinite(bvB) && bvB >= thrHi, a0 = aC(kB); end
        seeds(end+1,:) = [tx ty]; sdir(end+1,1) = a0; stype{end+1,1} = 'bump'; sval(end+1,1) = Inf; %#ok<AGROW>
    end
end

% ---- 3b. boundary-scan seeds
B = bwboundaries(body, 8, 'noholes');
angS = deg2rad(-sTol:5:sTol);
for b = 1:numel(B)
    bb = B{b}; nb = size(bb,1);
    if nb < 3*bStep, continue; end
    idx = 1:bStep:nb; nI = numel(idx);
    cB = nan(nI,1); aB = nan(nI,1);
    for q = 1:nI
        y = bb(idx(q),1); x = bb(idx(q),2);
        if x<=2 || y<=2 || x>=W-1 || y>=H-1, continue; end     % body cut by the image border
        a0 = atan2(gy(y,x), gx(y,x));
        p0 = [x y] + seedOff*[cos(a0) sin(a0)];
        cv = zfun(p0, a0 + angS);
        [best,kb] = max(cv);
        if isfinite(best), cB(q) = best; aB(q) = a0 + angS(kb); end
    end
    % local maxima along the boundary (circular), above thrHi
    for q = 1:nI
        if ~(cB(q) >= thrHi), continue; end
        hw = max(1, ceil(sSep/bStep));
        nbh = mod((q-hw:q+hw)-1, nI) + 1;
        if cB(q) >= max(cB(nbh))
            seeds(end+1,:) = [bb(idx(q),2) bb(idx(q),1)]; sdir(end+1,1) = aB(q); %#ok<AGROW>
            stype{end+1,1} = 'edge'; sval(end+1,1) = cB(q); %#ok<AGROW>
        end
    end
end
% (edge seeds next to a bump seed are kept: duplicates are resolved in step 5)
dbg.seeds = seeds; dbg.seedDir = sdir; dbg.seedType = stype;
fate = repmat({'not traced'}, size(seeds,1), 1); seedOf = zeros(0,1);

% ---- 4. trace
angT = deg2rad(-aTol:5:aTol);
for q = 1:size(seeds,1)
    pos = seeds(q,:); d0 = sdir(q); d = d0;
    path = pos; lastSigN = 1; gap = 0; len = 0; cs = []; nSig = 0; nStep = 0; bodyRun = 0;
    while len < maxL
        ac = d + angT;
        ac = ac(abs(atan2(sin(ac-d0), cos(ac-d0))) <= deg2rad(mDev));
        best = -Inf; ba = d;
        if ~isempty(ac)
            cv = zfun(pos, ac);
            [bv,kb] = max(cv);
            if isfinite(bv), best = bv; ba = ac(kb); end
        end
        nStep = nStep + 1;
        % Filopodia are stiff: turn toward the best direction by at most
        % TurnRate deg per px (free within AngleTol over the first 10 px, where
        % the seed direction is still being corrected), and judge the signal
        % ALONG THE DIRECTION ACTUALLY TAKEN, not along the best candidate.
        % Otherwise a trace that has reached the true tip swerves onto a
        % neighbouring filopodium seen at an angle by the look-ahead.
        if isfinite(best)
            dd = atan2(sin(ba-d), cos(ba-d));
            if len >= 10, lim = deg2rad(tRate*st); dd = max(min(dd, lim), -lim); end
            dNew = d + dd;
            best = zfun(pos, dNew);
            if ~isfinite(best), best = -Inf; end
        end
        % RESUMING AFTER A GAP: a dip of one or two steps is tolerated as is,
        % but once the signal has been absent for more than 4 px it only
        % counts again if it is clearly there (ResumeFactor x threshold), so a
        % trace is not carried on by marginal responses beyond its real end.
        if gap > 4 && best < resumeF*thrHi, best = -Inf; end
        if best >= thrHi
            d = dNew;
            gap = 0; bodyRun = 0; nSig = nSig + 1; cs(end+1) = best; %#ok<AGROW>
        elseif len > 6 && dOut(min(max(round(pos(2)),1),H), min(max(round(pos(1)),1),W)) <= eMrg + 1
            % on or under the cell (no evidence is defined there): a filopodium
            % lying along the cell can pass over a lobe of it. Coast straight
            % for up to BodyCross px; the trace survives only if signal resumes
            % on the other side (otherwise the tip stays before the cell).
            bodyRun = bodyRun + st;
            if bodyRun > bCross, break; end
        else
            bodyRun = 0;
            gap = gap + st;
            if gap > mGap, break; end
        end
        pos = pos + st*[cos(d) sin(d)];
        ixp = round(pos(1)); iyp = round(pos(2));
        if ixp < 2 || iyp < 2 || ixp > W-1 || iyp > H-1, break; end
        len = len + st;
        if ~useSteer && len > 6 && body(iyp,ixp), break; end    % raw contrast is defined inside the cell: stop there
        if bCross <= 0 && len > 6 && body(iyp,ixp), break; end   % a trace never passes over the cell (unless BodyCross > 0)
        path(end+1,:) = pos; %#ok<AGROW>
        if best >= thrHi, lastSigN = size(path,1); end
    end
    if lastSigN < 2, fate{q} = 'no significant signal along the seed direction'; continue; end
    path = path(1:lastSigN,:);
    % the last accepted step saw signal somewhere over its look-ahead: walk on
    % 1 px at a time with the short filter until it fails twice in a row
    miss = 0; ext = zeros(0,2); cur = path(end,:);
    for e = 1:LA
        nx = cur + [cos(d) sin(d)];
        if nx(1)<2 || nx(2)<2 || nx(1)>W-1 || nx(2)>H-1, break; end
        if body(round(nx(2)), round(nx(1))), break; end
        if rawf(cur, d, 3, SC(1,2)) >= thrTip
            miss = 0; ext = [ext; nx]; %#ok<AGROW>
        else
            miss = miss + 1; ext = [ext; nx]; %#ok<AGROW>
            if miss >= 2, ext = ext(1:end-2,:); break; end
        end
        cur = nx;
    end
    path = [path; ext];
    Lp = sum(hypot(diff(path(:,1)), diff(path(:,2))));
    if Lp < minL || isempty(cs), fate{q} = sprintf('too short (%.0f px)', Lp); continue; end
    % reach = largest distance from the cell anywhere along the trace (not at
    % the tip: a filopodium lying alongside the cell is still a filopodium)
    reach = max(dOut(sub2ind([H W], min(max(round(path(:,2)),1),H), min(max(round(path(:,1)),1),W))));
    if reach < max(minReach, rFrac*Lp), fate{q} = sprintf('traced %.0f px but never more than %.1f px from the cell', Lp, reach); continue; end
    % concavity bridge: a trace whose continuation beyond the tip runs into
    % the cell within max(MaxGap, AheadClearFrac*L) px is crossing a notch
    % between two lobes of the cell, not leaving it
    if aheadF > 0
        tA = (1:ceil(max(mGap, aheadF*Lp)))';
        xa = round(path(end,1) + tA*cos(d)); ya = round(path(end,2) + tA*sin(d));
        ok = xa >= 1 & ya >= 1 & xa <= W & ya <= H;
        if any(body(sub2ind([H W], ya(ok), xa(ok)))), fate{q} = sprintf('traced %.0f px, rejected as concavity bridge', Lp); continue; end
    end
    k = numel(filo) + 1;
    filo(k).basePos = path(1,:); filo(k).tipPos = path(end,:); filo(k).path = path;
    filo(k).L = Lp; filo(k).ang = atan2(path(end,2)-path(1,2), path(end,1)-path(1,1));
    filo(k).score = mean(cs)/thrHi; filo(k).fracSignal = nSig/max(nStep,1);
    filo(k).seedType = stype{q};
    seedOf(k,1) = q; fate{q} = sprintf('kept (L = %.0f px)', Lp);
end

% ---- 4b. RIDGE-FIRST candidates (steerable mode)
% Independent of the shape of the body mask: the steerable response is
% thinned by non-maximum suppression across the ridge, then segmented with
% HYSTERESIS (strong ridge pixels = above the NullPct percentile of background
% ridge maxima; weak = above LowPct; weak pixels are kept only when connected
% to a strong one). Every ridge segment that comes within ConnectDist of the
% cell becomes a filopodium candidate: its path is the longest geodesic from
% its end nearer the cell, joined to the cell ONLY along its own direction
% (or across the few-px rim margin). It is
% then tested with the same calibrated line statistic as the traces (at least
% MinRidgeFrac of the path significant; the tip is the last significant
% point). Several filopodia fanning out of ONE protrusion are found this way.
if useSteer && gf(p,'RidgeCandidates',true)
    cDist = gf(p,'ConnectDist',12); minFrac = gf(p,'MinRidgeFrac',0.5);
    % A ridge piece may be joined to the cell across a gap of up to
    % ConnectFrac x its own (straight) length, at most MaxConnect px, but ONLY
    % along its own direction: a long strong piece that points at the cell is
    % accepted even if the stretch next to the cell is too dim to detect; a
    % short piece must be close.
    cFrac = gf(p,'ConnectFrac',1); maxConn = max(cDist, gf(p,'MaxConnect',60));
    maxTort = gf(p,'MaxTort',1.15); tortWin = gf(p,'TortWin',20);
    % COHERENCE-ENHANCED RESPONSE E. The raw response of a faint filopodium
    % is broken into short pieces, and noise gives pieces just as strong, so
    % pixel-wise thresholds cannot tell them apart. What differs is alignment
    % over distance. (1) The orientation field is smoothed as a tensor
    % (R cos2theta, R sin2theta; Gaussian CohSigma), so that a gap in a line
    % inherits the orientation of the line around it. (2) E at a pixel is the
    % mean, over +/-CohLen px along that orientation, of the response oriented
    % the same way (R cos^2(theta - orientation)). A line that continues
    % across gaps keeps a high E in the gaps; isotropic noise averages out.
    % NMS and hysteresis are then done on E.
    hC = gf(p,'CohLen',10); sC = gf(p,'CohSigma',3);
    Tq = T; Tq(~isfinite(Tq)) = 0;
    Ts = 0.5*atan2(imgaussfilt(R.*sin(2*Tq), sC), imgaussfilt(R.*cos(2*Tq), sC));
    idxE = find(~body & dOut > eMrg);
    [yE, xE] = ind2sub([H W], idxE);
    cE = cos(Ts(idxE)); sE = sin(Ts(idxE)); c2E = cos(2*Ts(idxE)); s2E = sin(2*Ts(idxE));
    accE = zeros(numel(idxE),1); tE = -hC:2:hC;
    for tq = tE
        Xq = xE + tq*cE; Yq = yE + tq*sE;
        vq = 0.5*(FR(Yq,Xq) + FRa(Yq,Xq).*c2E + FRb(Yq,Xq).*s2E);
        vq(~isfinite(vq)) = 0;
        accE = accE + vq;
    end
    E = zeros(H,W); E(idxE) = accE/numel(tE);
    [XX,YY] = meshgrid(1:W, 1:H);
    nx = cos(Ts + pi/2); ny = sin(Ts + pi/2);
    R1 = interp2(E, XX + nx, YY + ny, 'linear', 0);
    R2 = interp2(E, XX - nx, YY - ny, 'linear', 0);
    isMax = E > 0 & E >= R1 & E >= R2;
    bv = sort(E(bgIdx(isMax(bgIdx))));
    if numel(bv) >= 50
        tHi = bv(max(1, round(pHi/100*numel(bv))));
        pWeak = min(pLo, pHi - 9);                               % weak must stay clearly below strong, whatever NullPct is
        tLo = bv(max(1, round(max(pWeak,1)/100*numel(bv))));
        weak = isMax & E > tLo;  strong = isMax & E > tHi;
        ridge = imreconstruct(strong, weak, 8);                 % hysteresis
        ridge = bwmorph(ridge, 'bridge') & ~body;
        ridge = bwareaopen(ridge, max(3, round(0.5*minL)), 8);
        dbg.ridgeMask = ridge;
        % SPLIT AT JUNCTIONS: where ridges of neighbouring filopodia (or
        % noise) touch, they form one branched network whose longest path
        % wanders from one filopodium to another. The network is thinned and
        % cut at its branch points, so that every unbranched piece is judged
        % on its own; pieces of one filopodium are re-united below because
        % each is extended along its own direction to the cell.
        ridge = bwmorph(ridge, 'thin', Inf);
        ridge = ridge & ~imdilate(bwmorph(ridge, 'branchpoints'), ones(3));
        ridge = bwareaopen(ridge, max(3, round(0.4*minL)), 8);
        if nargout > 1, dbg.R = E; dbg.strongMask = strong; dbg.weakMask = weak; dbg.tHi = tHi; dbg.tLo = tLo; end
        CCr = bwconncomp(ridge, 8);
        [~, nearIdx] = bwdist(body);
        for c = 1:CCr.NumObjects
            ix = CCr.PixelIdxList{c};
            [dmin, m] = min(dOut(ix));
            [ry, rx] = ind2sub([H W], ix);
            % every ridge segment is logged (position = its pixel nearest the
            % cell) with the reason it was kept or dropped, for the Probe
            seeds(end+1,:) = [rx(m) ry(m)]; sdir(end+1,1) = NaN; stype{end+1,1} = 'ridge'; %#ok<AGROW>
            fate{end+1,1} = ''; si = size(seeds,1); %#ok<AGROW>
            if dmin > maxConn, fate{si} = sprintf('ridge piece of %d px, %.0f px from the cell (> MaxConnect %.0f): not attached', numel(ix), dmin, maxConn); continue; end
            r0 = max(1, min(ry)-1); c0 = max(1, min(rx)-1);
            M = false(min(H, max(ry)+1) - r0 + 1, min(W, max(rx)+1) - c0 + 1);
            li = sub2ind(size(M), ry - r0 + 1, rx - c0 + 1); M(li) = true;
            D1 = bwdistgeodesic(M, li(m), 'quasi-euclidean');    % from the end nearest the cell
            d1 = double(D1(li)); d1(~isfinite(d1)) = -1;
            [Lg, mt] = max(d1);
            if Lg < 2, fate{si} = 'ridge segment too small'; continue; end
            % the segment's own two ends (geodesic diameter): A = farthest from
            % the pixel nearest the cell, B = farthest from A. The path runs
            % from the end that is closer to the cell. (Starting at the pixel
            % nearest the cell is wrong when that pixel is in the middle of a
            % segment: half the segment is lost and it gets joined sideways.)
            D2 = bwdistgeodesic(M, li(mt), 'quasi-euclidean');   % from end A
            d2 = double(D2(li)); d2(~isfinite(d2)) = -1;
            [Lg, mb] = max(d2);                                  % end B
            if Lg < 2, fate{si} = 'ridge segment too small'; continue; end
            D3 = bwdistgeodesic(M, li(mb), 'quasi-euclidean');   % from end B
            d3 = double(D3(li));
            on = find(abs(d2 + d3 - Lg) < 0.5);                  % pixels on the geodesic A..B
            [~, o2] = sort(d3(on));
            P = double([rx(on(o2)), ry(on(o2))]);                % B -> A
            if size(P,1) < 3, fate{si} = 'ridge segment too small'; continue; end
            LgFull = Lg;
            if dOut(ry(mt), rx(mt)) < dOut(ry(mb), rx(mb)), P = flipud(P); end   % start at the end nearer the cell
            if size(P,1) >= 5, P = [movmean(P(:,1),5), movmean(P(:,2),5)]; end
            % STIFFNESS: a filopodium does not zigzag. Walking out from the
            % cell, the path is cut where any TortWin-px stretch is longer
            % than MaxTort x its chord (a ridge network of noise wanders; a
            % filopodium, even a curved one, does not).
            cumL = [0; cumsum(hypot(diff(P(:,1)), diff(P(:,2))))];
            cutAt = size(P,1);
            for q = 1:size(P,1)
                q2 = find(cumL >= cumL(q) + tortWin, 1);
                if isempty(q2), break; end
                if (cumL(q2) - cumL(q)) > maxTort*hypot(P(q2,1)-P(q,1), P(q2,2)-P(q,2)), cutAt = q; break; end
            end
            P = P(1:cutAt,:);
            if size(P,1) < 3, fate{si} = sprintf('ridge segment (%.0f px) zigzags right at its start (MaxTort %.2f)', LgFull, maxTort); continue; end
            cutNote = ''; if cutAt < numel(cumL), cutNote = sprintf(', cut at %.0f of %.0f px for zigzag', cumL(cutAt), cumL(end)); end
            % join to the cell: along the segment's own direction, else nearest cell pixel
            Lseg = sum(hypot(diff(P(:,1)), diff(P(:,2))));
            cEff = max(cDist, min(maxConn, cFrac*Lseg));         % allowed gap for THIS piece
            kq = min(size(P,1), 15); u = P(1,:) - P(kq,:); nu = norm(u); bpt = [];
            if nu > 0
                u = u/nu;
                % Only the part of the extension that runs in the open (beyond
                % the rim zone) counts against the allowed gap: next to the
                % cell the ridge evidence is suppressed on purpose, so a
                % filopodium lying along the cell edge cannot show there. The
                % whole extension is limited to MaxConnect.
                nOpen = 0;
                for q = 1:ceil(maxConn) + 2
                    pt = P(1,:) + q*u; xi = round(pt(1)); yi = round(pt(2));
                    if xi < 1 || yi < 1 || xi > W || yi > H, break; end
                    if body(yi,xi), bpt = pt; break; end
                    if dOut(yi,xi) > rimW + 2, nOpen = nOpen + 1; if nOpen > cEff + 2, break; end, end
                end
            end
            if isempty(bpt)
                % the piece does not point at the cell. Join to the nearest
                % cell pixel only if its near end is within ConnectDist (the
                % base value, not the length-scaled one): a longer sideways
                % join would invent a shaft that is not there.
                pr = [min(max(round(P(1,1)),1),W), min(max(round(P(1,2)),1),H)];
                if dOut(pr(2),pr(1)) > cDist
                    fate{si} = sprintf('ridge piece (%.0f px straight%s) does not reach the cell: its near end is %.0f px away and its extension misses the cell within %.0f px', Lseg, cutNote, dOut(pr(2),pr(1)), cEff);
                    continue;
                end
                [by, bx] = ind2sub([H W], double(nearIdx(pr(2),pr(1))));
                bpt = [bx by];
            end
            gapB = norm(bpt - P(1,:));
            if gapB > maxConn + 2, fate{si} = sprintf('ridge piece (%.0f px straight%s): join to the cell would be %.0f px (> MaxConnect)', Lseg, cutNote, gapB); continue; end
            nIn = max(1, round(gapB/st));
            P = [bpt + ((0:nIn-1)'/nIn).*(P(1,:) - bpt); P]; %#ok<AGROW>
            % test with the calibrated line statistic; tip = last significant point
            n = size(P,1); zz = nan(n,1);
            for q = 1:2:n-1
                q2 = min(n, q+3);
                zz(q) = zfun(P(q,:), atan2(P(q2,2)-P(q,2), P(q2,1)-P(q,1)));
            end
            sig = zz >= thrHi;
            lastS = find(sig, 1, 'last');
            if isempty(lastS), fate{si} = sprintf('ridge segment (%.0f px%s): no significant line signal along it (max z %.1f, threshold %.1f)', LgFull, cutNote, max(zz), thrHi); continue; end
            % significant fraction of the RIDGE part (the join to the cell is
            % bounded separately, by the piece's own length)
            inR = false(n,1); inR(min(n, nIn+1):lastS) = true;
            fracS = nnz(sig & inR)/max(nnz(isfinite(zz) & inR), 1);
            if nnz(sig & inR)*2 < 0.5*minL, fate{si} = sprintf('ridge candidate: only %.0f px of significant ridge', nnz(sig & inR)*2); continue; end
            P = P(1:min(n, lastS+2),:);
            Lp = sum(hypot(diff(P(:,1)), diff(P(:,2))));
            if Lp < minL, fate{si} = sprintf('ridge candidate too short: %.0f px to its last significant point (< MinLen %.0f)%s', Lp, minL, cutNote); continue; end
            if fracS < minFrac, fate{si} = sprintf('ridge candidate (%.0f px%s): only %.0f%% of it significant (< MinRidgeFrac)', Lp, cutNote, 100*fracS); continue; end
            reach = max(dOut(sub2ind([H W], min(max(round(P(:,2)),1),H), min(max(round(P(:,1)),1),W))));
            if reach < max(minReach, rFrac*Lp), fate{si} = sprintf('ridge candidate (%.0f px) never more than %.1f px from the cell', Lp, reach); continue; end
            k = numel(filo) + 1;
            filo(k).basePos = P(1,:); filo(k).tipPos = P(end,:); filo(k).path = P;
            filo(k).L = Lp; filo(k).ang = atan2(P(end,2)-P(1,2), P(end,1)-P(1,1));
            filo(k).score = mean(zz(sig))/thrHi; filo(k).fracSignal = fracS; filo(k).seedType = 'ridge';
            seeds(si,:) = P(1,:); sdir(si,1) = filo(k).ang;
            fate{si} = sprintf('kept (L = %.0f px%s)', Lp, cutNote); seedOf(k,1) = si;
        end
        dbg.seeds = seeds; dbg.seedDir = sdir; dbg.seedType = stype;
    end
end

% ---- 5. no branches / duplicates: rank by evidence, drop traces that share a
% base, a trunk or a tip with a better one. A candidate with strong evidence
% (score >= StrongScore) may share a base region with a better one (filopodia
% fanning out of one protrusion); weak ones may not (false side branches).
strongS = gf(p,'StrongScore',1.5);
if numel(filo) > 1
    [~,o] = sort([filo.score].*[filo.L],'descend'); filo = filo(o); seedOf = seedOf(o);
    keep = true(numel(filo),1);
    for a = 2:numel(filo)
        Pa = filo(a).path;
        for b = find(keep(1:a-1))'
            Pb = filo(b).path;
            if hypot(filo(a).tipPos(1)-filo(b).tipPos(1), filo(a).tipPos(2)-filo(b).tipPos(2)) < mrg
                keep(a) = false; why = 'same tip as'; break;
            end
            if filo(a).score < strongS && hypot(filo(a).basePos(1)-filo(b).basePos(1), filo(a).basePos(2)-filo(b).basePos(2)) < bSep
                keep(a) = false; why = 'weak and same base as'; break;
            end
            D = hypot(Pa(:,1) - Pb(:,1)', Pa(:,2) - Pb(:,2)');
            if mean(min(D,[],2) < 3) > 0.3, keep(a) = false; why = 'overlaps'; break; end
            % crossing or touching a better trace, not counting the stretch
            % near either base (filopodia of one fan converge there)
            fa = hypot(Pa(:,1)-Pa(1,1), Pa(:,2)-Pa(1,2)) > 1.5*bSep;
            fb = hypot(Pb(:,1)-Pb(1,1), Pb(:,2)-Pb(1,2)) > 1.5*bSep;
            if any(fa) && any(fb) && min(min(D(fa,fb))) < xDist, keep(a) = false; why = 'crosses'; break; end
        end
        if ~keep(a)
            fate{seedOf(a)} = sprintf('traced %.0f px (score %.2f), removed: %s a better trace (L = %.0f px, score %.2f, base %.0f,%.0f)', ...
                filo(a).L, filo(a).score, why, filo(b).L, filo(b).score, filo(b).basePos);
        end
    end
    filo = filo(keep);
end
dbg.seedFate = fate;
end

% ===================================================================
function c = lineContrast(I, pos, ang, LA, sw)
% For each direction in ang (1 x K): mean along the next LA px minus the
% BRIGHTER of two parallel side lines at +/- sw px. c is 1 x K; NaN where a
% line leaves the image.
ang = ang(:)';                       % 1 x K
t = (1:LA)';                         % LA x 1
dx = cos(ang); dy = sin(ang);
X = pos(1) + t*dx;  Y = pos(2) + t*dy;          % LA x K
vc = interp2(I, X, Y, 'linear', NaN);
vl = interp2(I, X - sw*dy, Y + sw*dx, 'linear', NaN);
vr = interp2(I, X + sw*dy, Y - sw*dx, 'linear', NaN);
c = mean(vc,1) - max(mean(vl,1), mean(vr,1));
end

function c = steerLine(FR, FRa, FRb, pos, ang, LA)
% oriented steerable evidence: mean over the next LA px of R*cos^2(theta-ang),
% for each direction in ang (1 x K)
ang = ang(:)';
t = (1:LA)';
X = pos(1) + t*cos(ang);  Y = pos(2) + t*sin(ang);       % LA x K
r  = FR(Y, X);
ra = FRa(Y, X);
rb = FRb(Y, X);
c = mean(0.5*(r + ra.*cos(2*ang) + rb.*sin(2*ang)), 1);
end

function [z, zs] = lineZ(rawf, pos, ang, SC, mu, sd)
% max over scales of the z-scored line contrast; z is 1 x K (K directions),
% zs is nScales x K
K = numel(ang); nS = size(SC,1);
zs = nan(nS, K);
for q = 1:nS
    zs(q,:) = (rawf(pos, ang, SC(q,1), SC(q,2)) - mu(q)) / sd(q);
end
z = max(zs, [], 1);
end

function v = gf(s,n,d), if isfield(s,n)&&~isempty(s.(n)), v=s.(n); else, v=d; end, end
