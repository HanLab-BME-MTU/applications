function [filo, dbg] = detectFilopodiaMorph(img, bodyMask, p)
%DETECTFILOPODIAMORPH  Morphology-based filopodia detection for one frame:
%finds filopodia as thin lines of signal that leave the cell body, without
%needing a bright punctum at the tip.
%
%   [filo, dbg] = detectFilopodiaMorph(img, bodyMask, p)
%
% METHOD
%  1. SHAFT EVIDENCE. For a point and a direction, the contrast is the mean
%     intensity over the next LookAhead px along the direction minus the mean
%     of two parallel lines SideOffset px to either side (a line filter that
%     ignores uniform background and broad gradients).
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
%     best direction within +/- AngleTol of the current one is taken
%     (total deviation from the start limited to MaxDev). While contrast is
%     below thrHi the trace coasts straight for up to MaxGap px (dim stretch,
%     or a gap before a tip punctum); the tip is the end of the last stretch
%     with significant signal.
%  5. Keep traces of length >= MinLen; merge duplicates (tips closer than
%     MergeDist: the longer one stays).
%
% p fields (px unless noted; all optional): SmoothSigma 1, LookAhead 6,
%   SideOffset 4, Step 2, AngleTol 20 (deg), SeedAngleTol 30, MaxDev 60,
%   MaxGap 10, MinLen 6, MaxLen 200, BumpRadius 12, BoundaryStep 3,
%   NullPct 99, LowPct 90, MergeDist 4
% filo(k): basePos [x y], tipPos, path (N x 2, base -> tip), L (px, arc
%   length), ang (rad, base -> tip), score (mean contrast / thrHi),
%   fracSignal (fraction of steps above thrHi), seedType ('bump'|'edge')
% dbg: thrHi, thrLo, seeds (n x 2), nullN
% Sangyoon J. Han / 2026

if nargin < 3, p = struct(); end
sg   = gf(p,'SmoothSigma',1);   LA   = gf(p,'LookAhead',6);   sw = gf(p,'SideOffset',4);
st   = gf(p,'Step',2);          aTol = gf(p,'AngleTol',20);   sTol = gf(p,'SeedAngleTol',30);
mDev = gf(p,'MaxDev',60);       mGap = gf(p,'MaxGap',10);     minL = gf(p,'MinLen',6);
maxL = gf(p,'MaxLen',200);      Rb   = gf(p,'BumpRadius',12); bStep = gf(p,'BoundaryStep',3);
pHi  = gf(p,'NullPct',99);      pLo  = gf(p,'LowPct',90);     mrg = gf(p,'MergeDist',4);

filo = struct('basePos',{},'tipPos',{},'path',{},'L',{},'ang',{},'score',{},'fracSignal',{},'seedType',{});
dbg = struct('thrHi',NaN,'thrLo',NaN,'seeds',zeros(0,2),'nullN',0);
img = double(img); body = logical(bodyMask);
if ~any(body(:)), return; end
[H,W] = size(img);
I = imgaussfilt(img, max(sg, 0.01));
dOut = double(bwdist(body));
phi = imgaussfilt(dOut - double(bwdist(~body)), 2);      % > 0 outside
[gx,gy] = gradient(phi);                                 % outward normal field

% ---- 2. null distribution of the contrast in the background
bgIdx = find(dOut > max(30, 2*LA) & dOut < Inf);
rng(1);                                                   % reproducible thresholds
nN = min(4000, numel(bgIdx));
if nN < 200
    bgIdx = find(~body & dOut > LA + sw); nN = min(4000, numel(bgIdx));
end
if nN < 50, return; end
pick = bgIdx(randperm(numel(bgIdx), nN));
[py,px] = ind2sub([H W], pick);
cn = nan(nN,1); th = 2*pi*rand(nN,1);
for k = 1:nN
    cn(k) = lineContrast(I, [px(k) py(k)], th(k), LA, sw);
end
cn = sort(cn(isfinite(cn)));
if numel(cn) < 50, return; end
thrHi = cn(max(1, round(pHi/100*numel(cn))));
thrLo = cn(max(1, round(pLo/100*numel(cn))));
dbg.thrHi = thrHi; dbg.thrLo = thrLo; dbg.nullN = numel(cn);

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
        p0 = [x y] + 2*[cos(a0) sin(a0)];
        best = -Inf; ba = a0;
        for a = a0 + angS
            cv = lineContrast(I, p0, a, LA, sw);
            if cv > best, best = cv; ba = a; end
        end
        cB(q) = best; aB(q) = ba;
    end
    % local maxima along the boundary (circular), above thrHi
    for q = 1:nI
        if ~(cB(q) >= thrHi), continue; end
        nbh = mod((q-2:q+2)-1, nI) + 1;
        if cB(q) >= max(cB(nbh))
            seeds(end+1,:) = [bb(idx(q),2) bb(idx(q),1)]; sdir(end+1,1) = aB(q); %#ok<AGROW>
            stype{end+1,1} = 'edge'; sval(end+1,1) = cB(q); %#ok<AGROW>
        end
    end
end
% drop edge seeds that sit on a bump seed
keepS = true(size(sdir));
ib = find(strcmp(stype,'bump'));
for q = find(strcmp(stype,'edge'))'
    if ~isempty(ib) && min(hypot(seeds(ib,1)-seeds(q,1), seeds(ib,2)-seeds(q,2))) < 5, keepS(q) = false; end
end
seeds = seeds(keepS,:); sdir = sdir(keepS); stype = stype(keepS);
dbg.seeds = seeds;

% ---- 4. trace
angT = deg2rad(-aTol:5:aTol);
for q = 1:size(seeds,1)
    pos = seeds(q,:); d0 = sdir(q); d = d0;
    path = pos; lastSigN = 1; gap = 0; len = 0; cs = []; nSig = 0; nStep = 0;
    while len < maxL
        best = -Inf; ba = d;
        for a = d + angT
            if abs(atan2(sin(a-d0), cos(a-d0))) > deg2rad(mDev), continue; end
            cv = lineContrast(I, pos, a, LA, sw);
            if cv > best, best = cv; ba = a; end
        end
        nStep = nStep + 1;
        if best >= thrHi
            d = atan2(0.6*sin(d)+0.4*sin(ba), 0.6*cos(d)+0.4*cos(ba));
            gap = 0; nSig = nSig + 1; cs(end+1) = best; %#ok<AGROW>
        else
            gap = gap + st;
            if gap > mGap, break; end
        end
        pos = pos + st*[cos(d) sin(d)];
        ixp = round(pos(1)); iyp = round(pos(2));
        if ixp < 2 || iyp < 2 || ixp > W-1 || iyp > H-1, break; end
        len = len + st;
        if len > 6 && body(iyp,ixp), break; end                 % ran back into the cell
        path(end+1,:) = pos; %#ok<AGROW>
        if gap == 0, lastSigN = size(path,1); end
    end
    if lastSigN < 2, continue; end
    path = path(1:lastSigN,:);
    % the last accepted step saw signal over the next LookAhead px: extend the
    % tip while the short-range contrast stays above thrLo
    for e = 1:LA
        if lineContrast(I, path(end,:), d, 2, sw) < thrLo, break; end
        nx = path(end,:) + [cos(d) sin(d)];
        if nx(1)<2 || nx(2)<2 || nx(1)>W-1 || nx(2)>H-1, break; end
        path(end+1,:) = nx; %#ok<AGROW>
    end
    Lp = sum(hypot(diff(path(:,1)), diff(path(:,2))));
    if Lp < minL || isempty(cs), continue; end
    k = numel(filo) + 1;
    filo(k).basePos = path(1,:); filo(k).tipPos = path(end,:); filo(k).path = path;
    filo(k).L = Lp; filo(k).ang = atan2(path(end,2)-path(1,2), path(end,1)-path(1,1));
    filo(k).score = mean(cs)/thrHi; filo(k).fracSignal = nSig/max(nStep,1);
    filo(k).seedType = stype{q};
end

% ---- 5. merge duplicates (same tip): keep the longer
if numel(filo) > 1
    [~,o] = sort([filo.L],'descend'); filo = filo(o);
    T = cat(1, filo.tipPos); keep = true(numel(filo),1);
    for a = 2:numel(filo)
        d = hypot(T(1:a-1,1)-T(a,1), T(1:a-1,2)-T(a,2));
        if any(d(keep(1:a-1)) < mrg), keep(a) = false; end
    end
    filo = filo(keep);
end
end

% ===================================================================
function c = lineContrast(I, pos, ang, LA, sw)
% mean along the next LA px in direction ang minus the mean of two parallel
% side lines at +/- sw px. NaN if any line leaves the image.
t = (1:LA)';
dx = cos(ang); dy = sin(ang);
X = pos(1) + t*dx; Y = pos(2) + t*dy;
Xs = [X; X - sw*dy; X + sw*dy];
Ys = [Y; Y + sw*dx; Y - sw*dx];
v = interp2(I, Xs, Ys, 'linear', NaN);
c = mean(v(1:LA)) - 0.5*(mean(v(LA+1:2*LA)) + mean(v(2*LA+1:3*LA)));
end

function v = gf(s,n,d), if isfield(s,n)&&~isempty(s.(n)), v=s.(n); else, v=d; end, end
