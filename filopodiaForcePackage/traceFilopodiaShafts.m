function out = traceFilopodiaShafts(tipXY, bodyMask, theta, res, shaftMask, p)
%TRACEFILOPODIASHAFTS  Per-frame shaft tracing shared by the P4 worker
%(classifyMovieFilopodia) and the P4 settings preview, so both always agree.
%
% For every tip the shaft is found in two stages:
%   1. RIDGE-GUIDED: the P1 steerable-filter ridge mask (shaftMask), dilated
%      by RidgeBridge px to close small gaps, defines a corridor. The
%      geodesic distance from the cell body through that corridor is
%      computed once per frame (bwdistgeodesic); each tip snaps to the nearest
%      corridor pixel (within RidgeSnap px) and descends the distance map to
%      the body. This follows curved shafts and needs NO assumption about the
%      angle to the local edge normal. The path is accepted if its length is
%      <= MaxShaftLen and its tortuosity (path length / chord) is
%      <= MaxTortuosity.
%   2. STRAIGHT FALLBACK: otherwise rays are cast over +/-BodyMaxAngle around
%      the body-ward direction; the ray is scored by ridge alignment
%      (|cos(theta - ray)| weighted by ridge strength), minus LenPenalty*L/Max
%      and a weak WAngle penalty for deviating from the edge normal (a soft
%      prior, not a gate).
% If MergeTips is true, a tip that lies on the shaft of a longer tip in the
% same frame (within MergeDist px of its path, not beyond its end) gets
% mergedInto = index of that tip (it is the same filopodium).
%
%   out = traceFilopodiaShafts(tipXY, bodyMask, theta, res, shaftMask, p)
%
% theta/res/shaftMask may be [] (then only the straight fallback runs).
% out(i): tipPos, basePos, path (M x 2, tip->base), L (px, arc length),
%         ang (chord angle, rad), mode ('ridge'|'straight'|'none'), ok,
%         mergedInto (0 = none), support (fraction of path on ridge evidence)
% Sangyoon J. Han / 2026

tipXY = double(tipXY);
n = size(tipXY,1);
out = repmat(struct('tipPos',[NaN NaN],'basePos',[NaN NaN],'path',[], ...
    'L',NaN,'ang',NaN,'mode','none','ok',false,'mergedInto',0,'support',NaN), n, 1);
for i = 1:n, out(i).tipPos = tipXY(i,:); end
if n==0 || isempty(bodyMask) || ~any(bodyMask(:)), return; end

[H,W] = size(bodyMask);
if ~isempty(theta), theta = double(theta); end
if ~isempty(res),   res   = double(res);   end
maxLen   = gf(p,'MaxShaftLen',200);
bodyMaxD = min(gf(p,'BodyMaxAngle',150),180);
minTipD  = gf(p,'MinTipDist',6);
lenPen   = gf(p,'LenPenalty',0.6);
wAngle   = gf(p,'WAngle',0.1);
angStep  = gf(p,'StraightAngleStep',3);
useRidge = gf(p,'RidgeGuide',true) && ~isempty(shaftMask) && any(shaftMask(:));
bridge   = gf(p,'RidgeBridge',2);
snapR    = gf(p,'RidgeSnap',6);
maxTort  = gf(p,'MaxTortuosity',1.5);
haveRes  = ~isempty(theta) && ~isempty(res);

dOut = double(bwdist(bodyMask));
[gx,gy] = gradient(dOut);          % gradient returns [d/dx, d/dy]
cen = regionprops(bodyMask,'Centroid'); bc = cen(1).Centroid;

Dg = [];
if useRidge
    allowed = imdilate(shaftMask & ~bodyMask, strel('disk',max(0,round(bridge)))) & ~bodyMask;
    Dg = bwdistgeodesic(allowed | bodyMask, bodyMask, 'quasi-euclidean');
end
resRef = 1;
if haveRes
    rv = res(shaftMask & ~bodyMask);
    if isempty(rv), rv = res(~bodyMask); end
    if ~isempty(rv), resRef = max(prctile(rv(:),90), eps); end
end

for i = 1:n
    x0 = tipXY(i,1); y0 = tipXY(i,2);
    ix = min(max(round(x0),1),W); iy = min(max(round(y0),1),H);
    if bodyMask(iy,ix) || dOut(iy,ix) < minTipD, continue; end
    gdir = -[gx(iy,ix), gy(iy,ix)];
    if norm(gdir) < 1e-6, gdir = [bc(1)-x0, bc(2)-y0]; end
    bAng = atan2(gdir(2),gdir(1));

    % ---- 1. ridge-guided path
    if useRidge
        path = ridgePath(Dg, x0, y0, snapR, maxLen);
        if ~isempty(path)
            L = sum(hypot(diff(path(:,1)),diff(path(:,2))));
            chord = hypot(path(end,1)-x0, path(end,2)-y0);
            ang = atan2(path(end,2)-y0, path(end,1)-x0);
            if L <= maxLen && chord > 0 && L/chord <= maxTort ...
                    && cos(ang-bAng) >= cos(deg2rad(bodyMaxD))
                out(i).path = path; out(i).basePos = path(end,:); out(i).L = L;
                out(i).ang = ang; out(i).mode = 'ridge'; out(i).ok = true;
                continue;
            end
        end
    end

    % ---- 2. straight fallback
    angs = bAng + deg2rad(-bodyMaxD:angStep:bodyMaxD);
    s = 1:1.5:maxLen;
    X = x0 + cos(angs(:))*s;  Y = y0 + sin(angs(:))*s;
    IX = round(X); IY = round(Y);
    inb  = cumprod(double(IX>=1 & IX<=W & IY>=1 & IY<=H),2) > 0;
    lin  = sub2ind([H W], min(max(IY,1),H), min(max(IX,1),W));
    hit  = bodyMask(lin) & inb;
    [anyHit,k] = max(double(hit),[],2); anyHit = anyHit > 0;
    if ~any(anyHit), continue; end
    pre = inb & (cumsum(hit,2)==0);
    if haveRes
        Aln = abs(cos(theta(lin) - angs(:))) .* min(res(lin)/resRef, 1);
    else
        Aln = ones(size(lin));
    end
    npre = max(sum(pre,2),1);
    sc = sum(Aln.*pre,2)./npre - lenPen*(s(k)'/maxLen) ...
         - wAngle*abs(atan2(sin(angs(:)-bAng),cos(angs(:)-bAng)))/pi;
    sc(~anyHit) = -inf;
    [~,b] = max(sc);
    Lb = s(k(b));
    out(i).basePos = [X(b,k(b)) Y(b,k(b))];
    out(i).path = [x0 y0; out(i).basePos];
    out(i).L = Lb; out(i).ang = angs(b); out(i).mode = 'straight'; out(i).ok = true;
end

% ---- ridge support of every traced shaft (fraction of the path on a ridge)
if ~isempty(shaftMask) && any(shaftMask(:))
    nearR = imdilate(shaftMask & ~bodyMask, strel('disk',max(0,round(gf(p,'SupportTol',2)))));
    for i = 1:n
        if out(i).ok, out(i).support = pathRidgeSupport(out(i).path, nearR); end
    end
end

% ---- same-frame merge of tips that sit on a longer tip's shaft
if gf(p,'MergeTips',true)
    mergeD = gf(p,'MergeDist',5);
    okI = find([out.ok]);
    [~,o] = sort([out(okI).L],'descend'); okI = okI(o);
    for a = 1:numel(okI)
        i = okI(a);
        for b = 1:a-1
            j = okI(b);
            if out(j).mergedInto ~= 0, continue; end
            [d,sPos] = pathDistance(out(i).tipPos, out(j).path);
            if d <= mergeD && sPos <= out(j).L + mergeD
                out(i).mergedInto = j; break;
            end
        end
    end
end
end

% ===================================================================
function path = ridgePath(Dg, x0, y0, snapR, maxLen)
% snap tip to nearest reachable corridor pixel, then descend the geodesic
% distance map to the body (D == 0).
path = [];
[H,W] = size(Dg);
cx = round(x0); cy = round(y0);
r = ceil(snapR);
ys = max(1,cy-r):min(H,cy+r); xs = max(1,cx-r):min(W,cx+r);
Dw = Dg(ys,xs);
[XX,YY] = meshgrid(xs,ys);
dd = hypot(XX-x0, YY-y0);
valid = isfinite(Dw) & Dw > 0 & dd <= snapR & Dw <= maxLen*1.5;
if ~any(valid(:)), return; end
dd(~valid) = inf;
[~,k] = min(dd(:));
py = YY(k); px = XX(k);
pts = [x0 y0; px py];
cur = Dg(py,px);
for it = 1:ceil(maxLen*1.5)
    if cur == 0, break; end
    r1 = max(1,py-1); r2 = min(H,py+1); c1 = max(1,px-1); c2 = min(W,px+1);
    blk = Dg(r1:r2,c1:c2);
    [m,kk] = min(blk(:));
    if ~(m < cur), return; end          % stuck: no descent
    [ri,ci] = ind2sub(size(blk),kk);
    py = r1+ri-1; px = c1+ci-1; cur = m;
    pts(end+1,:) = [px py]; %#ok<AGROW>
end
if cur ~= 0, return; end
% light smoothing of interior points (ends fixed)
if size(pts,1) >= 5
    ps = pts;
    for pass = 1:3                      % 3 passes of a 3-point mean, ends fixed
        for c = 1:2
            tmp = conv(ps(:,c),ones(3,1)/3,'same');
            ps(2:end-1,c) = tmp(2:end-1);
        end
        ps(1,:) = pts(1,:); ps(end,:) = pts(end,:);
    end
    pts = ps;
end
path = double(pts);
end

function v = gf(s,n,d), if isfield(s,n)&&~isempty(s.(n)), v=s.(n); else, v=d; end, end
