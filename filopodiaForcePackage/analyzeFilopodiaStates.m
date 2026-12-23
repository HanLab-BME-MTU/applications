function states = analyzeFilopodiaStates(movieData, filoSamples, filopodia, forceField, iChan, p)
%ANALYZEFILOPODIASTATES  Time-resolved state of every filopodium (extending /
%stalled / retracting) with talin localization, traction and the dynamics of
%the adjacent cell edge. Called at the end of Process 5.
%
% STATE (Urbancic et al., JCB 2017, Filopodyan): tip movement projected on the
% filopodium axis (base -> tip), rolling mean over StateSmooth_s (10 s);
%   > +StateVelThresh_nmps (32.5 nm/s)  extending  (state = +1)
%   < -StateVelThresh_nmps              retracting (state = -1)
%   otherwise                           stalled    (state =  0)
%
% Per frame, for each filopodium (states.filo(f), 1 x nFrames vectors):
%   tipVel, baseVel (nm/s, + = outward along the axis), dLdt (nm/s), state
%   edgeVel   protrusion velocity of the cell edge at the base (nm/s, + =
%             protrusion), from the signed distance map of the P1 cell mask
%             at t-w and t+w
%   localEdgeForce  mean traction (Pa) at force nodes in the edge band within
%             LocalEdgeRIn_nm..LocalEdgeROut_nm of the base (adjacent edge)
%   localEdgeTalinN  talin in that same adjacent edge band (normalized)
%   tipTalinN, baseTalinN  talin normalized per frame: (I - background) /
%             (mean cell body - background); comparable between cells
%   talinCentroid  background-subtracted talin centroid along the shaft
%             (0 = tip, 1 = base)
% Per filopodium scalars: fracExt/fracStall/fracRetr, <metric>_ext/_stall/
%   _retr (median of the metric over the frames in that state, >= 2 frames),
%   dExtRetr_<metric> (extending minus retracting, within the filopodium),
%   Pearson r between time series (>= 8 frames), basePaPerTalin.
% Sangyoon J. Han / 2026

pix = movieData.pixelSize_;    if isempty(pix), pix = 1; end
dt  = movieData.timeInterval_; if isempty(dt) || dt <= 0, dt = 1; end
nF  = movieData.nFrames_;
vThr    = gfd(p,'StateVelThresh_nmps',32.5);
smooth_s= gfd(p,'StateSmooth_s',10);
nS      = max(1, round(smooth_s/dt));               % rolling-mean window (frames)
w       = max(1, round(smooth_s/(2*dt)));           % half window for edge velocity
bandPx  = max(1, gfd(p,'EdgeBandWidth_nm',2000)/pix);
rIn     = gfd(p,'LocalEdgeRIn_nm',1000)/pix;
rOut    = gfd(p,'LocalEdgeROut_nm',3000)/pix;
minPerState = 2; minCorr = 8;

metrics = {'tipForce','baseForce','localEdgeForce','tipTalinN','baseTalinN','localEdgeTalinN','talinCentroid'};
states = struct('filo',[],'params',struct('StateVelThresh_nmps',vThr,'StateSmooth_s',smooth_s, ...
    'smoothFrames',nS,'edgeHalfWindowFrames',w,'dt',dt,'pixelSize_nm',pix), ...
    'bgByFrame',nan(1,nF),'cellMeanByFrame',nan(1,nF));
nFil = numel(filoSamples);
if nFil == 0, return; end

iSeg = movieData.getProcessIndex('FilopodiaSegmentationProcess',1,0);
segOutDir = movieData.processes_{iSeg}.funParams_.OutputDirectory;

% ---- observation list (one row per filopodium-frame)
nObs = 0; for f = 1:nFil, nObs = nObs + numel(filoSamples(f).frames); end
oF = zeros(nObs,1); oJ = zeros(nObs,1); oT = zeros(nObs,1); oX = zeros(nObs,1); oY = zeros(nObs,1);
c = 0;
for f = 1:nFil
    n = numel(filoSamples(f).frames);
    idx = c + (1:n)';
    oF(idx) = f; oJ(idx) = (1:n)'; oT(idx) = double(filoSamples(f).frames(:));
    bp = double(filopodia(f).basePos);
    oX(idx) = bp(:,1); oY(idx) = bp(:,2);
    c = c + n;
end
phiPlus = nan(nObs,1); phiMinus = nan(nObs,1); locF = nan(nObs,1); locI = nan(nObs,1);
bg = nan(1,nF); cm = nan(1,nF);

progressText(0,'Filopodia states','Filopodia P5 states');
[~, anaWin] = applyFilopodiaAnalysisWindow(movieData, []);
for s = 1:nF
    if ~anaWin.frames(s), continue; end
    fn = fullfile(segOutDir, sprintf('filoSeg_frame_%04d.mat', s));
    if exist(fn,'file') ~= 2, continue; end
    S = load(fn,'bodyMask'); body = logical(S.bodyMask);
    if ~any(body(:)), continue; end
    [H,W] = size(body);
    phi = double(bwdist(~body)) - double(bwdist(body));      % > 0 inside the cell
    img = loadFilopodiaImage(movieData, iChan, s);
    bg(s) = median(img(~body)); cm(s) = mean(img(body));

    iP = find(oT + w == s); iM = find(oT - w == s);
    if ~isempty(iP), phiPlus(iP)  = phi(sub2ind([H W], clampi(oY(iP),H), clampi(oX(iP),W))); end
    if ~isempty(iM), phiMinus(iM) = phi(sub2ind([H W], clampi(oY(iM),H), clampi(oX(iM),W))); end

    i0 = find(oT == s);
    % talin in the adjacent edge band (same annulus as the local edge traction)
    rW = ceil(rOut);
    for q = 1:numel(i0)
        xb = oX(i0(q)); yb = oY(i0(q));
        rr = max(1,round(yb)-rW):min(H,round(yb)+rW); cc2 = max(1,round(xb)-rW):min(W,round(xb)+rW);
        if isempty(rr) || isempty(cc2), continue; end
        [XX,YY] = meshgrid(cc2, rr);
        dd = hypot(XX - xb, YY - yb);
        sub = phi(rr,cc2);
        mk = sub > 0 & sub <= bandPx & dd >= rIn & dd <= rOut;
        if nnz(mk) >= 5
            im = img(rr,cc2); locI(i0(q)) = mean(im(mk));
        end
    end
    if ~isempty(i0) && ~isempty(forceField) && numel(forceField) >= s && ~isempty(forceField(s).pos)
        P = double(forceField(s).pos); V = double(forceField(s).vec);
        ok = all(isfinite(P),2) & all(isfinite(V),2);
        ix = round(P(:,1)); iy = round(P(:,2));
        ok = ok & ix>=1 & ix<=W & iy>=1 & iy<=H;
        P = P(ok,:); V = V(ok,:); ix = ix(ok); iy = iy(ok);
        if ~isempty(P)
            ph = phi(sub2ind([H W], iy, ix));
            inBand = ph > 0 & ph <= bandPx;
            Pb = P(inBand,:); mb = hypot(V(inBand,1), V(inBand,2));
            for q = 1:numel(i0)
                if isempty(Pb), break; end
                d = hypot(Pb(:,1) - oX(i0(q)), Pb(:,2) - oY(i0(q)));
                sel = d >= rIn & d <= rOut;
                if any(sel), locF(i0(q)) = mean(mb(sel)); end
            end
        end
    end
    progressText(s/nF,'Filopodia states');
end
states.bgByFrame = bg; states.cellMeanByFrame = cm;
edgeV = (phiPlus - phiMinus) * pix / (2*w*dt);              % nm/s, + = protrusion

% ---- per filopodium
flds = [{'tipTrackId','frames','tipVel','baseVel','dLdt','state','edgeVel','localEdgeForce','localEdgeTalinN', ...
    'tipTalinN','baseTalinN','talinCentroid','fracExt','fracStall','fracRetr','edgeVelMed', ...
    'tipTalinN_mean','baseTalinN_mean','basePaPerTalin', ...
    'r_centroid_tipVel','r_tipTalin_tipVel','r_tipForce_tipVel','r_baseForce_edgeVel','r_baseTalin_baseForce'}, ...
    strcat(metrics,'_ext'), strcat(metrics,'_stall'), strcat(metrics,'_retr'), strcat('dExtRetr_',metrics)];
cc = [flds; repmat({{}},1,numel(flds))];
filo = struct(cc{:});
c = 0;
for f = 1:nFil
    sm = filoSamples(f);
    fr = double(sm.frames(:)'); n = numel(fr);
    idx = c + (1:n); c = c + n;
    tip = double(filopodia(f).tipPos); base = double(filopodia(f).basePos);
    L = double(filopodia(f).L(:)');
    ax = tip - base; ax = ax ./ max(hypot(ax(:,1),ax(:,2)), eps);   % n x 2, base -> tip
    tv = nan(1,n); bv = nan(1,n); lv = nan(1,n);
    for j = 1:n
        jm = max(j-1,1); jp = min(j+1,n);
        df = fr(jp) - fr(jm);
        if df < 1 || df > 4, continue; end
        tv(j) = ((tip(jp,:)  - tip(jm,:))  * ax(j,:)') * pix / (df*dt);
        bv(j) = ((base(jp,:) - base(jm,:)) * ax(j,:)') * pix / (df*dt);
        if numel(L) == n, lv(j) = (L(jp) - L(jm)) * pix / (df*dt); end
    end
    tvS = movmean(tv, nS, 'omitnan'); tvS(isnan(tv)) = NaN;
    st = nan(1,n);
    st(tvS >  vThr) = 1; st(tvS < -vThr) = -1; st(abs(tvS) <= vThr) = 0;

    tI = round(fr); okT = tI >= 1 & tI <= nF;
    bgj = nan(1,n); cmj = nan(1,n); bgj(okT) = bg(tI(okT)); cmj(okT) = cm(tI(okT));
    den = cmj - bgj; den(~(den > 0)) = NaN;
    tipN  = (double(sm.tipTalin(:)')  - bgj) ./ den;
    baseN = (double(sm.baseTalin(:)') - bgj) ./ den;
    cen = nan(1,n);
    if ~isempty(sm.normTalin) && size(sm.normTalin,2) == n
        sN = double(sm.normS(:));
        for j = 1:n
            col = double(sm.normTalin(:,j)) - bgj(j);
            ok = isfinite(col);
            if nnz(ok) >= 3
                wgt = max(col(ok), 0);
                if sum(wgt) > 0, cen(j) = sum(sN(ok).*wgt)/sum(wgt); end
            end
        end
    end
    V = struct('tipForce',double(sm.tipForce(:)'),'baseForce',double(sm.baseForce(:)'), ...
        'localEdgeForce',locF(idx)','tipTalinN',tipN,'baseTalinN',baseN, ...
        'localEdgeTalinN',(locI(idx)' - bgj)./den,'talinCentroid',cen);

    k = f;
    filo(k).tipTrackId = sm.tipTrackId; filo(k).frames = fr;
    filo(k).tipVel = tvS; filo(k).baseVel = movmean(bv,nS,'omitnan'); filo(k).dLdt = movmean(lv,nS,'omitnan');
    filo(k).state = st; filo(k).edgeVel = edgeV(idx)'; filo(k).localEdgeForce = V.localEdgeForce;
    filo(k).tipTalinN = tipN; filo(k).baseTalinN = baseN; filo(k).talinCentroid = cen;
    filo(k).localEdgeTalinN = V.localEdgeTalinN;
    nSt = nnz(isfinite(st));
    filo(k).fracExt = fracOf(st==1,nSt); filo(k).fracStall = fracOf(st==0,nSt); filo(k).fracRetr = fracOf(st==-1,nSt);
    filo(k).edgeVelMed = nanmed(filo(k).edgeVel);
    filo(k).tipTalinN_mean = nanmed(tipN); filo(k).baseTalinN_mean = nanmed(baseN);
    filo(k).basePaPerTalin = NaN;
    if filo(k).baseTalinN_mean > 0.05
        filo(k).basePaPerTalin = nanmed(V.baseForce) / filo(k).baseTalinN_mean;
    end
    for q = 1:numel(metrics)
        m = metrics{q}; x = V.(m);
        e = stMed(x, st==1, minPerState); s0 = stMed(x, st==0, minPerState); r = stMed(x, st==-1, minPerState);
        filo(k).([m '_ext']) = e; filo(k).([m '_stall']) = s0; filo(k).([m '_retr']) = r;
        filo(k).(['dExtRetr_' m]) = e - r;
    end
    filo(k).r_centroid_tipVel     = pcorr(cen, tvS, minCorr);
    filo(k).r_tipTalin_tipVel     = pcorr(tipN, tvS, minCorr);
    filo(k).r_tipForce_tipVel     = pcorr(V.tipForce, tvS, minCorr);
    filo(k).r_baseForce_edgeVel   = pcorr(V.baseForce, filo(k).edgeVel, minCorr);
    filo(k).r_baseTalin_baseForce = pcorr(baseN, V.baseForce, minCorr);
end
states.filo = filo;
allSt = [filo.state]; nAll = nnz(isfinite(allSt));
fprintf(['Filopodia states (%.1f nm/s, %d-frame mean): extending %.0f%%, stalled %.0f%%, retracting %.0f%% ' ...
    'of %d filopodium-frames; median edge velocity %.1f nm/s.\n'], vThr, nS, ...
    100*nnz(allSt==1)/max(nAll,1), 100*nnz(allSt==0)/max(nAll,1), 100*nnz(allSt==-1)/max(nAll,1), nAll, nanmed(edgeV'));
end

% ===================================================================
function i = clampi(x, n), i = min(max(round(x),1),n); end
function v = fracOf(mask, n), if n > 0, v = nnz(mask)/n; else, v = NaN; end, end
function m = nanmed(x), x = x(isfinite(x)); if isempty(x), m = NaN; else, m = median(x); end, end
function m = stMed(x, mask, nMin)
x = x(mask & isfinite(x)); if numel(x) >= nMin, m = median(x); else, m = NaN; end
end
function r = pcorr(a, b, nMin)
r = NaN; a = a(:); b = b(:);
if numel(a) ~= numel(b), return; end
ok = isfinite(a) & isfinite(b);
if nnz(ok) < nMin, return; end
a = a(ok) - mean(a(ok)); b = b(ok) - mean(b(ok));
den = sqrt(sum(a.^2)*sum(b.^2));
if den > 0, r = sum(a.*b)/den; end
end
function v = gfd(s,n,d), if isfield(s,n)&&~isempty(s.(n)), v=s.(n); else, v=d; end, end
