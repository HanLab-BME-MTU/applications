function [trk, X, shaftSrc, winInfo] = buildFilopodiaPathTracks(movieData, segOutDir, p, nF, bodyByFrame, resByFrame, thetaByFrame, distByFrame, p3)
%BUILDFILOPODIAPATHTRACKS  Path-centric filopodia for P4 (FilopodiaSource 'path').
%
% A filopodium is a PATH WITH A LIFETIME, not something re-detected in every
% frame. Identity over time comes from the path and from the talin puncta
% that P3 already tracked reliably; the steerable ridge is only read along
% the path.
%
%   1. DETECT SPARSELY. The movie is cut into windows of PathWindow_s (10 s).
%      In each window the ridge maps are averaged coherently over its frames
%      (orientation tensor, loadFilopodiaRidge) and detectFilopodiaMorph runs
%      once: cleaner signal and several times fewer detections than per frame.
%   2. LINK WINDOWS BY PATH OVERLAP. A path continues a filopodium of the
%      previous windows (up to PathLinkGapWindows missed) if at least
%      PathMinOverlap of the shorter path lies within PathLinkDist px of the
%      other, their directions differ by less than PathLinkAngle deg and
%      their bases are within PathLinkBase px. End points are not used, so
%      neighbours of one fan (different directions) are not confused.
%   3. ATTACH THE P3 PUNCTUM TRACKS. A P3 track belongs to the filopodium on
%      whose path it lies (within AttachDist px) in at least AttachFrac of the
%      frames it shares with it (and at least 2). The tracks also GLUE: two
%      chains of windows that carry the same P3 track, one after the other,
%      are the same filopodium even if step 2 did not link them.
%   4. READ EVERY FRAME ALONG THE PATH (kymograph). Along the window's path,
%      extended at both ends: base(t) = where it crosses the cell edge in that
%      frame; end(t) = last point above threshold going out (gaps up to
%      KymoGapPx; threshold = median + KymoK robust SDs of the response
%      beyond the path end on the same lines). The end is chosen OVER TIME
%      (KymoEndMethod 'viterbi'): the sequence of ends that maximises the
%      closeness to every frame's reading minus KymoJumpCost_s (in frames) per
%      px the end moves between frames (L1 total variation: excursions shorter
%      than ~2 x KymoJumpCost_s are not followed, alternation is suppressed).
%      'median' = ~20 s running median of the per-frame ends (before 2026-12-19).
%   5. TWO TIPS. tip adhesion = the most distal attached P3 punctum of that
%      frame (position and identity straight from P3); morphological tip =
%      the end read in step 4, never short of the tip adhesion.
%
% GRADE  'A' = ridge path with at least one attached P3 track (identity from
%        track and path); 'B' = ridge path only.
%
% OUTPUT
%   trk(i)      tracks in the adhesionTracks format (frames, pos = morphological
%               tip, dist, trackId, featIdx)
%   X(i)        .paths{j} (tip -> base, per frame of trk(i)), .grade,
%               .adhTrackIds, .tipAdhPos (n x 2, NaN = none), .tipAdhId,
%               .kymo (for checkFilopodiaTracking)
%   shaftSrc{t} positions (struct: pos, dist) of the attached P3 puncta of
%               frame t, for the shaft-adhesion assignment of P4
%   winInfo     window boundaries and the per-window detections
%
% Parameters (funParams of P4; detector overrides in funParams.Morph)
%   PathWindow_s 10, PathLinkGapWindows 3, PathExtendWindows 2, PathLinkDist 4, PathMinOverlap 0.6,
%   PathLinkAngle 25, PathLinkBase 15, AttachDist 3, AttachFrac 0.5,
%   GlueGapWindows 3, PathBaseTol 8, PathGapFill_s 10, KymoExtendIn 15, KymoK 3, KymoGapPx 8, KymoRelFrac 0.25,
%   KymoEndMethod 'viterbi', KymoJumpCost_s 5
% Sangyoon J. Han / 2026

mp       = gfd(p,'Morph',struct());
winS     = gfd(p,'PathWindow_s',10);
gapW     = gfd(p,'PathLinkGapWindows',3);
extW     = gfd(p,'PathExtendWindows',2);
linkDist = gfd(p,'PathLinkDist',4);
minOv    = gfd(p,'PathMinOverlap',0.6);
linkAng  = deg2rad(gfd(p,'PathLinkAngle',25));
linkBase = gfd(p,'PathLinkBase',15);
attDist  = gfd(p,'AttachDist',3);
attFrac  = gfd(p,'AttachFrac',0.5);
glueGap  = gfd(p,'GlueGapWindows',3);
extIn    = gfd(p,'KymoExtendIn',15);
kK       = gfd(p,'KymoK',3);
gapPx    = gfd(p,'KymoGapPx',8);
relF     = gfd(p,'KymoRelFrac',0.25);
baseTol  = gfd(p,'PathBaseTol',8);
gapFill_s = gfd(p,'PathGapFill_s',10);
endMethod = gfd(p,'KymoEndMethod','viterbi');   % 'viterbi' (end chosen over time) or 'median' (per frame + running median)
jumpCost_s = gfd(p,'KymoJumpCost_s',5);         % viterbi: cost per px the end moves, as seconds of frames (an excursion shorter than ~2x this is not followed)

trk = struct('trackId',{}, 'frames',{}, 'featIdx',{}, 'pos',{}, 'dist',{});
X   = struct('paths',{}, 'grade',{}, 'adhTrackIds',{}, 'tipAdhPos',{}, 'tipAdhId',{}, 'kymo',{}, 'filled',{}, ...
             'src',{}, 'pathWin',{}, 'pathChain',{}, 'fromDup',{});
shaftSrc = cell(1,nF);
for t = 1:nF, shaftSrc{t} = struct('pos',{}, 'dist',{}); end

dt = movieData.timeInterval_; if isempty(dt) || dt <= 0, dt = 1; end
wF = max(1, round(winS/dt));
starts = 1:wF:nF; ends = min(nF, starts + wF - 1); nW = numel(starts);
ctr = floor((starts + ends)/2); hw = ceil((ends - starts)/2);
winOf = @(t) min(nW, max(1, ceil(t/wF)));
gapFillF = max(1, round(gapFill_s/dt));

% ---- 1. one detection per window
fprintf('Path source: %d windows of %d frame(s) (%.1f s); detecting...\n', nW, wF, wF*dt);
winDet = cell(1,nW);
pathProgress('start', nW);
dq = parallel.pool.DataQueue; afterEach(dq, @(~) pathProgress('tick', nW));
parfor k = 1:nW
    fm = [];
    [bm, rs, th] = loadFilopodiaRidge(segOutDir, ctr(k), hw(k));
    if ~isempty(bm) && ~isempty(rs) && ~isempty(th)
        fm = detectFilopodiaMorph(double(rs), bm, mp, rs, th);   % first argument is a placeholder in steerable mode
    end
    winDet{k} = fm;
    send(dq, 1);
end
pathProgress('done', nW);
winInfo = struct('starts',starts,'ends',ends,'det',{winDet});
nPer = cellfun(@numel, winDet);
fprintf('  %d filopodia per window (median; range %d to %d)\n', round(median(nPer)), min(nPer), max(nPer));

% every detection: path resampled at 1 px, base -> tip
segP = cell(1,nW);
for k = 1:nW
    fm = winDet{k}; segP{k} = cell(1,numel(fm));
    for b = 1:numel(fm), segP{k}{b} = resample1px(double(fm(b).path)); end
end

% ---- 2. link windows by path overlap
cWin = {}; cDet = {}; cOrig = {}; lastWin = zeros(0,1); nC = 0;
for k = 1:nW
    nb = numel(segP{k}); if nb == 0, continue; end
    act = find(lastWin < k & k - lastWin <= gapW + 1);
    assigned = zeros(nb,1);
    if ~isempty(act)
        C = inf(numel(act), nb);
        for a = 1:numel(act)
            c = act(a); Pa = segP{cWin{c}(end)}{cDet{c}(end)};
            if size(Pa,1) < 2, continue; end
            aa = atan2(Pa(end,2)-Pa(1,2), Pa(end,1)-Pa(1,1));
            for b = 1:nb
                Pb = segP{k}{b}; if size(Pb,1) < 2, continue; end
                dB = hypot(Pa(1,1)-Pb(1,1), Pa(1,2)-Pb(1,2));
                if dB > linkBase, continue; end
                ab = atan2(Pb(end,2)-Pb(1,2), Pb(end,1)-Pb(1,1));
                if abs(atan2(sin(aa-ab), cos(aa-ab))) > linkAng, continue; end
                fr = overlapFrac(Pa, Pb, linkDist);
                if fr >= minOv, C(a,b) = (1 - fr) + 0.01*dB; end
            end
        end
        [cv, ord] = sort(C(:)); usedA = false(numel(act),1);
        for q = 1:numel(ord)
            if ~isfinite(cv(q)), break; end
            [ia, ib] = ind2sub(size(C), ord(q));
            if usedA(ia) || assigned(ib) ~= 0, continue; end
            usedA(ia) = true; assigned(ib) = act(ia);
        end
    end
    for b = 1:nb
        c = assigned(b);
        if c == 0, nC = nC + 1; c = nC; cWin{c} = []; cDet{c} = []; cOrig{c} = []; end %#ok<AGROW>
        cWin{c}(end+1) = k; cDet{c}(end+1) = b; cOrig{c}(end+1) = c; lastWin(c,1) = k;
    end
end
fprintf('  linked into %d chains by path overlap\n', nC);
if nC == 0, return; end

% ---- 3. P3 punctum tracks on the chains: counts of on-path frames
nP3 = numel(p3);
onCnt = sparse(max(nP3,1), nC); inSpan = sparse(max(nP3,1), nC);
if nP3 > 0
    cBox = zeros(nC,4);                      % xmin xmax ymin ymax over all windows of the chain
    for c = 1:nC
        A = zeros(0,2);
        for q = 1:numel(cWin{c}), A = [A; segP{cWin{c}(q)}{cDet{c}(q)}]; end %#ok<AGROW>
        cBox(c,:) = [min(A(:,1)) max(A(:,1)) min(A(:,2)) max(A(:,2))] + attDist*[-1 1 -1 1];
    end
    for i = 1:nP3
        fi = double(p3(i).frames(:)); pi_ = double(p3(i).pos);
        if isempty(fi) || size(pi_,1) ~= numel(fi), continue; end
        bx = [min(pi_(:,1)) max(pi_(:,1)) min(pi_(:,2)) max(pi_(:,2))];
        cand = find(cBox(:,1) <= bx(2) & cBox(:,2) >= bx(1) & cBox(:,3) <= bx(4) & cBox(:,4) >= bx(3))';
        wi = arrayfun(winOf, fi);
        for c = cand
            sel = wi >= cWin{c}(1) & wi <= cWin{c}(end);
            if ~any(sel), continue; end
            cnt = 0;
            for w = unique(wi(sel))'
                [~, iw] = min(abs(cWin{c} - w));              % the chain's path for (or nearest to) that window
                Pw = segP{cWin{c}(iw)}{cDet{c}(iw)};
                if size(Pw,1) < 2, continue; end
                m = sel & wi == w;
                cnt = cnt + nnz(pointToPolyline(pi_(m,:), Pw) <= attDist);
            end
            if cnt > 0, onCnt(i,c) = cnt; inSpan(i,c) = nnz(sel); end %#ok<SPRIX>
        end
    end
end

% glue: chains that carry the same P3 track, one after the other, are one filopodium
root = 1:nC; nGlue = 0;
if nP3 > 0
    for i = 1:nP3
        cs = find(onCnt(i,:) >= 2);
        if numel(cs) < 2, continue; end
        rs = unique(arrayfun(@(c) findRoot(root, c), cs));
        if numel(rs) < 2, continue; end
        [~, o] = sort(cellfun(@(w) w(1), cWin(rs))); rs = rs(o);
        for q = 1:numel(rs)-1
            r1 = findRoot(root, rs(q)); r2 = findRoot(root, rs(q+1));
            if r1 == r2, continue; end
            if cWin{r2}(1) <= cWin{r1}(end) || cWin{r2}(1) - cWin{r1}(end) > glueGap + 1, continue; end   % must follow in time
            P1 = segP{cWin{r1}(end)}{cDet{r1}(end)}; P2 = segP{cWin{r2}(1)}{cDet{r2}(1)};
            if hypot(P1(1,1)-P2(1,1), P1(1,2)-P2(1,2)) > 2*linkBase, continue; end
            cWin{r1} = [cWin{r1}, cWin{r2}]; cDet{r1} = [cDet{r1}, cDet{r2}]; cOrig{r1} = [cOrig{r1}, cOrig{r2}]; cOrig{r2} = [];
            cWin{r2} = []; cDet{r2} = []; root(r2) = r1; nGlue = nGlue + 1;
        end
    end
end
roots = find(arrayfun(@(c) root(c) == c, 1:nC) & ~cellfun(@isempty, cWin));
fprintf('  %d chains glued by shared P3 punctum tracks -> %d filopodium paths\n', nGlue, numel(roots));

% attach each P3 track to one filopodium
att = cell(1,nC);
if nP3 > 0
    rootOf = arrayfun(@(c) findRoot(root, c), 1:nC);
    for i = 1:nP3
        [~, cc, cnt] = find(onCnt(i,:)); if isempty(cc), continue; end
        [~, ~, ins] = find(inSpan(i,:));
        rr = rootOf(cc); ur = unique(rr); best = 0; bestR = 0; bestIn = 0;
        for r = ur
            s1 = sum(cnt(rr == r)); s2 = sum(ins(rr == r));
            if s1 > best, best = s1; bestR = r; bestIn = s2; end
        end
        if best >= 2 && best >= attFrac*max(bestIn,1), att{bestR}(end+1) = i; end
    end
end

% ---- 4 and 5. read every frame along the path; tip adhesion; outputs
nA = 0; nB = 0; nNoPath = 0; nNoSignal = 0; nOffBase = 0;
for r = roots
    wins = cWin{r}; dets = cDet{r};
    [wins, o] = sort(wins); dets = dets(o);
    % The filopodium is read not only in the windows where it was detected
    % but also PathExtendWindows windows before and after, along its first and
    % last path: detection can miss a window in which the filopodium is still
    % there. Frames without signal simply get no tip and drop out.
    frames = starts(max(1, wins(1) - extW)):ends(min(nW, wins(end) + extW)); nFr = numel(frames);
    % ONE BASE PER FILOPODIUM. Each window's path was detected on its own, and
    % its join to the cell can land at another site of the edge (or a glued
    % chain can bring a path rooted elsewhere). A real base does not hop: the
    % base supported by the most windows (within PathBaseTol px; ties: the
    % longest path) is the filopodium's base, and a window whose path is
    % rooted elsewhere is read along the path of the nearest consistent
    % window instead of its own.
    Bs = zeros(numel(wins),2); Ls = zeros(numel(wins),1);
    for q = 1:numel(wins), Pq = segP{wins(q)}{dets(q)}; Bs(q,:) = Pq(1,:); Ls(q) = size(Pq,1); end
    Db = hypot(Bs(:,1) - Bs(:,1)', Bs(:,2) - Bs(:,2)');
    cntB = sum(Db <= baseTol, 2); cand = find(cntB == max(cntB));
    [~, ii] = max(Ls(cand)); seedW = cand(ii);
    good = find(Db(seedW,:) <= baseTol);
    nOffBase = nOffBase + (numel(wins) - numel(good));
    segOf = zeros(1,nFr);
    for c = 1:nFr, [~, kq] = min(abs(wins(good) - winOf(frames(c)))); segOf(c) = good(kq); end
    % DIAGNOSTIC: where the path read in each frame comes from
    %   src 1 = the frame's own window path, 2 = own window was rooted elsewhere
    %   (read along a neighbour window's path), 3 = no detection in this
    %   window (extension before/after, or a gap between linked windows)
    %   pathWin = window whose path was read; pathChain = chain (before glue)
    %   that window path came from
    orig = cOrig{r}(o);
    src = zeros(1,nFr);
    for c = 1:nFr
        qw = find(wins == winOf(frames(c)), 1);
        if isempty(qw), src(c) = 3; elseif segOf(c) == qw, src(c) = 1; else, src(c) = 2; end
    end
    pathWin = wins(segOf); pathChain = orig(segOf);
    Qs = cell(1,numel(wins)); iRT = zeros(1,numel(wins));
    Ecell = cell(1,nFr); inBcell = cell(1,nFr);
    bgAll = [];
    for s = unique(segOf)
        Pw = segP{wins(s)}{dets(s)};
        if size(Pw,1) < 3, continue; end
        [Q, ang, iRT(s)] = extendPath(Pw, extIn);
        if isempty(Q), continue; end
        Qs{s} = Q; cols = find(segOf == s);
        [E, inB] = kymoSample(Q, ang, frames(cols), resByFrame, thetaByFrame, bodyByFrame);
        Es = movmean(movmean(E, 5, 1, 'omitnan'), 3, 2, 'omitnan');
        for a = 1:numel(cols), Ecell{cols(a)} = Es(:,a); inBcell{cols(a)} = inB(:,a); end
        bg = Es(min(size(Es,1), iRT(s)+5):end, :); bgAll = [bgAll; bg(isfinite(bg))]; %#ok<AGROW>
    end
    if numel(bgAll) < 20, nNoPath = nNoPath + 1; continue; end
    m0 = median(bgAll); s0 = 1.4826*median(abs(bgAll - m0)); if ~(s0 > 0), s0 = std(bgAll); end
    thr = m0 + kK*s0;

    iRB = extIn + 1;
    baseI = nan(1,nFr); Lk = nan(1,nFr); hasE = false(1,nFr);
    % per-frame threshold: the background on the same line in that frame and
    % its 2 neighbours on each side (a dim or noisy frame gets its own level);
    % the filopodium-wide threshold is used when there are too few samples
    thrC = repmat(thr, 1, nFr);
    for c = 1:nFr
        nb = max(1,c-2):min(nFr,c+2); nb = nb(segOf(nb) == segOf(c)); v = [];
        for q = nb
            e = Ecell{q}; if isempty(e), continue; end
            v = [v; e(min(numel(e), iRT(segOf(q))+5):end)]; %#ok<AGROW>
        end
        v = v(isfinite(v));
        if numel(v) >= 30
            mv = median(v); sv = 1.4826*median(abs(v - mv));
            if sv > 0, thrC(c) = min(thr, mv + kK*sv); end       % never stricter than the filopodium-wide level
        end
    end
    for c = 1:nFr
        e = Ecell{c}; if isempty(e) || all(isnan(e)), continue; end
        s = segOf(c); nQ = numel(e);
        iSearch = min(nQ, iRB + round(0.5*(iRT(s) - iRB)));
        % base = where the path FIRST leaves the cell going outward (the path
        % starts KymoExtendIn px inside). A patch of mask farther out along the
        % path (mask noise, another part of the cell) is ignored. If the path
        % does not start inside the cell or never leaves it in its proximal
        % half, the base of this frame is unknown and is taken from its
        % neighbours in time.
        ib = inBcell{c}(1:iSearch);
        if ~ib(1), baseI(c) = NaN; hasE(c) = true; continue; end
        qo = find(~ib, 1, 'first');
        if isempty(qo), baseI(c) = NaN; else, baseI(c) = qo - 1; end
        hasE(c) = true;
    end
    % the cell edge moves slowly: running median over ~20 s, then frames with
    % an unknown base take the nearest known one (the reference base if none)
    wB = max(5, 2*round(10/dt) + 1);
    baseI = movmedian(baseI, wB, 'omitnan');
    kn = find(isfinite(baseI));
    for c = find(hasE & ~isfinite(baseI))
        if isempty(kn), baseI(c) = iRB; else, [~, kq] = min(abs(kn - c)); baseI(c) = baseI(kn(kq)); end
    end
    baseI = round(baseI);
    % END OF THE FILOPODIUM IN EACH FRAME. The reference path was validated
    % by the detector as a whole, and its stretch next to the cell is often
    % dim (the detector joins ridge pieces to the cell across such stretches),
    % so the reading must not stop at the first dim stretch after the base.
    %   inside the reference path: the end is the outermost point that has
    %     local evidence (at least half of the 10 px before it above threshold)
    %   beyond the reference path: only if the signal reaches its end, the
    %     reading goes on outward, stopping at a gap longer than KymoGapPx
    scoreC = cell(1,nFr);                             % viterbi: per frame, evidence for an end at L = 1..cap px from the base
    for c = 1:nFr
        b = baseI(c); if ~isfinite(b), continue; end
        e = Ecell{c}; nE = numel(e);
        iT = min(nE, iRT(segOf(c)));
        if iT - b < 2, continue; end
        % The level a point must reach is the noise threshold OR a fraction
        % (KymoRelFrac) of the band's own brightness in this frame (90th
        % percentile of the response on the path), whichever is higher: the
        % end is the edge of the visible band, as one reads a kymograph by
        % eye, not the last trace of faint haze beyond it.
        seg = e(b+1:iT); seg = sort(seg(isfinite(seg)));
        lvl = thrC(c);
        if ~isempty(seg), lvl = max(lvl, relF*seg(max(1, round(0.9*numel(seg))))); end
        above = double(e >= lvl);
        dens = movmean(above, [9 0]);                 % fraction above threshold over the 10 px up to each point
        qIn = find(dens(b+1:iT) >= 0.5 & above(b+1:iT) > 0, 1, 'last');
        if isempty(qIn), continue; end                % no signal on the path in this frame
        ti = b + qIn;
        if ti >= iT - gapPx
            g = 0;
            for q = ti+1:nE
                if above(q) > 0, ti = q; g = 0; else, g = g + 1; if g > gapPx, break; end, end
            end
        end
        if ti - b >= 2
            Lk(c) = ti - b;
            % evidence for an end at L: minus its distance from the end read in
            % this frame (the per-frame rule above decides WHERE the end is; a
            % cumulative above/below score was tried and stopped dim
            % filopodia at their first dim stretch)
            cap = max(iT, ti);
            scoreC{c} = -abs((1:cap-b) - (ti-b));
        end
    end
    if strcmpi(endMethod, 'viterbi')
        % END CHOSEN OVER TIME (L1 total variation on the per-frame ends): the
        % sequence of ends minimises the distance to each frame's reading plus
        % lambda (KymoJumpCost_s in frames) per px the end moves. An excursion
        % of n frames that comes back is not followed if n < 2*lambda (as the
        % running median did), and an end that alternates between two places
        % stays at the one it holds most of the time, which the running median
        % did not do; growth and retraction that persist are followed.
        Lk = viterbiEnd(scoreC, Lk, max(1, round(jumpCost_s/dt)));
    else
        % running median over ~20 s: an excursion of the end that lasts less than
        % ~10 s and comes back (something crossing the path, a noisy frame) is
        % removed; growth, retraction and collapse that persist are kept
        Lk = movmedian(Lk, max(5, 2*round(10/dt) + 1), 'omitnan');
    end
    % GAP FILLING: frames without a readable end, between two frames that have
    % one and no more than PathGapFill_s apart, get a length interpolated in
    % time (the filopodium did not vanish and come back within a few seconds).
    % These frames are flagged (mode 'kymofill' in P4).
    filled = false(1,nFr); idf = find(isfinite(Lk));
    for q = 1:numel(idf)-1
        a = idf(q); b = idf(q+1);
        if b - a > 1 && (b - a - 1) <= gapFillF
            Lk(a+1:b-1) = interp1([a b], Lk([a b]), a+1:b-1); filled(a+1:b-1) = true;
        end
    end

    % tip adhesion per frame: most distal attached P3 punctum
    ids = att{r}; tipAdhPos = nan(nFr,2); tipAdhId = nan(1,nFr); adhArc = nan(1,nFr);
    for ii = ids
        fi = double(p3(ii).frames(:)); pp = double(p3(ii).pos);
        [tf, loc] = ismember(frames, fi);
        for c = find(tf)
            if ~isfinite(baseI(c)) || isempty(Qs{segOf(c)}), continue; end
            Q = Qs{segOf(c)}; pq = pp(loc(c),:);
            [dmin, iq] = min(hypot(Q(:,1)-pq(1), Q(:,2)-pq(2)));
            if dmin > 2*attDist, continue; end
            t = frames(c);
            D = distByFrame{t}; dd = 0;
            if ~isempty(D), dd = double(D(min(max(round(pq(2)),1),size(D,1)), min(max(round(pq(1)),1),size(D,2)))); end
            shaftSrc{t}(end+1) = struct('pos', pq, 'dist', dd);
            arc = iq - baseI(c);
            if arc > 0 && (~isfinite(adhArc(c)) || arc > adhArc(c))
                adhArc(c) = arc; tipAdhPos(c,:) = pq; tipAdhId(c) = p3(ii).trackId;
            end
        end
    end
    % the filopodium reaches at least its tip adhesion
    Lf = max(Lk, adhArc, 'omitnan');
    okc = isfinite(Lf) & isfinite(baseI) & Lf >= 2;
    if nnz(okc) < 1, nNoSignal = nNoSignal + 1; continue; end

    cols = find(okc); n = numel(cols);
    paths = cell(1,n); pos = zeros(n,2); dst = zeros(1,n); tipI = nan(1,nFr);
    for a = 1:n
        c = cols(a); Q = Qs{segOf(c)};
        ti = min(size(Q,1), round(baseI(c) + Lf(c))); tipI(c) = ti;
        Pc = Q(ti:-1:baseI(c), :); paths{a} = Pc; pos(a,:) = Pc(1,:);
        D = distByFrame{frames(c)};
        if ~isempty(D), dst(a) = double(D(min(max(round(Pc(1,2)),1),size(D,1)), min(max(round(Pc(1,1)),1),size(D,2)))); end
    end
    % kymograph for display (windows aligned at the start of their path)
    nRow = max(cellfun(@numel, Ecell)); Ek = nan(nRow, nFr, 'single');
    for c = 1:nFr, if ~isempty(Ecell{c}), Ek(1:numel(Ecell{c}), c) = single(Ecell{c}); end, end
    K = struct('E',Ek,'frames',frames,'tipIdx',tipI,'baseIdx',baseI,'ok',okc,'thr',thr,'refBaseIdx',iRB,'refTipIdx',median(iRT(iRT > 0)));

    i = numel(trk) + 1;
    trk(i).trackId = i; trk(i).frames = frames(cols); trk(i).featIdx = zeros(1,n); trk(i).pos = pos; trk(i).dist = dst;
    X(i).paths = paths;
    if isempty(ids), X(i).grade = 'B'; nB = nB + 1; else, X(i).grade = 'A'; nA = nA + 1; end
    X(i).adhTrackIds = arrayfun(@(q) p3(q).trackId, ids);
    X(i).tipAdhPos = tipAdhPos(cols,:); X(i).tipAdhId = tipAdhId(cols); X(i).kymo = K;
    X(i).filled = filled(cols);
    X(i).src = src(cols); X(i).pathWin = pathWin(cols); X(i).pathChain = pathChain(cols);
    X(i).fromDup = false(1,n);
end

% ---- duplicates: two paths that follow the same filopodium over the same
% time (chains that were not linked, both read through each other's windows).
% B duplicates A if, in at least half of their common frames, B's tip lies
% within 5 px of A's path. They become ONE filopodium: A keeps its frames and
% takes B's frames where it has none (only if B is rooted at A's base, so the
% base cannot hop); A's punctum tracks and B's are pooled.
nDup = 0; nDupLost = 0; nDupLostFr = 0;   % DIAGNOSTIC: duplicates removed without passing their own frames on
if numel(trk) > 1
    nfr = arrayfun(@(q) numel(q.frames), trk); [~, ordT] = sort(nfr, 'descend');
    alive = true(1, numel(trk));
    for ia = 1:numel(ordT)
        A = ordT(ia); if ~alive(A), continue; end
        for ib = ia+1:numel(ordT)
            B = ordT(ib); if ~alive(B), continue; end
            [com, ja, jb] = intersect(trk(A).frames, trk(B).frames);
            if numel(com) < 2, continue; end
            if hypot(trk(A).pos(ja(1),1)-trk(B).pos(jb(1),1), trk(A).pos(ja(1),2)-trk(B).pos(jb(1),2)) > 60, continue; end   % far apart: skip the path test
            nOn = 0;
            for q = 1:numel(com)
                if min(pointToPolyline(trk(B).pos(jb(q),:), X(A).paths{ja(q)})) <= 5, nOn = nOn + 1; end
            end
            if nOn/numel(com) < 0.5, continue; end
            baseA = X(A).paths{ja(1)}(end,:); baseB = X(B).paths{jb(1)}(end,:);
            [newF, jn] = setdiff(trk(B).frames, trk(A).frames);
            if ~isempty(newF) && hypot(baseA(1)-baseB(1), baseA(2)-baseB(2)) > 2*baseTol
                nDupLost = nDupLost + 1; nDupLostFr = nDupLostFr + numel(newF);
            end
            if ~isempty(newF) && hypot(baseA(1)-baseB(1), baseA(2)-baseB(2)) <= 2*baseTol
                fAll = [trk(A).frames(:)', newF(:)']; [fAll, so] = sort(fAll);
                pp = [trk(A).pos; trk(B).pos(jn,:)];          trk(A).pos = pp(so,:);
                dd = [trk(A).dist(:)', trk(B).dist(jn)];       trk(A).dist = dd(so);
                pa = [X(A).paths, X(B).paths(jn)];             X(A).paths = pa(so);
                ta = [X(A).tipAdhPos; X(B).tipAdhPos(jn,:)];   X(A).tipAdhPos = ta(so,:);
                ti = [X(A).tipAdhId(:)', X(B).tipAdhId(jn)];   X(A).tipAdhId = ti(so);
                fl = [X(A).filled(:)', X(B).filled(jn)];       X(A).filled = fl(so);
                sr = [X(A).src(:)', X(B).src(jn)];             X(A).src = sr(so);
                pw = [X(A).pathWin(:)', X(B).pathWin(jn)];     X(A).pathWin = pw(so);
                pc = [X(A).pathChain(:)', X(B).pathChain(jn)]; X(A).pathChain = pc(so);
                fd = [X(A).fromDup(:)', true(1,numel(jn))];    X(A).fromDup = fd(so);
                trk(A).frames = fAll; trk(A).featIdx = zeros(1, numel(fAll));
            end
            X(A).adhTrackIds = unique([X(A).adhTrackIds(:)', X(B).adhTrackIds(:)']);
            if strcmp(X(B).grade, 'A'), X(A).grade = 'A'; end
            alive(B) = false; nDup = nDup + 1;
        end
    end
    trk = trk(alive); X = X(alive);
    for i = 1:numel(trk), trk(i).trackId = i; end
    nA = nnz(strcmp({X.grade}, 'A')); nB = numel(X) - nA;
end
fprintf('  %d filopodia read frame by frame: %d grade A (with P3 punctum track), %d grade B (ridge only); %d of %d P3 tracks attached\n', ...
    numel(trk), nA, nB, numel([att{:}]), nP3);
fprintf('  duplicates joined: %d (same filopodium followed twice); %d of them removed with %d frames of their own not passed on (base too far)\n', nDup, nDupLost, nDupLostFr);
fprintf('  not read: %d paths without signal in any frame, %d paths too short to sample\n', nNoSignal, nNoPath);
fprintf('  one base per filopodium: %d window paths rooted elsewhere were replaced by a neighbouring window''s path\n', nOffBase);
if ~isempty(trk)
    nfr = arrayfun(@(q) numel(q.frames), trk);
    fprintf('  frames with a tip per filopodium: median %d (%.0f s); %d of %d last at least 20 s\n', round(median(nfr)), median(nfr)*dt, nnz(nfr*dt >= 20), numel(trk));
end
end

% ===================================================================
function v = gfd(s, f, d)
if isstruct(s) && isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end

function Lout = viterbiEnd(scoreC, Lin, lam)
% Ends over time by dynamic programming. scoreC{c}(L) = evidence for an end at
% L px in frame c (empty = no end readable: the frame keeps NaN). Maximises
% sum_c score_c(L_c) - lam * sum |L_c - L_prev|, frames without an end skipped.
% L1 transition: distance transform in two passes, O(M) per frame.
Lout = nan(size(Lin));
cs = find(~cellfun(@isempty, scoreC) & isfinite(Lin));
if isempty(cs), return; end
M = max(cellfun(@numel, scoreC(cs)));
nC = numel(cs); bp = zeros(nC, M, 'uint16');
V = inf(1, M); s1 = scoreC{cs(1)}; V(1:numel(s1)) = -s1(:)'; V(1) = inf;   % an end needs L >= 2
for a = 2:nC
    h = V; arg = 1:M;
    for L = 2:M, if h(L-1) + lam < h(L), h(L) = h(L-1) + lam; arg(L) = arg(L-1); end, end
    for L = M-1:-1:1, if h(L+1) + lam < h(L), h(L) = h(L+1) + lam; arg(L) = arg(L+1); end, end
    g = inf(1, M); sc = scoreC{cs(a)}; g(1:numel(sc)) = -sc(:)'; g(1) = inf;
    V = g + h; bp(a,:) = arg;
end
[~, L] = min(V); Lc = zeros(1, nC); Lc(nC) = L;
for a = nC:-1:2, Lc(a-1) = bp(a, Lc(a)); end
Lout(cs) = Lc;
end

function r = findRoot(root, c)
r = c; while root(r) ~= r, r = root(r); end
end

function P = resample1px(P0)
% polyline resampled at 1 px arc-length spacing (same orientation)
P = P0;
if size(P0,1) < 2, return; end
cum = [0; cumsum(hypot(diff(P0(:,1)), diff(P0(:,2))))];
[cu, iu] = unique(cum);
if numel(cu) < 2 || cu(end) < 1, return; end
s = (0:1:floor(cu(end)))';
P = [interp1(cu, P0(iu,1), s), interp1(cu, P0(iu,2), s)];
end

function fr = overlapFrac(A, B, d)
% fraction of the shorter path lying within d px of the other
if size(A,1) <= size(B,1), S = A; L = B; else, S = B; L = A; end
fr = mean(pointToPolyline(S, L) <= d);
end

function d = pointToPolyline(Q, P)
n = size(Q,1); d = inf(n,1);
for s = 1:size(P,1)-1
    a = P(s,:); b = P(s+1,:); ab = b - a; L2 = sum(ab.^2);
    if L2 == 0, tt = zeros(n,1); else, tt = min(max(((Q(:,1)-a(1))*ab(1) + (Q(:,2)-a(2))*ab(2))/L2, 0), 1); end
    d = min(d, hypot(Q(:,1) - (a(1) + tt*ab(1)), Q(:,2) - (a(2) + tt*ab(2))));
end
end

function [Q, ang, iRefTip] = extendPath(P, extIn)
% P: base -> tip at 1 px. Extended straight by extIn px into the cell and by
% 20 to 60 px beyond the tip. Row extIn+1 of Q is the reference base.
Q = []; ang = []; iRefTip = 0;
nP = size(P,1); k = min(nP, 8);
u0 = P(1,:) - P(k,:); n0 = norm(u0); u1 = P(end,:) - P(end-k+1,:); n1 = norm(u1);
if n0 == 0 || n1 == 0, return; end
u0 = u0/n0; u1 = u1/n1;
extOut = round(min(60, max(20, 0.5*nP)));
Q = [P(1,:) + (extIn:-1:1)'.*u0; P; P(end,:) + (1:extOut)'.*u1];
ang = atan2(gradient(Q(:,2)), gradient(Q(:,1)));
iRefTip = extIn + nP;
end

function [E, inB] = kymoSample(Q, ang, frames, resByFrame, thetaByFrame, bodyByFrame)
% ridge response oriented along the path (max over +/-2 px across it) and
% whether each path point is inside the cell, for the given frames
nQ = size(Q,1); nFr = numel(frames);
E = nan(nQ, nFr); inB = false(nQ, nFr);
for c = 1:nFr
    t = frames(c);
    if t < 1 || t > numel(resByFrame) || isempty(resByFrame{t}) || isempty(thetaByFrame{t}) || isempty(bodyByFrame{t}), continue; end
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
    val = Q(:,1) >= 1 & Q(:,2) >= 1 & Q(:,1) <= W & Q(:,2) <= H;
    idx = sub2ind([H W], min(max(round(Q(:,2)),1),H), min(max(round(Q(:,1)),1),W));
    inB(:,c) = bodyByFrame{t}(idx) & val;
end
end

function pathProgress(action, N)
persistent c t0 h lastPrint
switch action
    case 'start'
        c = 0; t0 = tic; lastPrint = 0;
        try, h = waitbar(0, sprintf('Filopodia paths: window 0 / %d', N), 'Name', 'Filopodia P4 (path)'); catch, h = []; end
    case 'tick'
        if isempty(c), return; end
        c = c + 1; el = toc(t0); rem_ = el/c*(N - c);
        msg = sprintf('Filopodia paths: window %d / %d, elapsed %.0f s, about %.0f s left', c, N, el, rem_);
        try, if ~isempty(h) && isvalid(h), waitbar(c/N, h, msg); end, catch, end
        if el - lastPrint >= 30 || c == N, fprintf('  %s\n', msg); lastPrint = el; end
    case 'done'
        try, if ~isempty(h) && isvalid(h), close(h); end, catch, end
        c = []; h = [];
end
end
