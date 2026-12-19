function R = tfmFilopodiaCompare(mdFile, lamTilde, opt)
%TFMFILOPODIACOMPARE  Tip, base, edge, cell-peak and background traction of
%one movie, from the original TFMPackage force and from 0th-order Tikhonov
%FTTC re-solved on a common grid, sampled on the movie's P4 filopodia the way
%P5/P6 do it (traction magnitude interpolated at tipPos / basePos each frame,
%mean over the frames of a filopodium, median over the filopodia of the movie).
%
%   lamTilde  dimensionless regularization values (see tfmReviewMovie); one
%             column of results per value. The string 'discrepancy' (or a
%             cell mixing numbers and that string) solves each frame at the
%             value where the residual reaches that frame's background noise.
%   opt.spacing_um (0.6), opt.band_um (2), opt.frameStep (1), opt.bgLevels
%
% R.names{c} labels column c: 'original', then one per lamTilde entry.
% R.tipMed, R.baseMed (movie median of per-filopodium means), R.edge (mean in
% the band), R.cell95, R.bg, R.bg95, R.bgRms (RMS of |t| in the background), R.nFilo; R.lamUsed (per column, median
% over frames, for 'discrepancy').
% Sangyoon J. Han / 2026
if nargin < 3, opt = struct(); end
d = @(f,v) gfd(opt,f,v);
sp_um = d('spacing_um',0.6); band = d('band_um',2); fStep = d('frameStep',1);
bgLevels = d('bgLevels',[5 0.12; 3 0.12; 3 0.05]); border = 0.12;
if ~iscell(lamTilde), lamTilde = num2cell(lamTilde); end
nC = 1 + numel(lamTilde);

MD = MovieData.load(mdFile,'askUser',false); pix = MD.pixelSize_/1000; nF = MD.nFrames_;
iD = MD.getProcessIndex('DisplacementFieldCorrectionProcess',1,0);
if isempty(iD), iD = MD.getProcessIndex('DisplacementFieldCalculationProcess',1,0); end
iF = MD.getProcessIndex('ForceFieldCalculationProcess',1,0); fp = MD.processes_{iF}.funParams_;
E = fp.YoungModulus; nu = fp.PoissonRatio;
Dd = load(MD.processes_{iD}.outFilePaths_{1},'displField'); df = Dd.displField;
Ff = load(MD.processes_{iF}.outFilePaths_{1},'forceField'); ff = Ff.forceField;
iSeg = MD.getProcessIndex('FilopodiaSegmentationProcess',1,0); segDir = MD.processes_{iSeg}.funParams_.OutputDirectory;
iCls = MD.getProcessIndex('FilopodiaClassificationProcess',1,0); cp = MD.processes_{iCls};
clsFile = '';
for c = 1:numel(cp.outFilePaths_), if ~isempty(cp.outFilePaths_{c}) && exist(cp.outFilePaths_{c},'file'), clsFile = cp.outFilePaths_{c}; break; end, end
if isempty(clsFile), clsFile = fullfile(cp.funParams_.OutputDirectory,'filoClassification.mat'); end
Sc = load(clsFile,'filopodia'); fil = Sc.filopodia; nFil = numel(fil);

sp_px = sp_um/pix; lamScale = (2*(1+nu)*sp_um/E)^2;
% per filopodium, per column: sums over frames for the tip and base means
tipS = zeros(nFil,nC); tipN = tipS; baseS = tipS; baseN = tipS;
% frames -> filopodia present
byFr = cell(1,nF);
for k = 1:nFil
    for j = 1:numel(fil(k).frames)
        t = fil(k).frames(j); if t>=1 && t<=nF, byFr{t}(end+1,:) = [k j]; end
    end
end
edgeAcc = nan(nF,nC); c95 = edgeAcc; bgM = edgeAcc; bg95 = edgeAcc; bgRms = edgeAcc; lamUsed = nan(nF,nC);
G = [];
for t = 1:fStep:min([nF numel(df) numel(ff)])
    try, Sb = load(fullfile(segDir, sprintf('filoSeg_frame_%04d.mat', t)),'bodyMask'); body = logical(Sb.bodyMask); catch, continue; end
    P = double(df(t).pos); V = double(df(t).vec); ok = all(isfinite(P),2) & all(isfinite(V),2); P = P(ok,:); V = V(ok,:);
    if size(P,1) < 50 || ~any(body(:)), continue; end
    [gm, u] = interp_vec2grid(P, V, sp_px);
    ux = u(:,:,1)*pix; uy = u(:,:,2)*pix; ux(~isfinite(ux)) = 0; uy(~isfinite(uy)) = 0; [ni, nj] = size(ux);
    if isempty(G) || ~isequal(size(G.xx), [ni nj]), G = tfmFourierGreen(ni, nj, sp_um, E, nu); end
    [H, W] = size(body); gx = gm(:,:,1); gy = gm(:,:,2);
    ix = min(max(round(gx),1),W); iy = min(max(round(gy),1),H); lin = sub2ind([H W], iy, ix);
    dOut = bwdist(body)*pix; dIn = bwdist(~body)*pix;
    x0 = min(gx(:)); x1 = max(gx(:)); y0 = min(gy(:)); y1 = max(gy(:));
    nb = gx > x0+border*(x1-x0) & gx < x1-border*(x1-x0) & gy > y0+border*(y1-y0) & gy < y1-border*(y1-y0) ...
         & gx > border*W & gx < (1-border)*W & gy > border*H & gy < (1-border)*H;
    mBg = false(ni,nj);
    for L = 1:size(bgLevels,1)
        bd = bgLevels(L,2);
        nbL = gx > x0+bd*(x1-x0) & gx < x1-bd*(x1-x0) & gy > y0+bd*(y1-y0) & gy < y1-bd*(y1-y0) ...
              & gx > bd*W & gx < (1-bd)*W & gy > bd*H & gy < (1-bd)*H;
        mBg = nbL & dOut(lin) > bgLevels(L,1); if nnz(mBg) >= 10, break; end
    end
    mEdge = nb & body(lin) & dIn(lin) <= band; mCell = nb & body(lin);
    sig = NaN;
    if nnz(mBg) >= 10
        bx = ux(mBg) - median(ux(mBg)); by = uy(mBg) - median(uy(mBg)); sig = sqrt(mean([bx; by].^2));
    end
    xv = gm(:,1,1); yv = squeeze(gm(1,:,2))';
    for c = 1:nC
        if c == 1
            % original force: native nodes for the area statistics, linear interpolation at points
            Pf = double(ff(t).pos); Vf = double(ff(t).vec); okf = all(isfinite(Pf),2) & all(isfinite(Vf),2); Pf = Pf(okf,:); Vf = Vf(okf,:);
            if size(Pf,1) < 3, continue; end
            Ix = scatteredInterpolant(Pf(:,1),Pf(:,2),Vf(:,1),'linear','none'); Iy = scatteredInterpolant(Pf(:,1),Pf(:,2),Vf(:,2),'linear','none');
            tx = Ix(gx, gy); ty = Iy(gx, gy);            % on the common grid, for area statistics
            fx = @(q) Ix(q(:,1),q(:,2)); fy = @(q) Iy(q(:,1),q(:,2));
        else
            lt = lamTilde{c-1};
            if ischar(lt)
                if ~isfinite(sig), continue; end
                ltv = logspace(-4,2,49); sc = tfmTikhonovScan(ux, uy, G, ltv*lamScale, sig);
                i = find(sc.res2/sc.M >= sig^2, 1); if isempty(i), i = numel(ltv); end; lt = ltv(i);
            end
            lamUsed(t,c) = lt;
            [tx, ty] = tfmTikhonovSolve(ux, uy, G, lt*lamScale);
            Gx = griddedInterpolant({xv, yv}, tx, 'linear', 'none'); Gy = griddedInterpolant({xv, yv}, ty, 'linear', 'none');
            fx = @(q) Gx(q(:,1),q(:,2)); fy = @(q) Gy(q(:,1),q(:,2));
        end
        tm = hypot(tx, ty);
        if any(mEdge(:)), edgeAcc(t,c) = mean(tm(mEdge),'omitnan'); end
        if nnz(mCell) >= 10, c95(t,c) = prctile(tm(mCell),95); end
        if nnz(mBg) >= 10, bgM(t,c) = mean(tm(mBg),'omitnan'); bg95(t,c) = prctile(tm(mBg),95); bgRms(t,c) = sqrt(mean(tm(mBg).^2,'omitnan')); end
        kj = byFr{t};
        if ~isempty(kj)
            tp = zeros(size(kj,1),2); bp = tp;
            for q = 1:size(kj,1), tp(q,:) = fil(kj(q,1)).tipPos(kj(q,2),:); bp(q,:) = fil(kj(q,1)).basePos(kj(q,2),:); end
            mt = hypot(fx(tp), fy(tp)); mb = hypot(fx(bp), fy(bp));
            for q = 1:size(kj,1)
                if isfinite(mt(q)), tipS(kj(q,1),c) = tipS(kj(q,1),c) + mt(q); tipN(kj(q,1),c) = tipN(kj(q,1),c) + 1; end
                if isfinite(mb(q)), baseS(kj(q,1),c) = baseS(kj(q,1),c) + mb(q); baseN(kj(q,1),c) = baseN(kj(q,1),c) + 1; end
            end
        end
    end
end
tipMean = tipS./tipN; baseMean = baseS./baseN;
names = [{'original'}, cellfun(@lab, lamTilde, 'unif', false)];
R = struct('file',mdFile,'names',{names},'nFilo',nFil, ...
    'tipMed',median(tipMean,1,'omitnan'),'baseMed',median(baseMean,1,'omitnan'), ...
    'edge',mean(edgeAcc,1,'omitnan'),'cell95',mean(c95,1,'omitnan'),'bg',mean(bgM,1,'omitnan'),'bg95',mean(bg95,1,'omitnan'),'bgRms',sqrt(mean(bgRms.^2,1,'omitnan')), ...
    'lamUsed',median(lamUsed,1,'omitnan'),'tipPerFilo',tipMean,'basePerFilo',baseMean);
end

function s = lab(x), if ischar(x), s = x; else, s = sprintf('lamT=%.3g', x); end, end
function v = gfd(s,f,d), if isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end, end
