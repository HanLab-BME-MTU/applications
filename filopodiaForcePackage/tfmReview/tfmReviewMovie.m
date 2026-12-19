function R = tfmReviewMovie(mdFile, opt)
%TFMREVIEWMOVIE  Re-solve the traction of one movie with 0th-order Tikhonov
%FTTC on a COMMON grid spacing, for a scan of dimensionless regularization
%values, and record what each parameter-choice rule picks. Nothing is
%written to the movie: the result is returned (and saved by the caller).
%
%   R = tfmReviewMovie(mdFile, opt)
%   opt.spacing_um   grid spacing (um), the same for all movies (default 0.6)
%   opt.maxFrames    frames sampled evenly (default 20)
%   opt.lamTilde     dimensionless lambdas (default logspace(-4,2,49))
%   opt.bgLevels     background = nodes farther than bgLevels(L,1) um from the cell
%                    and outside a border of bgLevels(L,2) of the image and grid;
%                    the first level with >= 10 nodes is used (default
%                    [5 0.12; 3 0.12; 3 0.05])
%   opt.band_um      edge band width inside the cell (default 2)
%   opt.borderFrac   image and grid borders left out (default 0.12)
%   opt.nu           Poisson ratio (default: the movie's TFM setting)
%
% lambda = lamTilde * (2(1+nu) dx / E)^2: the Green's function scales as
% 2(1+nu)/(E k) and k ~ 1/dx, so lamTilde means the same smoothing for any
% stiffness and grid.
%
% Per lambda (mean over the sampled frames): tEdge (mean |t| in the edge
% band), tCell95 (95th pct on the cell), tBg and tBg95 (background), dof.
% Per rule (per frame, then the median over frames): the index into lamTilde
% for 'lcorner', 'gcv', 'discrepancy', 'bayesFixed', 'bayesFree'.
% The displacement noise sigma (per component, on the grid, in um) is
% measured in the background of each frame after removing its median shift.
% Sangyoon J. Han / 2026
if nargin < 2, opt = struct(); end
d = @(f,v) gfd(opt,f,v);
sp_um = d('spacing_um',0.6); maxFr = d('maxFrames',20); lt = d('lamTilde',logspace(-4,2,49));
bgLevels = d('bgLevels',[d('bgIn_um',5) d('borderFrac',0.12); 3 0.12; 3 0.05]); band = d('band_um',2); border = d('borderFrac',0.12);

MD = MovieData.load(mdFile,'askUser',false); pix = MD.pixelSize_/1000; nF = MD.nFrames_;   % um/px
iD = MD.getProcessIndex('DisplacementFieldCorrectionProcess',1,0);
if isempty(iD), iD = MD.getProcessIndex('DisplacementFieldCalculationProcess',1,0); end
iF = MD.getProcessIndex('ForceFieldCalculationProcess',1,0); fp = MD.processes_{iF}.funParams_;
E = fp.YoungModulus; nu = d('nu', fp.PoissonRatio);
Dd = load(MD.processes_{iD}.outFilePaths_{1},'displField'); df = Dd.displField;
iSeg = MD.getProcessIndex('FilopodiaSegmentationProcess',1,0); segDir = MD.processes_{iSeg}.funParams_.OutputDirectory;

sp_px = sp_um/pix; lam = lt*(2*(1+nu)*sp_um/E)^2;
frames = unique(round(linspace(1, min(nF, numel(df)), min(maxFr, nF))));
nL = numel(lt); nFr = numel(frames);
acc = struct('tEdge',nan(nFr,nL),'tCell95',nan(nFr,nL),'tBg',nan(nFr,nL),'tBg95',nan(nFr,nL),'dof',nan(nFr,nL));
synth = []; noiseCorr = nan(nFr,1); pick = nan(nFr,5); bgLevelUsed = zeros(nFr,1); sig = nan(nFr,1); sigFree = nan(nFr,1); uEdge = nan(nFr,1); uBgMed = nan(nFr,1);
interbead = NaN; G = []; gridInfo = [];
for a = 1:nFr
    t = frames(a);
    try, Sb = load(fullfile(segDir, sprintf('filoSeg_frame_%04d.mat', t)),'bodyMask'); body = logical(Sb.bodyMask); catch, continue; end
    P = double(df(t).pos); V = double(df(t).vec); ok = all(isfinite(P),2) & all(isfinite(V),2); P = P(ok,:); V = V(ok,:);
    if size(P,1) < 50 || ~any(body(:)), continue; end
    if isnan(interbead), interbead = sqrt(prod(max(P) - min(P))/size(P,1))*pix; end
    [gm, u] = interp_vec2grid(P, V, sp_px);                    % grid_mat (ni x nj x 2) in px, u in px
    ux = u(:,:,1)*pix; uy = u(:,:,2)*pix; ux(~isfinite(ux)) = 0; uy(~isfinite(uy)) = 0;
    [ni, nj] = size(ux);
    if isempty(G) || ~isequal(size(G.xx), [ni nj]), G = tfmFourierGreen(ni, nj, sp_um, E, nu); end
    % masks on the grid
    [H, W] = size(body); gx = gm(:,:,1); gy = gm(:,:,2);
    ix = min(max(round(gx),1),W); iy = min(max(round(gy),1),H); lin = sub2ind([H W], iy, ix);
    dOut = bwdist(body)*pix; dIn = bwdist(~body)*pix;
    x0 = min(gx(:)); x1 = max(gx(:)); y0 = min(gy(:)); y1 = max(gy(:));
    nb = gx > x0+border*(x1-x0) & gx < x1-border*(x1-x0) & gy > y0+border*(y1-y0) & gy < y1-border*(y1-y0) ...
         & gx > border*W & gx < (1-border)*W & gy > border*H & gy < (1-border)*H;
    % background: try the strict setting first, relax only if too few nodes
    lvl = 0;
    for L = 1:size(bgLevels,1)
        bIn = bgLevels(L,1); bd = bgLevels(L,2);
        nbL = gx > x0+bd*(x1-x0) & gx < x1-bd*(x1-x0) & gy > y0+bd*(y1-y0) & gy < y1-bd*(y1-y0) ...
              & gx > bd*W & gx < (1-bd)*W & gy > bd*H & gy < (1-bd)*H;
        mBg = nbL & dOut(lin) > bIn;
        if nnz(mBg) >= 10, lvl = L; break; end
    end
    mEdge = nb & body(lin) & dIn(lin) <= band; mCell = nb & body(lin);
    if lvl == 0 || nnz(mEdge) < 5, continue; end
    bgLevelUsed(a) = lvl;
    gridInfo = struct('ni',ni,'nj',nj,'nBg',nnz(mBg),'nEdge',nnz(mEdge));
    bx = ux(mBg) - median(ux(mBg)); by = uy(mBg) - median(uy(mBg));
    sig(a) = sqrt(mean([bx; by].^2));
    uEdge(a) = mean(hypot(ux(mEdge), uy(mEdge))); uBgMed(a) = median(hypot(ux(mBg), uy(mBg)));
    sc = tfmTikhonovScan(ux, uy, G, lam, sig(a));
    pick(a,1) = tfmLcorner(sc.res2, sc.sol2);
    [~, pick(a,2)] = min(sc.gcv);
    iDsc = find(sc.res2/sc.M >= sig(a)^2, 1); if isempty(iDsc), iDsc = nL; end; pick(a,3) = iDsc;
    [~, pick(a,4)] = max(sc.logEv); [~, iB] = max(sc.logEvB); pick(a,5) = iB; sigFree(a) = sc.sigEst(iB);
    for i = 1:nL
        [tx, ty] = tfmTikhonovSolve(ux, uy, G, lam(i)); tm = hypot(tx, ty);
        acc.tEdge(a,i) = mean(tm(mEdge)); acc.tCell95(a,i) = prctile(tm(mCell),95);
        acc.tBg(a,i) = mean(tm(mBg)); acc.tBg95(a,i) = prctile(tm(mBg),95);
    end
    acc.dof(a,:) = sc.dof;
    % spatial correlation of the background noise (neighbouring grid nodes)
    rx = nan(ni,nj); ry = rx; rx(mBg) = bx; ry(mBg) = by;
    pr = [reshape(rx(1:end-1,:),[],1) reshape(rx(2:end,:),[],1); reshape(ry(:,1:end-1),[],1) reshape(ry(:,2:end),[],1); ...
          reshape(rx(:,1:end-1),[],1) reshape(rx(:,2:end),[],1); reshape(ry(1:end-1,:),[],1) reshape(ry(2:end,:),[],1)];
    pr = pr(all(isfinite(pr),2),:); if size(pr,1) > 10, cc = corrcoef(pr); noiseCorr(a) = cc(1,2); end
    % synthetic test on the middle sampled frame: a realistic traction that is
    % zero off the cell, its displacement plus white noise of the measured sigma
    if a == round(nFr/2) || (isempty(synth) && a == nFr)
        cellG = reshape(body(lin) | dOut(lin) <= 1, ni, nj);
        [tx0, ty0] = tfmTikhonovSolve(ux, uy, G, lam(pick(a,2)));
        tx0(~cellG) = 0; ty0(~cellG) = 0;
        [sx, sy] = tfmForward(tx0, ty0, G);
        rng(1); nx = sig(a)*randn(ni,nj); ny = sig(a)*randn(ni,nj);
        scS = tfmTikhonovScan(sx+nx, sy+ny, G, lam, sig(a));
        e = nan(1,nL); eE = e; bE = e; bC = e; bB = e;
        tm0 = hypot(tx0,ty0);
        for i = 1:nL
            [tx, ty] = tfmTikhonovSolve(sx+nx, sy+ny, G, lam(i)); tm = hypot(tx,ty);
            e(i)  = sqrt(sum((tx(:)-tx0(:)).^2 + (ty(:)-ty0(:)).^2)/sum(tx0(:).^2 + ty0(:).^2));
            eE(i) = sqrt(sum((tx(mEdge)-tx0(mEdge)).^2 + (ty(mEdge)-ty0(mEdge)).^2)/sum(tx0(mEdge).^2 + ty0(mEdge).^2));
            bE(i) = mean(tm(mEdge))/mean(tm0(mEdge));               % edge magnitude, recovered / true
            bC(i) = prctile(tm(mCell),95)/prctile(tm0(mCell),95);    % peak, recovered / true
            bB(i) = mean(tm(mBg));                                   % background (true is 0), Pa
        end
        pS = nan(1,5); pS(1) = tfmLcorner(scS.res2, scS.sol2); [~, pS(2)] = min(scS.gcv);
        iDs = find(scS.res2/scS.M >= sig(a)^2, 1); if isempty(iDs), iDs = nL; end; pS(3) = iDs;
        [~, pS(4)] = max(scS.logEv); [~, pS(5)] = max(scS.logEvB);
        synth = struct('frame',t,'err',e,'errEdge',eE,'ratioEdge',bE,'ratioPeak',bC,'bgPa',bB,'pick',pS, ...
            'trueEdge',mean(tm0(mEdge)),'truePeak',prctile(tm0(mCell),95));
    end
end
okF = isfinite(sig);
R = struct('file',mdFile,'E',E,'nu',nu,'pix_um',pix,'dt',MD.timeInterval_,'spacing_um',sp_um,'interbead_um',interbead, ...
    'lamTilde',lt,'lambda',lam,'frames',frames(okF),'sigma_um',sig(okF),'sigmaFree_um',sigFree(okF), ...
    'uEdge_um',uEdge(okF),'uBgMed_um',uBgMed(okF),'pickPerFrame',pick(okF,:), ...
    'rules',{{'lcorner','gcv','discrepancy','bayesFixed','bayesFree'}},'grid',gridInfo, ...
    'bgLevels',bgLevels,'noiseCorr',noiseCorr(okF),'synth',synth,'bgLevelUsed',bgLevelUsed(okF),'origMethod',fp.method,'origReg',fp.regParam);
f = fieldnames(acc); for k = 1:numel(f), R.(f{k}) = mean(acc.(f{k})(okF,:), 1, 'omitnan'); end
R.pick = round(median(pick(okF,:), 1, 'omitnan'));
end

function v = gfd(s,f,d), if isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end, end
