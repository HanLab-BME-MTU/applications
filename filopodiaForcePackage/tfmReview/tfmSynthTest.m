function R = tfmSynthTest(mdFile, opt)
%TFMSYNTHTEST  How well 0th-order Tikhonov FTTC recovers a known traction in
%one movie, with the movie's own grid, cell shape and measured noise, as a
%function of the dimensionless regularization lamTilde (see tfmReviewMovie).
%
% Noise model (per frame): traction is zero off the cell, so background
% displacement that the cell's traction cannot explain is measurement noise.
% Solve lightly (lamTilde 0.1), set traction to 0 farther than 1 um from the
% cell, compute its displacement, and take the background residual. Its SD
% (sigma, per component, um) and neighbour correlation rho give the noise:
% white noise smoothed by a Gaussian of s grid units, exp(-1/(4 s^2)) = rho,
% scaled to sigma.
%
% Truths: 'A' the lightly solved traction masked to the cell (realistic
% layout, contains some noise itself); 'B' adhesion-like Gaussian spots
% (1 um FWHM) on the edge band, inward, magnitudes scaled so that their mean
% displacement in the edge band equals the measured one (independent of any
% lamTilde).
% Per truth and lamTilde, averaged over nRep noise draws and the frames:
%   errCell  relative L2 error on the cell
%   rEdge    recovered / true mean |t| in the edge band
%   rTip     recovered / true |t| at the spot centres (truth B) or the cell
%            95th pct (truth A)
%   bg       mean |t| in the background (true 0), Pa
% Sangyoon J. Han / 2026
if nargin < 2, opt = struct(); end
d = @(f,v) gfd(opt,f,v);
sp_um = d('spacing_um',0.6); nFr = d('nFrames',4); nRep = d('nRep',3); lt = d('lamTilde',logspace(-2.5,1,29));
band = 2; border = 0.12; bgLevels = [5 0.12; 3 0.12; 3 0.05];
MD = MovieData.load(mdFile,'askUser',false); pix = MD.pixelSize_/1000; nF = MD.nFrames_;
iD = MD.getProcessIndex('DisplacementFieldCorrectionProcess',1,0);
if isempty(iD), iD = MD.getProcessIndex('DisplacementFieldCalculationProcess',1,0); end
iF = MD.getProcessIndex('ForceFieldCalculationProcess',1,0); fp = MD.processes_{iF}.funParams_;
E = fp.YoungModulus; nu = fp.PoissonRatio;
Dd = load(MD.processes_{iD}.outFilePaths_{1},'displField'); df = Dd.displField;
iSeg = MD.getProcessIndex('FilopodiaSegmentationProcess',1,0); segDir = MD.processes_{iSeg}.funParams_.OutputDirectory;
sp_px = sp_um/pix; lamScale = (2*(1+nu)*sp_um/E)^2; nL = numel(lt);
frames = unique(round(linspace(1, min(nF,numel(df)), nFr+2))); frames = frames(2:end-1);
z = nan(numel(frames),nL);
A = struct('errCell',z,'rEdge',z,'rTip',z,'bg',z); B = A;
sigN = nan(numel(frames),1); rhoN = sigN; sigRaw = sigN; uEdge = sigN;
for a = 1:numel(frames)
    t = frames(a);
    try, Sb = load(fullfile(segDir, sprintf('filoSeg_frame_%04d.mat', t)),'bodyMask'); body = logical(Sb.bodyMask); catch, continue; end
    P = double(df(t).pos); V = double(df(t).vec); ok = all(isfinite(P),2) & all(isfinite(V),2); P = P(ok,:); V = V(ok,:);
    if size(P,1) < 50 || ~any(body(:)), continue; end
    [gm, u] = interp_vec2grid(P, V, sp_px);
    ux = u(:,:,1)*pix; uy = u(:,:,2)*pix; ux(~isfinite(ux)) = 0; uy(~isfinite(uy)) = 0; [ni, nj] = size(ux);
    G = tfmFourierGreen(ni, nj, sp_um, E, nu);
    [H, W] = size(body); gx = gm(:,:,1); gy = gm(:,:,2);
    ix = min(max(round(gx),1),W); iy = min(max(round(gy),1),H); lin = sub2ind([H W], iy, ix);
    dOut = bwdist(body)*pix; dIn = bwdist(~body)*pix;
    x0 = min(gx(:)); x1 = max(gx(:)); y0 = min(gy(:)); y1 = max(gy(:));
    nb = gx > x0+border*(x1-x0) & gx < x1-border*(x1-x0) & gy > y0+border*(y1-y0) & gy < y1-border*(y1-y0) ...
         & gx > border*W & gx < (1-border)*W & gy > border*H & gy < (1-border)*H;
    for L = 1:size(bgLevels,1)
        bd = bgLevels(L,2);
        nbL = gx > x0+bd*(x1-x0) & gx < x1-bd*(x1-x0) & gy > y0+bd*(y1-y0) & gy < y1-bd*(y1-y0) & gx > bd*W & gx < (1-bd)*W & gy > bd*H & gy < (1-bd)*H;
        mBg = nbL & dOut(lin) > bgLevels(L,1); if nnz(mBg) >= 10, break; end
    end
    if nnz(mBg) < 10, continue; end
    cellG = body(lin); cellD = cellG | dOut(lin) <= 1;
    mEdge = nb & cellG & dIn(lin) <= band; mCell = nb & cellG;
    % --- noise model from the residual the cell cannot explain
    [tx0, ty0] = tfmTikhonovSolve(ux, uy, G, 0.1*lamScale); tx0(~cellD) = 0; ty0(~cellD) = 0;
    [mx, my] = tfmForward(tx0, ty0, G);
    rx = ux - mx; ry = uy - my; rx = rx - median(rx(mBg)); ry = ry - median(ry(mBg));
    sigN(a) = sqrt(mean([rx(mBg); ry(mBg)].^2));
    bx = ux(mBg) - median(ux(mBg)); by = uy(mBg) - median(uy(mBg)); sigRaw(a) = sqrt(mean([bx; by].^2));
    rho = neighCorr(rx, ry, mBg); rhoN(a) = rho;
    s = sqrt(-1/(4*log(min(max(rho,0.02),0.98))));
    uEdge(a) = mean(hypot(ux(mEdge), uy(mEdge)));
    % --- truth B: spots on the edge band, pointing inward
    [gxI, gyI] = gradient(dIn); eb = find(mEdge & dIn(lin) >= 0.3 & dIn(lin) <= 1.5);
    nS = max(3, round(numel(eb)/12)); rng(10+a); pk = eb(randperm(numel(eb), min(nS, numel(eb))));
    [GX, GY] = ndgrid(1:ni, 1:nj); txB = zeros(ni,nj); tyB = txB; sd = (1/2.355)/sp_um;
    for q = 1:numel(pk)
        [pi_, pj] = ind2sub([ni nj], pk(q)); nx = gxI(lin(pk(q))); ny = gyI(lin(pk(q))); nn = max(hypot(nx,ny),eps);
        g = exp(-((GX-pi_).^2 + (GY-pj).^2)/(2*sd^2)); txB = txB + g*nx/nn; tyB = tyB + g*ny/nn;
    end
    [bxu, byu] = tfmForward(txB, tyB, G); kB = uEdge(a)/max(mean(hypot(bxu(mEdge),byu(mEdge))),eps);
    txB = kB*txB; tyB = kB*tyB; uxB = kB*bxu; uyB = kB*byu;
    [uxA, uyA] = tfmForward(tx0, ty0, G);
    truths = {tx0, ty0, uxA, uyA, false(ni,nj); txB, tyB, uxB, uyB, false(ni,nj)};
    truths{2,5}(pk) = true;
    for T = 1:2
        tX = truths{T,1}; tY = truths{T,2}; m0 = hypot(tX,tY);
        e = zeros(nRep,nL); rE = e; rT = e; bgv = e;
        for rp = 1:nRep
            rng(100*a + rp);
            nx_ = imgaussfilt(randn(ni,nj), s, 'Padding','circular'); ny_ = imgaussfilt(randn(ni,nj), s, 'Padding','circular');
            nx_ = nx_/std(nx_(:))*sigN(a); ny_ = ny_/std(ny_(:))*sigN(a);
            for i = 1:nL
                [qx, qy] = tfmTikhonovSolve(truths{T,3}+nx_, truths{T,4}+ny_, G, lt(i)*lamScale); qm = hypot(qx,qy);
                e(rp,i) = sqrt(sum((qx(mCell)-tX(mCell)).^2 + (qy(mCell)-tY(mCell)).^2)/sum(tX(mCell).^2 + tY(mCell).^2));
                rE(rp,i) = mean(qm(mEdge))/mean(m0(mEdge));
                if T == 1, rT(rp,i) = prctile(qm(mCell),95)/prctile(m0(mCell),95); else, rT(rp,i) = mean(qm(truths{T,5}))/mean(m0(truths{T,5})); end
                bgv(rp,i) = mean(qm(mBg));
            end
        end
        if T == 1, A.errCell(a,:) = mean(e); A.rEdge(a,:) = mean(rE); A.rTip(a,:) = mean(rT); A.bg(a,:) = mean(bgv);
        else,      B.errCell(a,:) = mean(e); B.rEdge(a,:) = mean(rE); B.rTip(a,:) = mean(rT); B.bg(a,:) = mean(bgv); end
    end
end
ok = isfinite(sigN);
f = fieldnames(A); for k = 1:numel(f), A.(f{k}) = mean(A.(f{k})(ok,:),1); B.(f{k}) = mean(B.(f{k})(ok,:),1); end
[~, iA] = min(A.errCell); [~, iB] = min(B.errCell);
R = struct('file',mdFile,'lamTilde',lt,'A',A,'B',B,'bestA',lt(iA),'bestB',lt(iB), ...
    'sigNoise_um',median(sigN(ok)),'sigRaw_um',median(sigRaw(ok)),'rhoNoise',median(rhoN(ok)),'uEdge_um',median(uEdge(ok)), ...
    'frames',frames(ok),'E',E);
end

function rho = neighCorr(rx, ry, m)
X = nan(size(rx)); Y = X; X(m) = rx(m); Y(m) = ry(m);
pr = [reshape(X(1:end-1,:),[],1) reshape(X(2:end,:),[],1); reshape(X(:,1:end-1),[],1) reshape(X(:,2:end),[],1); ...
      reshape(Y(1:end-1,:),[],1) reshape(Y(2:end,:),[],1); reshape(Y(:,1:end-1),[],1) reshape(Y(:,2:end),[],1)];
pr = pr(all(isfinite(pr),2),:); rho = NaN;
if size(pr,1) > 10, c = corrcoef(pr); rho = c(1,2); end
end
function v = gfd(s,f,d), if isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end, end
