function edge = sampleFilopodiaEdgeTraction(movieData, filopodia, forceField, p)
%SAMPLEFILOPODIAEDGETRACTION  Cell-edge (lamellipodial) traction excluding
%filopodia. Called at the end of Process 5 (sampleMovieFilopodia).
%
% Per frame:
%   band     = pixels of the P1 cell body within EdgeBandWidth_nm of the cell
%              boundary (image borders do not count as boundary),
%   excluded = band nodes within EdgeExcludeRadius_nm of any filopodium base
%              or shaft point present in that frame,
%   edge traction = traction at the TFM force-grid nodes inside band and not
%              excluded (native grid nodes, no interpolation).
% Traction is also decomposed against the inward edge normal:
%   normal (+ = pointing into the cell), tangential (absolute value).
% For context, the same statistics are stored for the cell interior (body
% deeper than the band) and for the excluded filopodia-base zone.
%
% edge fields (1 x nFrames unless noted):
%   magMean, magMedian, normalMean, tangAbsMean      edge band, filopodia excluded (Pa)
%   interiorMagMean, filoZoneMagMean                 (Pa)
%   nNodes, nNodesFiloZone, nNodesInterior, bandArea_um2
%   summary (struct of time-averaged scalars), params, gridSpacing_px
% Sangyoon J. Han / 2026

pix = movieData.pixelSize_; if isempty(pix), pix = 1; end      % nm / px
bandNm = gfd(p,'EdgeBandWidth_nm',2000);
exclNm = gfd(p,'EdgeExcludeRadius_nm',1000);
bandPx = max(1, bandNm/pix);
exclPx = exclNm/pix;
nF = movieData.nFrames_;

iSeg = movieData.getProcessIndex('FilopodiaSegmentationProcess',1,0);
assert(~isempty(iSeg), 'Edge traction needs FilopodiaSegmentationProcess (P1).');
segOutDir = movieData.processes_{iSeg}.funParams_.OutputDirectory;

z = nan(1,nF);
edge = struct('magMean',z,'magMedian',z,'normalMean',z,'tangAbsMean',z, ...
    'interiorMagMean',z,'filoZoneMagMean',z,'nNodes',zeros(1,nF), ...
    'nNodesFiloZone',zeros(1,nF),'nNodesInterior',zeros(1,nF),'bandArea_um2',z);
edge.params = struct('EdgeBandWidth_nm',bandNm,'EdgeExcludeRadius_nm',exclNm, ...
    'bandPx',bandPx,'exclPx',exclPx,'pixelSize_nm',pix);
edge.gridSpacing_px = NaN;
% traction QC: background (noise) traction just outside the cell, where no
% real force is expected. Nodes in a ring EdgeBgDist_nm..EdgeBgOuter_nm from
% the cell body, away from all filopodia. Image corners and borders are NOT
% used (EdgeBgBorderFrac of the image size is excluded on every side): there
% the beads are often out of focus and the traction noise is higher, which
% would overestimate the noise floor that applies near the cell.
bgPx    = gfd(p,'EdgeBgDist_nm',4000)/pix;
bgOutPx = gfd(p,'EdgeBgOuter_nm',10000)/pix;
bgBorder= gfd(p,'EdgeBgBorderFrac',0.12);
edge.params.EdgeBgOuter_nm = bgOutPx*pix; edge.params.EdgeBgBorderFrac = bgBorder;
edge.bgMagMean = z; edge.bgMag95 = z; edge.nNodesBg = zeros(1,nF); edge.cellMag95 = z;
edge.params.EdgeBgDist_nm = bgPx*pix;

% filopodia points (base + shaft path) per frame, for the exclusion zone
exPts = cell(1,nF); for t = 1:nF, exPts{t} = zeros(0,2); end
hasPath = isfield(filopodia,'shaftPath');
for f = 1:numel(filopodia)
    fil = filopodia(f);
    for j = 1:numel(fil.frames)
        t = fil.frames(j); if t<1 || t>nF, continue; end
        pts = [double(fil.tipPos(j,:)); double(fil.basePos(j,:))];
        if hasPath && numel(fil.shaftPath)>=j && size(fil.shaftPath{j},1)>=2
            pts = double(fil.shaftPath{j});
        end
        exPts{t} = [exPts{t}; pts]; %#ok<AGROW>
    end
end

progressText(0,'Edge traction','Filopodia P5 edge traction');
[~, anaWin] = applyFilopodiaAnalysisWindow(movieData, []);
for t = 1:nF
    if ~anaWin.frames(t), continue; end
    if isempty(forceField) || numel(forceField)<t || isempty(forceField(t).pos), continue; end
    fn = fullfile(segOutDir, sprintf('filoSeg_frame_%04d.mat', t));
    if exist(fn,'file')~=2, continue; end
    S = load(fn,'bodyMask'); body = logical(S.bodyMask);
    if ~any(body(:)), continue; end
    [H,W] = size(body);
    dIn = double(bwdist(~body));                 % depth inside the cell (px)
    [gx,gy] = gradient(dIn);                     % [d/dx, d/dy]; points inward
    band = body & dIn <= bandPx;
    if ~isempty(anaWin.region) && isequal(size(anaWin.region), size(body)), band = band & anaWin.region; end
    edge.bandArea_um2(t) = nnz(band)*(pix/1000)^2;

    P = double(forceField(t).pos); V = double(forceField(t).vec);
    ok = all(isfinite(P),2) & all(isfinite(V),2);
    ix = round(P(:,1)); iy = round(P(:,2));
    ok = ok & ix>=1 & ix<=W & iy>=1 & iy<=H;
    P = P(ok,:); V = V(ok,:); ix = ix(ok); iy = iy(ok);
    if isempty(P), continue; end
    if isnan(edge.gridSpacing_px)
        ux = unique(ix); if numel(ux) > 1, edge.gridSpacing_px = median(diff(ux)); end
    end
    lin = sub2ind([H W], iy, ix);
    mag = hypot(V(:,1),V(:,2));                  % n x 1
    inBand = band(lin);                          % n x 1
    inInterior = body(lin) & ~inBand;

    nearFilo = false(size(mag));
    E = exPts{t};
    if ~isempty(E) && any(inBand)
        ib = find(inBand);
        D = hypot(P(ib,1) - E(:,1)', P(ib,2) - E(:,2)');    % nBand x nPts
        nearFilo(ib) = min(D,[],2) <= exclPx;
    end
    keep = inBand & ~nearFilo;
    fz   = inBand & nearFilo;

    edge.nNodes(t) = nnz(keep); edge.nNodesFiloZone(t) = nnz(fz); edge.nNodesInterior(t) = nnz(inInterior);
    if any(keep)
        nx = gx(lin(keep)); ny = gy(lin(keep));
        nn = max(hypot(nx,ny), eps); nx = nx./nn; ny = ny./nn;
        vn = V(keep,1).*nx + V(keep,2).*ny;              % + = into the cell
        vt = -V(keep,1).*ny + V(keep,2).*nx;
        edge.magMean(t)     = mean(mag(keep));
        edge.magMedian(t)   = median(mag(keep));
        edge.normalMean(t)  = mean(vn);
        edge.tangAbsMean(t) = mean(abs(vt));
    end
    if any(inInterior), edge.interiorMagMean(t) = mean(mag(inInterior)); end
    dOutMap = double(bwdist(body));
    % borders: of the IMAGE and of the FORCE FIELD itself (the traction
    % solution has artifacts along the outline of its grid, which is usually
    % smaller than the image)
    gx0 = min(P(:,1)); gx1 = max(P(:,1)); gy0 = min(P(:,2)); gy1 = max(P(:,2));
    mgx = bgBorder*(gx1-gx0); mgy = bgBorder*(gy1-gy0);
    notBorder = ix > bgBorder*W & ix < (1-bgBorder)*W & iy > bgBorder*H & iy < (1-bgBorder)*H ...
        & P(:,1) > gx0+mgx & P(:,1) < gx1-mgx & P(:,2) > gy0+mgy & P(:,2) < gy1-mgy;
    far = dOutMap(lin) > bgPx & dOutMap(lin) <= bgOutPx & notBorder;
    % peak traction of the cell: 95th percentile over all nodes on the cell,
    % force-field border excluded. Forces are localized (protrusions), so the
    % mean over the whole edge underestimates the signal.
    inCell = body(lin) & P(:,1) > gx0+mgx & P(:,1) < gx1-mgx & P(:,2) > gy0+mgy & P(:,2) < gy1-mgy;
    if nnz(inCell) >= 10
        mc = sort(mag(inCell));
        edge.cellMag95(t) = mc(max(1, round(0.95*numel(mc))));
    end
    if ~isempty(E) && any(far)
        jf = find(far);
        Db = hypot(P(jf,1) - E(:,1)', P(jf,2) - E(:,2)');
        far(jf(min(Db,[],2) <= max(2*exclPx, 1))) = false;
    end
    edge.nNodesBg(t) = nnz(far);
    if nnz(far) >= 10
        mb = sort(mag(far));
        edge.bgMagMean(t) = mean(mb);
        edge.bgMag95(t)   = mb(max(1, round(0.95*numel(mb))));
    end
    if any(fz),         edge.filoZoneMagMean(t) = mean(mag(fz)); end
    progressText(t/nF,'Edge traction');
end

if ~isnan(edge.gridSpacing_px) && bandPx < edge.gridSpacing_px
    warning('FilopodiaSampling:edgeBandNarrow', ...
        'Edge band (%.1f px) is narrower than the force grid spacing (%.1f px).', bandPx, edge.gridSpacing_px);
end
m = @(v) mean(v(isfinite(v)));
edge.summary = struct('magMean',m(edge.magMean),'magMedian',m(edge.magMedian), ...
    'normalMean',m(edge.normalMean),'tangAbsMean',m(edge.tangAbsMean), ...
    'interiorMagMean',m(edge.interiorMagMean),'filoZoneMagMean',m(edge.filoZoneMagMean), ...
    'nNodesMean',mean(edge.nNodes(isfinite(edge.magMean))),'nFramesUsed',nnz(isfinite(edge.magMean)));
edge.summary.bgMagMean = m(edge.bgMagMean);
edge.summary.bgMag95   = m(edge.bgMag95);
edge.summary.snrEdge   = edge.summary.magMean / edge.summary.bgMagMean;
edge.summary.snrInterior = edge.summary.interiorMagMean / edge.summary.bgMagMean;
edge.summary.cellMag95 = m(edge.cellMag95);
edge.summary.snrPeak   = edge.summary.cellMag95 / edge.summary.bgMag95;   % peak signal / peak noise
fprintf('Traction QC: cell 95th pct %.1f Pa vs background 95th pct %.1f Pa, peak ratio = %.2f.\n', ...
    edge.summary.cellMag95, edge.summary.bgMag95, edge.summary.snrPeak);
fprintf('Traction QC: background %.1f Pa (95th pct %.1f Pa), edge/background = %.2f.\n', ...
    edge.summary.bgMagMean, edge.summary.bgMag95, edge.summary.snrEdge);
if edge.summary.snrPeak < 2
    warning('FilopodiaSampling:lowTractionSNR', ...
        'Peak cell traction is only %.2f x the peak background traction; this movie may be too noisy for traction analysis.', edge.summary.snrPeak);
end
fprintf('Edge traction: %d frames, mean |T| edge %.1f Pa (interior %.1f, filopodia zone %.1f), %.0f nodes/frame.\n', ...
    edge.summary.nFramesUsed, edge.summary.magMean, edge.summary.interiorMagMean, ...
    edge.summary.filoZoneMagMean, edge.summary.nNodesMean);
end

function v = gfd(s,n,d), if isfield(s,n)&&~isempty(s.(n)), v=s.(n); else, v=d; end, end
