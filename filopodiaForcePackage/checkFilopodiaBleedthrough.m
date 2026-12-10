function T = checkFilopodiaBleedthrough(mlOrPath, iChanTal, iChanBead, nSample)
%CHECKFILOPODIABLEEDTHROUGH  Measure how much of the bead channel leaks into
%the talin channel, for every movie of a MovieList (or one MovieData).
%
%   T = checkFilopodiaBleedthrough('/path/to/movieList.mat')
%   T = checkFilopodiaBleedthrough(ML, iChanTal, iChanBead, nSample)
%
% Outside the cell the talin channel should contain no structure, so any
% correlation with the bead image there is bleed-through. For nSample frames
% (default 3: first, middle, last) and the pixels farther than 30 px from the
% P1 cell body (all pixels if P1 was not run):
%   r      Pearson correlation of talin vs bead intensity (0 = no leak)
%   alpha  regression slope: talin = alpha * bead + const (leak coefficient)
%   leakOverCell  alpha * (bright bead - bead background) divided by the
%          talin signal of the cell body above background: how bright a
%          leaked bead is compared to the cell (values near or above the
%          brightness of a tip punctum make beads look like filopodia tips)
% iChanBead defaults to the channel of the TFM displacement step, else 2.
% Flags r > 0.3. Read-only: nothing is changed on disk.
% Sangyoon J. Han / 2026

if nargin < 2 || isempty(iChanTal),  iChanTal = 1; end
if nargin < 3, iChanBead = []; end
if nargin < 4 || isempty(nSample),   nSample = 3; end
if ischar(mlOrPath) || isstring(mlOrPath)
    S = load(char(mlOrPath)); fn = fieldnames(S); obj = S.(fn{1});
    if isa(obj,'MovieList'), obj = MovieList.load(char(mlOrPath)); else, obj = MovieData.load(char(mlOrPath)); end
else
    obj = mlOrPath;
end
if isa(obj,'MovieList'), movies = obj.movies_; else, movies = {obj}; end

nM = numel(movies);
r = nan(nM,1); alpha = nan(nM,1); leak = nan(nM,1); beadCh = nan(nM,1); name = cell(nM,1);
for k = 1:nM
    MD = movies{k};
    name{k} = MD.movieDataPath_;
    ib = iChanBead;
    if isempty(ib)
        ip = MD.getProcessIndex('DisplacementFieldCalculationProcess',1,0);
        if ~isempty(ip) && isfield(MD.processes_{ip}.funParams_,'ChannelIndex')
            ib = MD.processes_{ip}.funParams_.ChannelIndex(1);
        else
            ib = 2;
        end
    end
    if ib == iChanTal || ib > numel(MD.channels_), continue; end
    beadCh(k) = ib;
    segDir = '';
    is = MD.getProcessIndex('FilopodiaSegmentationProcess',1,0);
    if ~isempty(is), segDir = MD.processes_{is}.funParams_.OutputDirectory; end
    frames = unique(round(linspace(1, MD.nFrames_, nSample)));
    rr = nan(numel(frames),1); aa = rr; ll = rr;
    for q = 1:numel(frames)
        t = frames(q);
        tal  = double(MD.channels_(iChanTal).loadImage(t));
        bead = double(MD.channels_(ib).loadImage(t));
        if ~isequal(size(tal), size(bead)), continue; end
        out = true(size(tal)); body = [];
        fnm = fullfile(segDir, sprintf('filoSeg_frame_%04d.mat', t));
        if ~isempty(segDir) && exist(fnm,'file') == 2
            Sg = load(fnm,'bodyMask'); body = logical(Sg.bodyMask);
            out = bwdist(body) > 30;
        end
        if nnz(out) < 1000, continue; end
        x = bead(out); y = tal(out);
        x0 = x - mean(x); y0 = y - mean(y);
        vx = sum(x0.^2); vy = sum(y0.^2);
        if vx <= 0 || vy <= 0, continue; end
        aa(q) = sum(x0.*y0)/vx;
        rr(q) = sum(x0.*y0)/sqrt(vx*vy);
        xs = sort(x); beadPeak = xs(max(1,round(0.999*numel(xs)))) - median(x);
        if ~isempty(body) && any(body(:))
            cellSig = mean(tal(body)) - median(y);
            if cellSig > 0, ll(q) = aa(q)*beadPeak/cellSig; end
        end
    end
    r(k) = mean(rr(isfinite(rr))); alpha(k) = mean(aa(isfinite(aa))); leak(k) = mean(ll(isfinite(ll)));
    flag = ''; if r(k) > 0.3, flag = '   <-- BLEED-THROUGH'; end
    fprintf('movie %2d: bead ch %d, r = %5.2f, alpha = %6.3f, leaked bead / cell signal = %5.2f%s\n', ...
        k, ib, r(k), alpha(k), leak(k), flag);
end
T = table((1:nM)', beadCh, r, alpha, leak, name, 'VariableNames', {'movie','beadChannel','r','alpha','leakOverCell','path'});
end
