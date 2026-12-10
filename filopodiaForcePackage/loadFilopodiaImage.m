function [img, info] = loadFilopodiaImage(movieData, iChan, t)
%LOADFILOPODIAIMAGE  Load frame t of the talin channel for the
%FilopodiaForcePackage, with the bead channel's bleed-through removed.
%Every step of the package (P1, P2, P5, previews) loads images through this
%function, so they all see the same corrected image.
%
%   [img, info] = loadFilopodiaImage(movieData, iChan, t)
%
% Correction (linear unmixing):  img = talin - alpha * (bead - median(bead))
%   alpha is estimated per frame by regressing talin on bead intensity over
%   background pixels (where the Gaussian-blurred talin image, sigma 10 px, is
%   below its 40th percentile, i.e. away from the cell), where the talin
%   channel should contain no structure. alpha is clipped to [0, BleedMaxAlpha].
% Settings are read from the P1 process (FilopodiaSegmentationProcess) so all
% steps agree:
%   BleedCorrection   (true)  set false to load the raw image
%   BleedChannelIndex ([])    bead channel; [] = channel of the TFM
%                             displacement step. No correction if it is
%                             missing or equals iChan.
%   BleedMaxAlpha     (0.5)
% info: .corrected (logical), .alpha, .beadChannel
% Sangyoon J. Han / 2026

img = double(movieData.channels_(iChan).loadImage(t));
info = struct('corrected',false,'alpha',0,'beadChannel',[]);

doCorr = true; ib = []; maxA = 0.5;
ip = movieData.getProcessIndex('FilopodiaSegmentationProcess',1,0);
if ~isempty(ip)
    fp = movieData.processes_{ip}.funParams_;
    if isfield(fp,'BleedCorrection')   && ~isempty(fp.BleedCorrection),   doCorr = logical(fp.BleedCorrection); end
    if isfield(fp,'BleedChannelIndex') && ~isempty(fp.BleedChannelIndex), ib = fp.BleedChannelIndex(1); end
    if isfield(fp,'BleedMaxAlpha')     && ~isempty(fp.BleedMaxAlpha),     maxA = fp.BleedMaxAlpha; end
end
if ~doCorr, return; end
if isempty(ib)
    id = movieData.getProcessIndex('DisplacementFieldCalculationProcess',1,0);
    if ~isempty(id) && isfield(movieData.processes_{id}.funParams_,'ChannelIndex') ...
            && ~isempty(movieData.processes_{id}.funParams_.ChannelIndex)
        ib = movieData.processes_{id}.funParams_.ChannelIndex(1);
    end
end
if isempty(ib) || ib == iChan || ib < 1 || ib > numel(movieData.channels_), return; end
bead = double(movieData.channels_(ib).loadImage(t));
if ~isequal(size(bead), size(img)), return; end

sm = imgaussfilt(img, 10);
v = sort(sm(:));
bgMask = sm <= v(max(1, round(0.4*numel(v))));
x = bead(bgMask); y = img(bgMask);
x0 = x - mean(x); y0 = y - mean(y);
vx = sum(x0.^2);
if vx <= 0, return; end
alpha = min(max(sum(x0.*y0)/vx, 0), maxA);
img = img - alpha*(bead - median(bead(:)));
info.corrected = true; info.alpha = alpha; info.beadChannel = ib;
end
