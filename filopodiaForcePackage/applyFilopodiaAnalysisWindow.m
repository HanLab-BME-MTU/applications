function [filopodia, win] = applyFilopodiaAnalysisWindow(movieData, filopodia)
%APPLYFILOPODIAANALYSISWINDOW  Restrict filopodia to the analysis frames and
%region set on the FilopodiaSamplingProcess (P5) parameters.
%
%   [filopodia, win] = applyFilopodiaAnalysisWindow(movieData, filopodia)
%
% P5 parameters (both optional; empty = no restriction):
%   AnalysisFrames     - frame numbers to analyze, e.g. 1:36
%   AnalysisRegionMask - path to a mask image (nonzero = analyze). A
%                        filopodium is kept when its median base position
%                        lies inside the mask.
% Per-frame fields of each filopodium are cut to the analysis frames and
% lifetime is recounted. Filopodia with no frames left are removed. P5 and
% P6 both call this, so their outputs describe the same filopodia.
%
% win.frames : logical 1 x nFrames, true for analysis frames
% win.region : logical mask (H x W), or [] for the whole image
% Sangyoon J. Han / 2026

nF = movieData.nFrames_;
win = struct('frames', true(1,nF), 'region', [], 'framesSpec', [], 'regionPath', '');
iSmp = movieData.getProcessIndex('FilopodiaSamplingProcess',1,0);
if isempty(iSmp), return; end
p = movieData.processes_{iSmp}.funParams_;

if isfield(p,'AnalysisFrames') && ~isempty(p.AnalysisFrames)
    fr = round(double(p.AnalysisFrames(:)'));
    fr = fr(fr>=1 & fr<=nF);
    win.frames = false(1,nF); win.frames(fr) = true;
    win.framesSpec = fr;
end
if isfield(p,'AnalysisRegionMask') && ~isempty(p.AnalysisRegionMask)
    m = imread(p.AnalysisRegionMask);
    win.region = any(m~=0, 3);
    win.regionPath = p.AnalysisRegionMask;
end
if all(win.frames) && isempty(win.region), return; end
if nargin < 2 || isempty(filopodia), return; end

% fields that are not per-frame even when their length happens to match
notPerFrame = {'tipTrackId','mergedTrackIds','adhTrackIds','kymo','ang','grade','lifetime'};
fn = fieldnames(filopodia);
keepFil = true(1,numel(filopodia));
for f = 1:numel(filopodia)
    fil = filopodia(f);
    n = numel(fil.frames);
    fr = double(fil.frames(:)');
    inWin = fr>=1 & fr<=nF;
    inWin(inWin) = win.frames(fr(inWin));
    if ~isempty(win.region) && any(inWin)
        bp = double(fil.basePos(inWin,:));
        c = round(median(bp,1,'omitnan'));
        [H,W] = size(win.region);
        inside = all(isfinite(c)) && c(1)>=1 && c(1)<=W && c(2)>=1 && c(2)<=H ...
            && win.region(c(2),c(1));
        inWin = inWin & inside;
    end
    if ~any(inWin), keepFil(f) = false; continue; end
    if all(inWin), continue; end
    for q = 1:numel(fn)
        if ismember(fn{q}, notPerFrame), continue; end
        v = fil.(fn{q});
        if iscell(v) && numel(v)==n
            fil.(fn{q}) = v(inWin);
        elseif (isnumeric(v) || islogical(v)) && ~isempty(v) && size(v,1)==n
            fil.(fn{q}) = v(inWin,:);
        elseif (isnumeric(v) || islogical(v) || iscell(v)) && isvector(v) && numel(v)==n
            fil.(fn{q}) = v(inWin);
        end
    end
    fil.lifetime = nnz(inWin);
    filopodia(f) = fil;
end
filopodia = filopodia(keepFil);
end
