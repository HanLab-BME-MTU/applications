function [msg,info] = tfm3dCheckInput(c,findBeads,MD)
%TFM3DCHECKINPUT  Check the entries of TFM3DGUI before anything is calculated.
% Stops with one readable error that lists every problem, otherwise returns a summary.
% findBeads=true also reads the first stacks and looks for beads:
% info.beads, info.cell (first time point), info.nBeads, info.surfaceZ (um).
% MD (optional): the images are the channels of this movie, else c.beadDir and c.cellDir.
if nargin<3, MD = []; end
e = {}; info = struct('beads',[],'cell',[],'nBeads',NaN,'surfaceZ',NaN); sz = []; b = {}; k = {};
if ~isempty(MD)
    sz = [MD.imSize_ MD.zSize_]; nT = MD.nFrames_; nc = numel(MD.channels_); iB = channelNumber(c.beadDir); iC = channelNumber(c.cellDir);
    if numel(sz)<3 || sz(3)<5, e{end+1} = 'This movie has no z-stacks. TFM3D needs one stack per time point.'; sz = []; end
    if ~(iB>=1 && iB<=nc), e{end+1} = 'Beads: choose a channel of the movie.'; end
    if ~(iC>=0 && iC<=nc), e{end+1} = 'Cell: choose a channel of the movie, or leave it empty.'; end
    if iB==iC, e{end+1} = 'Beads and cell are the same channel.'; end
else
    b = tifs(c.beadDir); nT = numel(b);
    if isempty(c.beadDir) || ~exist(c.beadDir,'dir'), e{end+1} = 'Bead stacks: folder not found.';
    elseif nT<2, e{end+1} = sprintf('Bead stacks: %d TIFF file(s) in the folder, at least 2 time points are needed.',nT);
    else
        [sz,q] = sizes(b); if q, e{end+1} = 'Bead stacks: the files differ in size or number of slices.'; end
        if sz(3)<5, e{end+1} = sprintf('Bead stacks: only %d slice(s) per file. One multi-page TIFF per time point is needed.',sz(3)); end
    end
    if ~isempty(c.cellDir)
        k = tifs(c.cellDir); if numel(k)~=nT, e{end+1} = sprintf('Cell stacks: %d files, but %d bead stacks.',numel(k),nT);
        elseif ~isempty(sz) && ~isequal(sizes(k),sz), e{end+1} = 'Cell stacks and bead stacks differ in size.'; end
    end
end
if isempty(c.refPath) || exist(c.refPath,'file')~=2, e{end+1} = 'Reference stack: file not found.';
elseif ~isempty(sz) && ~isequal(sizes({c.refPath}),sz), r = sizes({c.refPath});
    e{end+1} = sprintf('Reference stack is %d x %d x %d, the bead stacks are %d x %d x %d.',r,sz);
end
if isempty(c.outDir), e{end+1} = 'Results: choose a folder.'; end
one = {'pixelSize','Pixel size';'zStep','Z step';'timeInterval','Time interval';'YoungModulus','Young''s modulus';'gelThickness','Gel thickness'};
for i=1:size(one,1), v = c.(one{i,1}); if ~isscalar(v) || ~(v>0), e{end+1} = [one{i,2} ' must be one positive number.']; end, end %#ok<AGROW>
if ~isscalar(c.PoissonRatio) || ~(c.PoissonRatio>=0 && c.PoissonRatio<=0.5), e{end+1} = 'Poisson''s ratio must be between 0 and 0.5.'; end
if numel(c.psfSigma)~=2 || ~all(c.psfSigma>0), e{end+1} = 'Bead sigma needs two positive numbers, for example [0.16 0.45].'; end
if ~isempty(c.numAperture) && ~(isscalar(c.numAperture) && c.numAperture>0 && c.numAperture<1.8), e{end+1} = 'Numerical aperture must be between 0 and 1.8, or empty.'; end
if ~isempty(c.emissionWavelength) && ~(isscalar(c.emissionWavelength) && c.emissionWavelength>=300 && c.emissionWavelength<=1200), e{end+1} = 'Bead emission must be 300 to 1200 nm, or empty.'; end
if ~isempty(c.camBitdepth) && ~(isscalar(c.camBitdepth) && c.camBitdepth>0 && ~mod(c.camBitdepth,2)), e{end+1} = 'Camera bit depth must be an even number, or empty.'; end
if ~isempty(c.maskPath)
    if exist(c.maskPath,'file')~=2, e{end+1} = 'Cell mask: file not found.';
    elseif ~isempty(sz), m = imfinfo(c.maskPath); if m(1).Height~=sz(1) || m(1).Width~=sz(2), e{end+1} = 'Cell mask must have the same width and height as the images.'; end, end
end
if ~isempty(e), error('tfm3d:input','%s',strjoin(e,sprintf('\n'))); end
um = [sz(2) sz(1)]*c.pixelSize/1000;
msg = {sprintf('%d time points, %d x %d x %d voxels = %.0f x %.0f x %.1f um',nT,sz(2),sz(1),sz(3),um,sz(3)*c.zStep/1000)};
if strcmp(c.method,'FastBEM') && isempty(c.maskPath), msg{end+1} = 'Note: FastBEM without a cell mask is slow. Add a mask or use FTTC.'; end
if c.pixelSize<20 || c.pixelSize>1000 || c.zStep<20 || c.zStep>3000, msg{end+1} = 'Note: unusual pixel size or z step. Both are in nm.'; end
if nargin<2 || ~findBeads, return; end
p = tfm3dDefaultParams(); p.pixelSize = c.pixelSize/1000; p.zStep = c.zStep/1000; p.zUp = c.zUp; p.psfSigma = c.psfSigma;
if isempty(MD)
    info.beads = double(tfm3dReadTiff(b{1})); if ~isempty(k), info.cell = double(tfm3dReadTiff(k{1})); end
else
    info.beads = double(MD.channels_(iB).loadStack(1)); if iC>0, info.cell = double(MD.channels_(iC).loadStack(1)); end
end
r = tfm3dPrepareBeads(tfm3dReadTiff(c.refPath),p); info.nBeads = size(r.vox,1); info.surfaceZ = r.surfaceZ; dn = info.nBeads/prod(um);
msg{end+1} = sprintf('%d beads found in the reference (%.2f per um^2), gel surface at z = %.1f um',info.nBeads,dn,r.surfaceZ);
if dn<0.5, msg{end+1} = 'Note: few beads. Small adhesions will not be resolved.'; end
if ~isempty(info.cell)
    q = squeeze(mean(mean(info.cell,1),2)); if c.zUp<0, q = q(end:-1:1); end
    top = ((1:sz(3))'-0.5)*p.zStep>r.surfaceZ;
    if mean(q(top))<mean(q(~top)), msg{end+1} = 'WARNING: the cell seems to be BELOW the gel. Change "Cell is on the side of", otherwise up and down forces are swapped.'; return; end
end
msg{end+1} = 'Images OK. Please check in the side view that the cell is on top.';
end
function f = tifs(d)
f = {}; if isempty(d) || ~exist(d,'dir'), return; end
q = [dir(fullfile(d,'*.tif')); dir(fullfile(d,'*.tiff'))]; f = unique(cellfun(@(n) fullfile(d,n),{q.name},'UniformOutput',false));
end
function [s,differ] = sizes(f)
s = []; differ = false;
for i=1:numel(f), t = imfinfo(f{i}); a = [t(1).Height t(1).Width numel(t)]; if i==1, s = a; elseif ~isequal(a,s), differ = true; end, end
end
function k = channelNumber(s), k = 0; if ~isempty(s), k = sscanf(s,'%d',1); if isempty(k), k = -1; end, end, end
