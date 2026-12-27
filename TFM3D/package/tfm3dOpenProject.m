function MD = tfm3dOpenProject(c,old)
%TFM3DOPENPROJECT  MovieData with TFM3DPackage from the entries of TFM3DGUI.
% MD = tfm3dOpenProject(c)      new movie from image folders, never replaces a saved movie
% MD = tfm3dOpenProject(c,MD)   existing movie: metadata that are still empty are filled in,
%                               the package is added if missing, changed settings are stored
new = nargin<2 || isempty(old);
if new
    c.outDir = tfm3dAbsPath(c.outDir);
    if exist(fullfile(c.outDir,'movieData.mat'),'file')
        error('tfm3d:project','The results folder already holds a movie (movieData.mat).\nPress "Open movie" to continue it, or choose a new results folder.');
    end
    cellDir = c.cellDir; if ~isempty(cellDir), cellDir = tfm3dAbsPath(cellDir); end
    MD = setupTFM3DPackage(tfm3dAbsPath(c.beadDir),c.refPath,c.outDir,c.pixelSize,c.zStep,c.timeInterval,cellDir); b = 1;
else
    MD = old; b = channelNumber(c.beadDir);
end
q = {'pixelSize','pixelSize_';'zStep','pixelSizeZ_';'timeInterval','timeInterval_';'numAperture','numAperture_';'camBitdepth','camBitdepth_'};
for i=1:size(q,1), if isempty(MD.(q{i,2})) && ~isempty(c.(q{i,1})), MD.(q{i,2}) = c.(q{i,1}); end, end
h = MD.channels_(b); if isempty(h.emissionWavelength_) && ~isempty(c.emissionWavelength), h.emissionWavelength_ = c.emissionWavelength; end
% after the metadata, because the package refuses a movie without pixel size and z step
if ~new, tfm3dAddPackage(MD,c.refPath,b,channelNumber(c.cellDir)); end
if ~isempty(c.maskPath), c.maskPath = tfm3dAbsPath(c.maskPath); end
pkg = MD.packages_{MD.getPackageIndex('TFM3DPackage')}; use = {{},{'zUp','psfSigma'},{},{'YoungModulus','PoissonRatio','gelThickness','method','maskPath'}};
for i=1:numel(use)
    if isempty(use{i}), continue; end
    p = pkg.processes_{i}.funParams_; n = p; for k=1:numel(use{i}), n.(use{i}{k}) = c.(use{i}{k}); end
    if ~isequal(n,p), pkg.processes_{i}.setPara(n); end
end
MD.save();
end
function k = channelNumber(s), k = 0; if ~isempty(s), k = sscanf(s,'%d',1); end, end
