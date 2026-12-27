function MD = tfm3dOpenProject(c)
%TFM3DOPENPROJECT  MovieData with TFM3DPackage from the entries of TFM3DGUI.
% A project that already exists in c.outDir is continued: its results stay, and only
% changed settings are stored. It is never replaced by one with other images.
c.outDir = tfm3dAbsPath(c.outDir); f = fullfile(c.outDir,'movieData.mat');
if exist(f,'file')
    MD = MovieData.load(f); o = tfm3dProjectSettings(MD); q = {'beadDir','cellDir','pixelSize','zStep','timeInterval'};
    for i=1:numel(q)
        a = o.(q{i}); b = c.(q{i}); if ischar(b) && ~isempty(b), b = tfm3dAbsPath(b); end
        if ischar(a), a = regexprep(a,'[\\/]+$',''); b = regexprep(b,'[\\/]+$',''); end
        if ~isequal(a,b)
            error('tfm3d:project','The results folder already holds a project with a different %s.\nChoose a new results folder, or press "Open project" to load the old settings.',q{i});
        end
    end
else
    MD = setupTFM3DPackage(tfm3dAbsPath(c.beadDir),c.refPath,c.outDir,c.pixelSize,c.zStep,c.timeInterval,absPath(c.cellDir));
end
c.referenceFramePath = tfm3dAbsPath(c.refPath); c.maskPath = absPath(c.maskPath);
pkg = MD.packages_{MD.getPackageIndex('TFM3DPackage')}; use = {{'referenceFramePath'},{'zUp','psfSigma'},{},{'YoungModulus','PoissonRatio','gelThickness','method','maskPath'},{},{}};
for i=1:numel(use)
    if isempty(use{i}), continue; end
    p = pkg.processes_{i}.funParams_; n = p; for k=1:numel(use{i}), n.(use{i}{k}) = c.(use{i}{k}); end
    if ~isequal(n,p), pkg.processes_{i}.setPara(n); end
end
MD.save();
end
function f = absPath(f), if ~isempty(f), f = tfm3dAbsPath(f); end, end
