function MD = setupTFM3DPackage(beadDir,refPath,outDir,pixelSize,zStep,timeInterval,cellDir)
%SETUPTFM3DPACKAGE  Create a MovieData with a ready-to-run TFM3DPackage.
%
% MD = setupTFM3DPackage(beadDir,refPath,outDir,pixelSize,zStep,timeInterval,cellDir)
%   beadDir  folder with one multi-page TIFF per time point (at least 2 files)
%   refPath  multi-page TIFF of the relaxed gel;  pixelSize, zStep in nm
%   timeInterval in s;  cellDir optional second channel for the viewer
% Then:  MD.packages_{1}.GUI(MD)   or   runTFM3DPackage(MD)
if nargin<6||isempty(timeInterval), timeInterval = 1; end
if ~exist(outDir,'dir'), mkdir(outDir); end
c = Channel(beadDir); if nargin>6 && ~isempty(cellDir), c(2) = Channel(cellDir); end
MD = MovieData(c,outDir); MD.setPath(outDir); MD.setFilename('movieData.mat');
MD.pixelSize_ = pixelSize; MD.pixelSizeZ_ = zStep; MD.timeInterval_ = timeInterval; MD.sanityCheck();
MD.addPackage(TFM3DPackage(MD)); pkg = MD.packages_{end}; k = pkg.getDefaultProcessConstructors();
for i=1:numel(k), pr = k{i}(MD,MD.outputDirectory_); MD.addProcess(pr); pkg.setProcess(i,pr); end
q = pkg.processes_{1}.funParams_; q.referenceFramePath = tfm3dAbsPath(refPath); pkg.processes_{1}.setPara(q);
if numel(c)>1, q = pkg.processes_{6}.funParams_; q.cellChannel = 2; pkg.processes_{6}.setPara(q); end
MD.save();
end
