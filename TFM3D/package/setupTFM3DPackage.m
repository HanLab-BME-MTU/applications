function MD = setupTFM3DPackage(beadDir,refPath,outDir,pixelSize,zStep,timeInterval,cellDir)
%SETUPTFM3DPACKAGE  Create a MovieData with a ready-to-run TFM3DPackage.
%
% MD = setupTFM3DPackage(beadDir,refPath,outDir,pixelSize,zStep,timeInterval,cellDir)
%   beadDir  folder with one multi-page TIFF per time point (at least 2 files)
%   refPath  multi-page TIFF of the relaxed gel;  pixelSize, zStep in nm
%   timeInterval in s;  cellDir optional second channel for the viewer
% Then:  MD.packages_{1}.GUI(MD)   or   runTFM3DPackage(MD)
% For a movie that already exists use TFM3DGUI(MD) or tfm3dAddPackage.
if nargin<6||isempty(timeInterval), timeInterval = 1; end
if ~exist(outDir,'dir'), mkdir(outDir); end
c = Channel(beadDir); if nargin>6 && ~isempty(cellDir), c(2) = Channel(cellDir); end
MD = MovieData(c,outDir); MD.setPath(outDir); MD.setFilename('movieData.mat');
MD.pixelSize_ = pixelSize; MD.pixelSizeZ_ = zStep; MD.timeInterval_ = timeInterval; MD.sanityCheck();
tfm3dAddPackage(MD,refPath,1,2*(numel(c)>1)); MD.save();
end
