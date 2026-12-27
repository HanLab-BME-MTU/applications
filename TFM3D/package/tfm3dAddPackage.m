function pkg = tfm3dAddPackage(MD,refPath,beadChannel,cellChannel)
%TFM3DADDPACKAGE  Give any MovieData a TFM3DPackage with all of its steps.
% Existing packages, steps and results of the movie are kept; only missing steps are added.
%   refPath      multi-page TIFF of the relaxed gel ('' = leave as it is)
%   beadChannel  index in MD.channels_;  cellChannel  index or 0 (viewer only)
i = MD.getPackageIndex('TFM3DPackage',1,false);
if isempty(i), MD.addPackage(TFM3DPackage(MD)); i = numel(MD.packages_); end
pkg = MD.packages_{i}; k = pkg.getDefaultProcessConstructors();
for i=1:numel(k)
    if numel(pkg.processes_)>=i && ~isempty(pkg.processes_{i}), continue; end
    pr = k{i}(MD,MD.outputDirectory_); MD.addProcess(pr); pkg.setProcess(i,pr);
end
q = pkg.processes_{1}.funParams_; q.ChannelIndex = beadChannel;
if ~isempty(refPath), q.referenceFramePath = tfm3dAbsPath(refPath); end
if ~isequal(q,pkg.processes_{1}.funParams_), pkg.processes_{1}.setPara(q); end
q = pkg.processes_{6}.funParams_; q.cellChannel = cellChannel;
if ~isequal(q,pkg.processes_{6}.funParams_), pkg.processes_{6}.setPara(q); end
end
