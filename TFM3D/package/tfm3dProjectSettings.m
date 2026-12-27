function [c,locked] = tfm3dProjectSettings(MD)
%TFM3DPROJECTSETTINGS  Entries of TFM3DGUI from a MovieData.
% Works for every MovieData, with or without TFM3DPackage. Entries that the movie does
% not have yet are left out. locked: properties that are already set in the movie; they
% are write-once in MovieData and Channel, so the window shows them but does not edit them.
c = struct('outDir',MD.outputDirectory_); locked = {}; b = 1; k = 0;
q = {'pixelSize','pixelSize_';'zStep','pixelSizeZ_';'timeInterval','timeInterval_';'numAperture','numAperture_';'camBitdepth','camBitdepth_'};
for i=1:size(q,1), v = MD.(q{i,2}); if ~isempty(v), c.(q{i,1}) = v; locked{end+1} = q{i,1}; end, end %#ok<AGROW>
i = MD.getPackageIndex('TFM3DPackage',1,false); use = {{},{'zUp','psfSigma'},{},{'YoungModulus','PoissonRatio','gelThickness','method','maskPath'}};
if ~isempty(i)
    p = MD.packages_{i}.processes_;
    if numel(p)>0 && ~isempty(p{1}), b = p{1}.funParams_.ChannelIndex(1); c.refPath = p{1}.funParams_.referenceFramePath; end
    if numel(p)>5 && ~isempty(p{6}), k = p{6}.funParams_.cellChannel; end
    for j=1:min(4,numel(p)), if isempty(p{j}), continue; end, for f=use{j}, c.(f{1}) = p{j}.funParams_.(f{1}); end, end
elseif numel(MD.channels_)>1                  % first guess, the user can change both
    k = 2; for j=numel(MD.channels_):-1:1, if ~isempty(regexpi([MD.channels_(j).name_ ' ' MD.channels_(j).fluorophore_],'bead','once')), b = j; end, end
    if b==k, k = 1; end
end
c.beadDir = tfm3dChannelLabel(MD,b); c.cellDir = tfm3dChannelLabel(MD,k);
h = MD.channels_(b); if ~isempty(h.emissionWavelength_), c.emissionWavelength = h.emissionWavelength_; locked{end+1} = 'emissionWavelength'; end
end
