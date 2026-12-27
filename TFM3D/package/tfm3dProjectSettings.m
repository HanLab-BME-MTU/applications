function c = tfm3dProjectSettings(MD)
%TFM3DPROJECTSETTINGS  Entries of TFM3DGUI from an existing MovieData.
i = MD.getPackageIndex('TFM3DPackage',1,false);
if isempty(i) || any(cellfun(@isempty,MD.packages_{i}.processes_([1 2 4])))
    error('tfm3d:project','This movie has no complete TFM3DPackage. Start a new project with its images instead.');
end
p = MD.packages_{i}.processes_; a = p{1}.funParams_; b = p{2}.funParams_; f = p{4}.funParams_;
c = struct('beadDir',MD.channels_(a.ChannelIndex(1)).channelPath_,'refPath',a.referenceFramePath,'cellDir','','outDir',MD.outputDirectory_, ...
    'pixelSize',MD.pixelSize_,'zStep',MD.pixelSizeZ_,'timeInterval',MD.timeInterval_,'psfSigma',b.psfSigma,'zUp',b.zUp, ...
    'YoungModulus',f.YoungModulus,'PoissonRatio',f.PoissonRatio,'gelThickness',f.gelThickness,'method',f.method,'maskPath',f.maskPath);
if numel(p)>5 && ~isempty(p{6}) && p{6}.funParams_.cellChannel>0, c.cellDir = MD.channels_(p{6}.funParams_.cellChannel).channelPath_; end
end
