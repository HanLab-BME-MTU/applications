function [proc,p,pkg] = tfm3dStep(MD,className,paramsIn)
%TFM3DSTEP  Shared start of every TFM3D wrapper: process, parameters, folder.
i = MD.getProcessIndex(className,1,0);
if isempty(i)
    MD.addProcess(feval(className,MD,MD.outputDirectory_)); i = numel(MD.processes_);
end
proc = MD.processes_{i}; p = proc.funParams_;
if nargin>2 && ~isempty(paramsIn)
    f = fieldnames(paramsIn); for k=1:numel(f), p.(f{k}) = paramsIn.(f{k}); end
    proc.setPara(p);
end
if ~exist(p.OutputDirectory,'dir'), mkdir(p.OutputDirectory); end
pkg = [];
j = MD.getPackageIndex('TFM3DPackage',1,false); if ~isempty(j), pkg = MD.packages_{j}; end
end
