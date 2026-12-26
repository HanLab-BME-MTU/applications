function p = tfm3dParams(MD)
%TFM3DPARAMS  Collect the settings of all TFM3D steps into one core struct.
p = tfm3dDefaultParams(); names = TFM3DPackage.getProcessClassNames();
for k=1:numel(names)
    i = MD.getProcessIndex(names{k},1,0); if isempty(i), continue; end
    q = MD.processes_{i}.funParams_; f = fieldnames(q);
    for j=1:numel(f), if isfield(p,f{j}), p.(f{j}) = q.(f{j}); end, end
end
p.pixelSize = MD.pixelSize_/1000; p.zStep = MD.pixelSizeZ_/1000;   % nm -> um
end
