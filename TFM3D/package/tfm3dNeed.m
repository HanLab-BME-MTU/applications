function [s,proc] = tfm3dNeed(MD,className)
%TFM3DNEED  Load the result file of a previous step, or stop with a clear message.
i = MD.getProcessIndex(className,1,0); ok = ~isempty(i);
if ok, proc = MD.processes_{i}; ok = proc.checkChannelOutput(); end
if ~ok, error('tfm3d:missingStep','Please run "%s" first.',className); end
s = load(proc.outFilePaths_{1});
end
