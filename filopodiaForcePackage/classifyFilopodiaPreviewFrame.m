function filo = classifyFilopodiaPreviewFrame(tipXY, seg, p)
%CLASSIFYFILOPODIAPREVIEWFRAME  Single-frame shaft tracing for the P4 settings
%preview. Calls the SAME traceFilopodiaShafts as the P4 worker (Pass B), so
%the preview matches the batch result for per-frame geometry. (Track-level
%steps, e.g. temporal angle regularization and merging of tips across time,
%only exist in the batch run; same-frame merging is shown here.)
%
%   filo = classifyFilopodiaPreviewFrame(tipXY, seg, p)
% seg : struct with bodyMask and (optional) theta, res, shaftMask
% Returns struct array: tipPos, basePos, path, L, mode, accepted, mergedInto
% Sangyoon J. Han / 2026
filo = struct('tipPos',{},'basePos',{},'path',{},'L',{},'mode',{},'accepted',{},'mergedInto',{},'support',{});
minSup = 0.5; if isfield(p,'MinShaftSupport') && ~isempty(p.MinShaftSupport), minSup = p.MinShaftSupport; end
if isempty(tipXY) || isempty(seg) || ~isfield(seg,'bodyMask') || isempty(seg.bodyMask), return; end
th = []; rs = []; sh = [];
if isfield(seg,'theta'), th = seg.theta; end
if isfield(seg,'res'),   rs = seg.res;   end
if isfield(seg,'shaftMask'), sh = seg.shaftMask; end
o = traceFilopodiaShafts(tipXY, seg.bodyMask, th, rs, sh, p);
for i = 1:numel(o)
    filo(i).tipPos = o(i).tipPos; filo(i).basePos = o(i).basePos;
    filo(i).path = o(i).path; filo(i).L = o(i).L; filo(i).mode = o(i).mode;
    filo(i).accepted = o(i).ok && ~(o(i).support < minSup);   % NaN support passes
    filo(i).mergedInto = o(i).mergedInto; filo(i).support = o(i).support;
end
end
