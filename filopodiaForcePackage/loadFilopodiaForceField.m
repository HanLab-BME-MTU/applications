function [ff, info] = loadFilopodiaForceField(movieData, p)
%LOADFILOPODIAFORCEFIELD  Traction field in the raw-image frame of the talin channel.
%
%   [ff, info] = loadFilopodiaForceField(movieData)
%   [ff, info] = loadFilopodiaForceField(movieData, p)   % p.ForceProcessName
%
% Filopodia, cell body and edge windows are all measured on the raw
% (not drift-corrected) talin images, whereas the TFMPackage computes traction
% on the SDC-registered bead images. Reading forceField(t).pos directly
% therefore samples traction T(t,:) pixels away from the structure (4-300 px
% in our movies). This loader returns the TFMPackage output
% 'forceFieldUnshifted': traction vectors at the deformed (current) bead
% positions, moved back to raw coordinates with each frame's SDC shift.
%
% Fallbacks (reported in info.source):
%   'forceFieldUnshifted'  normal case (SDC present)
%   'forceFieldShifted'    no SDC process: raw frame = SDC frame
%   'forceField'           forceFieldShifted missing (old output): reference
%                          configuration, SDC shift still applied
%   ''                     no traction available (ff = [])
%
% Sangyoon J. Han / 2027

if nargin < 2 || isempty(p), p = struct(); end
prcName = 'ForceFieldCalculationProcess';
if isfield(p,'ForceProcessName') && ~isempty(p.ForceProcessName), prcName = p.ForceProcessName; end
ff = []; info = struct('source','', 'shiftMedian_px',NaN, 'file','');

iPr = movieData.getProcessIndex(prcName, 1, 0);
if isempty(iPr)
    warning('loadFilopodiaForceField:noProcess', 'No %s found; traction will be NaN.', prcName);
    return;
end
fp = movieData.processes_{iPr};
fn = '';
try, fn = fp.outFilePaths_{1}; end %#ok<TRYNC>
if isempty(fn) || exist(fn,'file') ~= 2
    try, fn = fullfile(fp.funParams_.OutputDirectory,'forceField.mat'); end %#ok<TRYNC>
end
if isempty(fn) || exist(fn,'file') ~= 2
    warning('loadFilopodiaForceField:noFile', 'forceField.mat not found for %s; traction will be NaN.', prcName);
    return;
end
info.file = fn;
vars = who('-file', fn);
nF = movieData.nFrames_;

% SDC shift (nFrames x 2, [row col]); empty if no SDC process/output
T = [];
iPk = movieData.getPackageIndex('TFMPackage', 1, 0);
if ~isempty(iPk)
    sdc = movieData.packages_{iPk}.processes_{1};
    if ~isempty(sdc)
        try
            iB = sdc.funParams_.iBeadChannel;
            s = load(sdc.outFilePaths_{3,iB}, 'T'); T = s.T;
        catch ME
            warning('loadFilopodiaForceField:noT', 'SDC present but T not readable (%s).', ME.message);
        end
    end
end

if ismember('forceFieldShifted', vars)
    if ~isempty(T)
        ff = fp.loadChannelOutput(1:nF, 'output', 'forceFieldUnshifted');
        info.source = 'forceFieldUnshifted';
    else
        ff = fp.loadChannelOutput(1:nF, 'output', 'forceFieldShifted');
        info.source = 'forceFieldShifted';
    end
elseif ismember('forceField', vars)
    S = load(fn, 'forceField'); ff = S.forceField;
    if ~isempty(T)
        for t = 1:min(nF, numel(ff))
            if ~isempty(ff(t).pos), ff(t).pos = ff(t).pos - fliplr(T(t,:)); end
        end
    end
    info.source = 'forceField';
    warning('loadFilopodiaForceField:noShifted', ...
        'forceFieldShifted missing in %s; using reference-configuration positions.', fn);
end
if ~isempty(T), info.shiftMedian_px = median(hypot(T(:,1), T(:,2))); end
end
