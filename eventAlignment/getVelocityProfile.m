function vProfile = getVelocityProfile(sv, tThreshold, maxvThreshold, minvThreshold)
%GETVELOCITYPROFILE Local velocity maxima ("steps") within one protrusion or
% retraction phase. Called by detectProtrusionEvents.m.
%
% RECONSTRUCTED 2026-12-26: the original file was missing from the
% repository. This version only returns the fields detectProtrusionEvents and
% getProtrusionEvents read (maxVelocity/-Time, minVelocity/-Time,
% nMaxVelocity). Protrusion and retraction onsets do not depend on it; only the
% step counts (nStep, nRetractStep) and poseVelocity do.
%
%   sv             smoothed velocity of the phase (positive = in the phase direction)
%   tThreshold     minimum distance between maxima (frames)
%   maxvThreshold  minimum height of a maximum
%   minvThreshold  maximum height of a minimum between maxima (Inf = any)

if nargin < 2 || isempty(tThreshold), tThreshold = 5; end
if nargin < 3 || isempty(maxvThreshold), maxvThreshold = 0; end
if nargin < 4 || isempty(minvThreshold), minvThreshold = Inf; end
sv = sv(:)';
n = numel(sv);
maxV = []; maxT = [];
if n >= 3
    [maxV, maxT] = findpeaks(sv, 'MinPeakDistance', max(1, floor(tThreshold)), ...
        'MinPeakHeight', maxvThreshold);
end
if isempty(maxT) && n > 0
    [maxV, maxT] = max(sv);
end
minV = []; minT = [];
for k = 1:numel(maxT)-1
    [m, i] = min(sv(maxT(k):maxT(k+1)));
    if m <= minvThreshold
        minV(end+1) = m; minT(end+1) = maxT(k) + i - 1; %#ok<AGROW>
    end
end
vProfile.maxVelocity = maxV;
vProfile.maxVelocityTime = maxT;
vProfile.minVelocity = minV;
vProfile.minVelocityTime = minT;
vProfile.nMaxVelocity = numel(maxT);
end
