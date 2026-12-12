function [bodyMask, res, theta] = loadFilopodiaRidge(segDir, t, halfWin)
%LOADFILOPODIARIDGE  P1 body mask and steerable ridge maps of frame t, with the
%ridge maps averaged over neighbouring frames.
%
%   [bodyMask, res, theta] = loadFilopodiaRidge(segDir, t, halfWin)
%
% segDir  : P1 output directory (filoSeg_frame_%04d.mat)
% halfWin : frames on each side to average (0 = frame t only)
%
% The average is COHERENT: the ridge response is treated as an orientation
% tensor (res*cos(2*theta), res*sin(2*theta)) and the tensor is averaged over
% frames t-halfWin..t+halfWin (those that exist). A filopodium that stays in
% place for a few frames keeps its orientation, so its response adds up;
% noise has a different orientation in every frame, so it cancels. res and
% theta are then recomputed from the averaged tensor. This raises the
% signal-to-noise ratio of faint filopodia and makes detection far more
% stable from frame to frame. The body mask is that of frame t alone.
% Returns empty outputs if frame t has no P1 output.
% Sangyoon J. Han / 2026

if nargin < 3 || isempty(halfWin), halfWin = 0; end
bodyMask = []; res = []; theta = [];
S = loadOne(segDir, t);
if isempty(S), return; end
bodyMask = S.bodyMask; res = S.res; theta = S.theta;
if halfWin <= 0 || isempty(res) || isempty(theta), return; end

R0 = max(double(res),0); T0 = double(theta); T0(~isfinite(T0)) = 0;
A = R0.*cos(2*T0); B = R0.*sin(2*T0); n = 1;
for k = t-halfWin:t+halfWin
    if k == t || k < 1, continue; end
    Sk = loadOne(segDir, k);
    if isempty(Sk) || isempty(Sk.res) || isempty(Sk.theta) || ~isequal(size(Sk.res), size(res)), continue; end
    Rk = max(double(Sk.res),0); Tk = double(Sk.theta); Tk(~isfinite(Tk)) = 0;
    A = A + Rk.*cos(2*Tk); B = B + Rk.*sin(2*Tk); n = n + 1;
end
A = A/n; B = B/n;
res = hypot(A, B);
theta = 0.5*atan2(B, A);
end

function S = loadOne(segDir, k)
S = [];
fn = fullfile(segDir, sprintf('filoSeg_frame_%04d.mat', k));
if exist(fn,'file') ~= 2, return; end
v = who('-file', fn);
if ~ismember('bodyMask', v), return; end
S = struct('bodyMask',[],'res',[],'theta',[]);
L = load(fn, v{ismember(v, {'bodyMask','res','theta'})});
for nm = fieldnames(L)', S.(nm{1}) = L.(nm{1}); end
end
