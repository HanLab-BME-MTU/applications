function s = pathRidgeSupport(path, nearRidge)
%PATHRIDGESUPPORT  Fraction of a shaft path (sampled every 1 px of arc length)
%that lies on the steerable-ridge evidence mask nearRidge (P1 shaftMask
%dilated by a small tolerance). 1 = the whole shaft is visible as a ridge,
%0 = the path only crosses background. NaN if it cannot be evaluated.
%
%   s = pathRidgeSupport(path, nearRidge)    path: M x 2 [x y]
% Sangyoon J. Han / 2026
s = NaN;
if isempty(nearRidge) || size(path,1) < 2, return; end
path = double(path);
seg = hypot(diff(path(:,1)), diff(path(:,2)));
cum = [0; cumsum(seg(:))];
L = cum(end);
if L < 1, return; end
[cu,iu] = unique(cum);
if numel(cu) < 2, return; end
q = (0:1:L)';
x = interp1(cu, path(iu,1), q);
y = interp1(cu, path(iu,2), q);
[H,W] = size(nearRidge);
ix = min(max(round(x),1),W); iy = min(max(round(y),1),H);
s = mean(nearRidge(sub2ind([H W], iy(:), ix(:))));
end
