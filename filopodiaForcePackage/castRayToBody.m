function [base, L] = castRayToBody(x0, y0, ang, bodyMask, maxLen)
%CASTRAYTOBODY  First body pixel hit by a ray from (x0,y0) at angle ang.
%Returns base = [x y] and L (px), or [] / NaN if no hit within maxLen or the
%ray leaves the image first.
% Sangyoon J. Han / 2026
[H,W] = size(bodyMask);
base = []; L = NaN;
for s = 1:1.5:maxLen
    x = x0 + s*cos(ang); y = y0 + s*sin(ang);
    ix = round(x); iy = round(y);
    if ix<1 || ix>W || iy<1 || iy>H, return; end
    if bodyMask(iy,ix), base = [x y]; L = s; return; end
end
end
