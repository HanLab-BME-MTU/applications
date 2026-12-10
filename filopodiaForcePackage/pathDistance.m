function [d, s] = pathDistance(pts, path)
%PATHDISTANCE  Distance from points to a polyline, and arc-length position of
%the closest point along it (s = 0 at path(1,:), the tip end).
%
%   [d, s] = pathDistance(pts, path)   pts: N x 2 [x y], path: M x 2 (M>=2)
% Sangyoon J. Han / 2026
N = size(pts,1);
if size(path,1) < 2 || N == 0
    d = inf(N,1); s = nan(N,1); return;
end
A  = path(1:end-1,:);
AB = diff(path,1,1);
len2 = max(sum(AB.^2,2),eps)';            % 1 x m
segL = sqrt(len2(:));                     % m x 1 (column: safe when m == 1)
dx = pts(:,1) - A(:,1)';  dy = pts(:,2) - A(:,2)';
t  = min(max((dx.*AB(:,1)' + dy.*AB(:,2)')./len2, 0), 1);
ex = dx - t.*AB(:,1)';    ey = dy - t.*AB(:,2)';
[d, k] = min(hypot(ex,ey), [], 2);
cum = [0; cumsum(segL)];                   % (m+1) x 1
s = cum(k) + t(sub2ind(size(t),(1:N)',k)).*segL(k);   % N x 1
end
