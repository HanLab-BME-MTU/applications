function [iC, kappa] = tfmLcorner(res2, sol2)
%TFMLCORNER  Index of the L-curve corner: maximum curvature of
%(log ||Gt-u||, log ||t||) as a function of log lambda (lambdas ascending).
x = 0.5*log(res2(:)); y = 0.5*log(sol2(:)); n = numel(x);
t = (1:n)'; 
xs = smoothdata(x,'gaussian',5); ys = smoothdata(y,'gaussian',5);
dx = gradient(xs, t); dy = gradient(ys, t); ddx = gradient(dx, t); ddy = gradient(dy, t);
kappa = (dx.*ddy - ddx.*dy)./(dx.^2 + dy.^2).^1.5;
kappa([1:2, n-1:n]) = -inf;
[~, iC] = max(kappa);
end
