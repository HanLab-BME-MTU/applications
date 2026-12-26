function [i,kappa] = tfm3dLcorner(rho,eta)
%TFM3DLCORNER  Corner of the L-curve = largest curvature in log-log space.
% rho: residual norm, eta: solution norm, ordered by increasing parameter.
x=log(rho(:)); y=log(eta(:)); n=numel(x); t=(1:n)'; T=linspace(1,n,8*n)';
x=interp1(t,smooth121(x),T,'spline'); y=interp1(t,smooth121(y),T,'spline');
d=@(v) gradient(v); x1=d(x); y1=d(y); x2=d(x1); y2=d(y1);
k=(x1.*y2-y1.*x2)./(x1.^2+y1.^2+1e-12).^1.5;
% ignore the flat ends, where numerical noise dominates
span=(x-min(x))/(max(x)-min(x)+eps); k(span<0.02|span>0.98)=-inf; k([1:8 end-7:end])=-inf;
[~,j]=max(k); i=max(1,min(n,round(T(j)))); kappa=interp1(T,k,t);
end
function y=smooth121(x), y=x; y(2:end-1)=(x(1:end-2)+2*x(2:end-1)+x(3:end))/4; end
