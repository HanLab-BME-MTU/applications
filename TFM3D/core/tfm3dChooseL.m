function [L,q] = tfm3dChooseL(method,Ls,rho,eta,lam,c2,yy,n)
%TFM3DCHOOSEL  Regularisation parameter from the L-curve or by Bayesian evidence.
%   lam,c2  squared singular values and squared data projections
%   yy,n    total squared data norm and number of data
% 'Lcurve': largest curvature of log(eta) against log(rho).
% 'Bayes' : Gaussian prior on traction and Gaussian noise, both of unknown size;
%           L=noise variance/traction variance maximises the marginal likelihood
%           (the idea of Bayesian L2 regularisation, Huang et al. 2019).
% 'CV'    : handled in tfm3dSolveFTTC; the Bayes value is only a placeholder here.
ev=zeros(size(Ls)); rest=max(0,yy-sum(c2));
for i=1:numel(Ls)
    g=1+lam/Ls(i); ev(i)=-0.5*(sum(log(g))+n*log(sum(c2./g)+rest));
end
ic=tfm3dLcorner(rho,eta); [~,ib]=max(ev); i=ic; if ~strcmpi(method,'Lcurve'), i=ib; end
L=Ls(i); q=struct('L',Ls,'rho',rho,'eta',eta,'evidence',ev,'corner',ic,'bayes',ib,'chosen',i);
if (i==1||i==numel(Ls)) && ~strcmpi(method,'CV'), warning('tfm3d:regParam','Regularisation parameter is at the end of the scanned range.'); end
end
