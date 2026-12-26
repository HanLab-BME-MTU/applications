function q = tfm3dForceSummary(r,mask)
%TFM3DFORCESUMMARY  Forces and strain energy. mask: logical on the force grid.
% Forces in nN, energy in fJ. (1 Pa um^2 = 1 pN; 1 Pa um^3 = 1e-3 fJ)
if nargin<2||isempty(mask), mask=true(size(r.t,1),size(r.t,2)); end
A=r.dx^2; g=@(c) r.t(:,:,c).*mask; sh=sqrt(g(1).^2+g(2).^2); n=g(3);
q.shearForce=sum(sh(:))*A*1e-3;                 % sum of |t_xy|
q.upForce=sum(max(n(:),0))*A*1e-3;  q.downForce=sum(max(-n(:),0))*A*1e-3;
q.netForce=[sum(sum(g(1))) sum(sum(g(2))) sum(n(:))]*A*1e-3;   % ~0 for an isolated cell
q.strainEnergy=0.5*sum(sum(sum(r.t.*r.uSurf,3).*mask))*A*1e-3;
q.strainEnergyShear=0.5*sum(sum(sum(r.t(:,:,1:2).*r.uSurf(:,:,1:2),3).*mask))*A*1e-3;
q.maxShear=max(sh(:)); q.maxNormal=max(abs(n(:))); q.area=sum(mask(:))*A;
end
