% Physics checks: independent real-space vs Fourier solutions, limits, reciprocity.
tfm3dT = @(c,m) assert(c,['FAILED: ' m]);
E=5000;
for nu=[0.3 0.45 0.5]
  for d=[0.5 2]
    for h=[Inf 15]
      % balanced smooth load (three Gaussian blobs) on a big grid, compare to quadrature
      n=384; dx=0.4; [X,Y]=meshgrid(((0:n-1)-n/2)*dx);
      gs=@(x0,y0,s) exp(-((X-x0).^2+(Y-y0).^2)/(2*s^2));
      dip=gs(3,0,1)-gs(-3,1,1);
      t=cat(3,300*dip,200*(gs(0,3,1)-gs(1,-3,1)),250*(gs(2,2,1)-gs(-2,-2,1)));
      u=tfm3dFourierApply(tfm3dFourierSolver(n,n,dx,E,nu,h,d),t);
      c=[n/2+1+5,n/2+1+8; n/2+1-6,n/2+1; n/2+1,n/2+1-9; n/2+1+2,n/2+1+2];
      for i=1:4
        ex=X(c(i,1),c(i,2))-X; ey=Y(c(i,1),c(i,2))-Y;
        G=tfm3dPointLoad(ex,ey,d,E,nu,h); A=dx^2;
        ur=[sum(sum(G.xx.*t(:,:,1)+G.xy.*t(:,:,2)+G.xz.*t(:,:,3))), ...
            sum(sum(G.yx.*t(:,:,1)+G.yy.*t(:,:,2)+G.yz.*t(:,:,3))), ...
            sum(sum(G.zx.*t(:,:,1)+G.zy.*t(:,:,2)+G.zz.*t(:,:,3)))]*A;
        uf=squeeze(u(c(i,1),c(i,2),:))'; scale=max(abs(u(:)));
        tfm3dT(max(abs(ur-uf))<0.02*scale,sprintf('real vs Fourier nu=%g d=%g h=%g err=%g',nu,d,h,max(abs(ur-uf))/scale));
      end
    end
  end
end
% thick layer -> half-space
k=logspace(-1,1,20);
[a,b,c,e,s]=tfm3dLayerModes(k,E,0.45,500,1); [A,B,C,D,S]=tfm3dLayerModes(k,E,0.45,Inf,1);
tfm3dT(max(abs([a b c e s]-[A B C D S]))<1e-9*max(abs(A)),'thick limit');
% Betti reciprocity at the surface and no-slip on glass
[~,b,c]=tfm3dLayerModes(k,E,0.45,5,0); tfm3dT(max(abs(b-c))<1e-12,'reciprocity');
[a,b,c,e,s]=tfm3dLayerModes(k,E,0.45,5,5); tfm3dT(max(abs([a b c e s]))<1e-12,'glass no-slip');
% identical to the 2D package formula for in-plane terms at the surface
G=tfm3dBoussinesq(1.2,-0.7,0,E,0.5); r=hypot(1.2,.7); pf=1.5/(pi*E*r^3);
tfm3dT(abs(G.xx-pf*(0.5*r^2+0.5*1.2^2))<1e-12 && abs(G.xy-0.5*pf*1.2*-0.7)<1e-12,'2D package match');
% exact inverse without noise
S=tfm3dFourierSolver(64,64,0.5,E,0.45,Inf,0); tfm3dSeed(1); t=randn(64,64,3)*100;
for i=1:3, T=fft2(t(:,:,i)); T(1,1)=0; T(33,:)=0; T(:,33)=0; t(:,:,i)=real(ifft2(T)); end
ti=tfm3dFourierInvert(S,tfm3dFourierApply(S,t),1e-16); 
tfm3dT(max(abs(ti(:)-t(:)))<1e-3*max(abs(t(:))),'round trip');
disp('test_elasticity: all passed');
