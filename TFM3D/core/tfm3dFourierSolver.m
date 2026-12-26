function S = tfm3dFourierSolver(ny,nx,dx,E,nu,h,d)
%TFM3DFOURIERSOLVER  Precompute the per-wavevector elastic response on a grid.
% S is used by tfm3dFourierApply (forward) and tfm3dFourierInvert (inverse).
% Arrays are (y,x); dx is the grid spacing in um; ny and nx must be even.
assert(mod(nx,2)==0 && mod(ny,2)==0,'tfm3d:grid','Grid size must be even.');
kx=2*pi/(nx*dx)*[0:nx/2-1 -nx/2:-1]; ky=2*pi/(ny*dx)*[0:ny/2-1 -ny/2:-1];
[KX,KY]=meshgrid(kx,ky); K=sqrt(KX.^2+KY.^2); K(1,1)=1;
[ku,~,j]=unique(round(K(:)*1e9)/1e9);
[a,b,c,e,s]=tfm3dLayerModes(ku,E,nu,h,d);
g=@(v) reshape(v(j),ny,nx);
S.M11=g(a); S.M12=g(b); S.M21=g(c); S.M22=g(e); S.St=g(s);
S.cx=KX./K; S.cy=KY./K; S.cx(1,1)=1; S.cy(1,1)=0; S.K=K;
% Nyquist lines: odd (imaginary) coupling and xy coupling have no real counterpart
odd=true(ny,nx); odd(ny/2+1,:)=false; odd(:,nx/2+1)=false;
S.M12=S.M12.*odd; S.M21=S.M21.*odd; S.odd=odd;
% k=0: uniform load. Not recoverable on a half-space (rigid shift), so set to 0.
S.M12(1,1)=0; S.M21(1,1)=0;
mu=E/(2*(1+nu));
if isinf(h), S.M11(1,1)=0; S.St(1,1)=0; S.M22(1,1)=0;
else
    S.M11(1,1)=(h-d)/mu; S.St(1,1)=(h-d)/mu;
    S.M22(1,1)=(h-d)*(1-2*nu)/(2*mu*(1-nu));
end
S.E=E; S.nu=nu; S.h=h; S.d=d; S.dx=dx;
end
