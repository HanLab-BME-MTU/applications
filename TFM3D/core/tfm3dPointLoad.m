function G = tfm3dPointLoad(x,y,d,E,nu,h)
%TFM3DPOINTLOAD  Point-load Green's function for a half-space or a finite layer.
% Same output as tfm3dBoussinesq. For finite h the (smooth) difference
% "layer minus half-space" is added through a Hankel transform. d is a scalar.
G=tfm3dBoussinesq(x,y,d,E,nu);
if isinf(h), return; end
r=sqrt(x.^2+y.^2); rmax=max(r(:))+1e-6;
kmax=25/(h-d/2); nk=max(600,ceil(4*kmax*rmax/pi)); dk=kmax/nk; k=((1:nk)'-0.5)*dk;
[a11,a12,a21,a22,as]=tfm3dLayerModes(k,E,nu,h,d);
[b11,b12,b21,b22,bs]=tfm3dLayerModes(k,E,nu,Inf,d);
B=a11-b11; A=as-bs; C=a12-b12; F=a21-b21; D=a22-b22;
rt=linspace(0,rmax,400); w=k*dk/(2*pi);
J0=besselj(0,k*rt); J1=besselj(1,k*rt); J2=besselj(2,k*rt);
iso=(w.*(A+B)/2)'*J0; ani=(w.*(B-A)/2)'*J2; xz=(w.*C)'*J1; zx=(w.*F)'*J1; zz=(w.*D)'*J0;
f=@(v) reshape(interp1(rt,v,r(:),'linear'),size(r));
rs=max(r,1e-12); cx=x./rs; cy=y./rs; I=f(iso); N=f(ani); XZ=f(xz); ZX=f(zx);
G.xx=G.xx+I-N.*(cx.^2-cy.^2);  G.yy=G.yy+I+N.*(cx.^2-cy.^2);
G.xy=G.xy-2*N.*cx.*cy;         G.yx=G.xy;
G.xz=G.xz-XZ.*cx;  G.yz=G.yz-XZ.*cy;  G.zx=G.zx+ZX.*cx;  G.zy=G.zy+ZX.*cy;
G.zz=G.zz+f(zz);
end
