function G = tfm3dBoussinesq(x,y,d,E,nu)
%TFM3DBOUSSINESQ  Real-space Boussinesq-Cerruti solution for a point load.
%
% G = tfm3dBoussinesq(x,y,d,E,nu) returns a struct with fields xx,xy,xz,yx,...zz:
% G.ij is the displacement (um) along i at lateral offset (x,y) (um) and depth d
% (um, >=0) caused by a unit force along j acting on the surface at the origin
% (force unit Pa*um^2 = pN). z points UP out of the gel. nu may be 0.5.
% At d=0 it reduces, for i,j in x,y, to the 2D package's boussinesqGreens
% (which writes the same expression).
mu=E/(2*(1+nu)); a=1/(4*pi*mu); q=1-2*nu;
R=sqrt(x.^2+y.^2+d.^2); R3=R.^3; Rd=R+d;
t=1./R3-q./(R.*Rd.^2);
G.xx=a*(1./R+q./Rd+x.^2.*t);
G.yy=a*(1./R+q./Rd+y.^2.*t);
G.xy=a*(x.*y.*t);               G.yx=G.xy;
c=d./R3+q./(R.*Rd);
G.zx=-a*x.*c;                   G.zy=-a*y.*c;
c=d./R3-q./(R.*Rd);
G.xz=-a*x.*c;                   G.yz=-a*y.*c;
G.zz=a*(d.^2./R3+2*(1-nu)./R);
end
