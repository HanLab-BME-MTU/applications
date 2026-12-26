function g = tfm3dGridField(pos,vec,dx,lim)
%TFM3DGRIDFIELD  Scattered bead displacement -> regular grid (even size).
% g.x, g.y grid vectors (um), g.u (y,x,3), g.dx. lim=[xmin xmax ymin ymax] (um).
% Biharmonic spline (the 'v4' method of griddata), solved in overlapping tiles so
% that the cost grows linearly with the number of beads. It aliases much less than
% linear interpolation, which matters because the inversion amplifies aliasing.
if nargin<4||isempty(lim), lim=[min(pos(:,1)) max(pos(:,1)) min(pos(:,2)) max(pos(:,2))]; end
nx=2*floor((lim(2)-lim(1))/dx/2); ny=2*floor((lim(4)-lim(3))/dx/2);
g.x=mean(lim(1:2))+((1:nx)-(nx+1)/2)*dx; g.y=mean(lim(3:4))+((1:ny)-(ny+1)/2)*dx; g.dx=dx;
g.u=zeros(ny,nx,3); n=size(pos,1); a=sqrt((lim(2)-lim(1))*(lim(4)-lim(3))/n);
side=30*a; m=8*a;                                   % tile about 900 beads, margin 8 beads
tx=max(1,ceil((lim(2)-lim(1))/side)); ty=max(1,ceil((lim(4)-lim(3))/side));
cx=min(tx,1+floor((g.x-lim(1))/(lim(2)-lim(1))*tx)); cy=min(ty,1+floor((g.y-lim(3))/(lim(4)-lim(3))*ty));
for i=1:tx
    for j=1:ty
        ix=find(cx==i); iy=find(cy==j); if isempty(ix)||isempty(iy), continue; end
        w=m;
        while true
            k=pos(:,1)>=g.x(ix(1))-w & pos(:,1)<=g.x(ix(end))+w & pos(:,2)>=g.y(iy(1))-w & pos(:,2)<=g.y(iy(end))+w;
            if sum(k)>=min(n,50), break; end
            w=2*w;
        end
        [X,Y]=meshgrid(g.x(ix),g.y(iy)); g.u(iy,ix,:)=reshape(spline2(pos(k,1:2),vec(k,:),[X(:) Y(:)]),numel(iy),numel(ix),3);
    end
end
end
function v=spline2(p,f,q)
% thin-plate spline with a linear part; scaled coordinates for conditioning
c=mean(p,1); s=max(max(abs(bsxfun(@minus,p,c)))); p=bsxfun(@minus,p,c)/s; q=bsxfun(@minus,q,c)/s; n=size(p,1);
K=phi(p,p); P=[ones(n,1) p]; w=[K+1e-10*eye(n) P;P' zeros(3)]\[f;zeros(3,3)];
v=phi(q,p)*w(1:n,:)+[ones(size(q,1),1) q]*w(n+1:end,:);
end
function k=phi(a,b)
r2=bsxfun(@minus,a(:,1),b(:,1)').^2+bsxfun(@minus,a(:,2),b(:,2)').^2; k=0.5*r2.*log(max(r2,1e-300));
end
