function u = tfm3dForward(c,pos,E,nu,h,ds)
%TFM3DFORWARD  Displacement (um) at beads by real-space integration.
% Deliberately does NOT use the Fourier solver of the reconstruction, so that a
% good reconstruction is not an artefact of sharing one discretisation.
% pos = [x y depth] um. ds = integration step (um, default 0.2).
if nargin<6, ds=0.2; end
m=ceil(max(c.R)+2); [X,Y]=meshgrid(c.x0+(-m:ds:m),c.y0+(-m:ds:m));
T=c.eval(X,Y); T=reshape(T,[],3); k=any(T~=0,2); X=X(k); Y=Y(k); T=T(k,:)*ds^2;
u=zeros(size(pos,1),3);
[dv,~,g]=unique(round(max(pos(:,3),0.05)/0.05)*0.05);     % depth in 50 nm bins
if isinf(h), dv=max(pos(:,3),0.05); g=(1:size(pos,1))'; end
for q=1:numel(dv)
    id=find(g==q);
    ex=bsxfun(@minus,pos(id,1),X'); ey=bsxfun(@minus,pos(id,2),Y');
    G=tfm3dPointLoad(ex,ey,dv(q),E,nu,h);
    u(id,1)=G.xx*T(:,1)+G.xy*T(:,2)+G.xz*T(:,3);
    u(id,2)=G.yx*T(:,1)+G.yy*T(:,2)+G.yz*T(:,3);
    u(id,3)=G.zx*T(:,1)+G.zy*T(:,2)+G.zz*T(:,3);
end
end
