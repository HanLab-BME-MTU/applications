function M = tfm3dForwardMap(pos,depth,nodes,a,p)
%TFM3DFORWARDMAP  Matrix from nodal tractions (Pa) to bead displacements (um).
% Basis = bilinear "tent" of half width a on every node, as FastBEM. The response
% of one tent is tabulated once per depth (this is the basisClassTbl of the 2D
% package) and interpolated at every bead-node offset. Works at the true depth of
% each bead and for a finite gel. M is [ux;uy;uz] x [tx ty tz].
E=p.YoungModulus; nu=p.PoissonRatio; h=p.gelThickness; m=8; s=a/m;
ex=bsxfun(@minus,pos(:,1),nodes(:,1)'); ey=bsxfun(@minus,pos(:,2),nodes(:,2)');
R=ceil(max([abs(ex(:));abs(ey(:))])/s)+2; v=(-R-m:R+m)*s; [X,Y]=meshgrid(v,v);
tent=1-abs(-m:m)/m; nb=size(pos,1); nn=size(nodes,1);
dmin=0.05; depth=max(depth,dmin); nd=max(1,min(7,1+ceil((max(depth)-min(depth))/0.4)));
dv=linspace(min(depth),max(depth),nd); if nd==1, dv=mean(depth); end
f={'xx','xy','xz';'yx','yy','yz';'zx','zy','zz'}; M=zeros(3*nb,3*nn);
c=(-R:R)*s; ix=(ex-c(1))/s; iy=(ey-c(1))/s; i0=min(floor(ix),2*R-1); j0=min(floor(iy),2*R-1);
fx=ix-i0; fy=iy-j0; id=j0+1+i0*(2*R+1); st=2*R+1;
for q=1:nd
    if nd==1, wd=ones(nb,1); else, wd=max(0,1-abs(depth(:)-dv(q))/(dv(2)-dv(1))); end
    if ~any(wd), continue; end
    G=tfm3dPointLoad(X,Y,dv(q),E,nu,h);
    if dv(q)<s                      % very shallow: average the kernel over the central cells
        n=8; o=((1:n)-(n+1)/2)/n*s; [ox,oy]=meshgrid(o,o); C=R+m+1;
        for yy=-2:2, for xx=-2:2 %#ok<ALIGN>
            K=tfm3dPointLoad(ox+xx*s,oy+yy*s,dv(q),E,nu,h);
            for e=1:9, G.(f{e})(C+yy,C+xx)=mean(K.(f{e})(:)); end
        end, end
    end
    for i=1:3, for j=1:3 %#ok<ALIGN>
        T=conv2(tent,tent,G.(f{i,j}),'valid')*s^2;
        V=(1-fx).*(1-fy).*T(id)+(1-fx).*fy.*T(id+1)+fx.*(1-fy).*T(id+st)+fx.*fy.*T(id+st+1);
        M((i-1)*nb+(1:nb),(j-1)*nn+(1:nn))=M((i-1)*nb+(1:nb),(j-1)*nn+(1:nn))+bsxfun(@times,V,wd);
    end, end
end
end
