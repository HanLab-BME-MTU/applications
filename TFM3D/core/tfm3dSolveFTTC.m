function r = tfm3dSolveFTTC(pos,vec,depth,p,lim)
%TFM3DSOLVEFTTC  Traction by regularised Fourier inversion (3 components).
% pos,vec [x y z] um; depth = mean bead depth below the surface (um).
g=tfm3dGridField(pos,vec,p.gridSpacing,lim);
[ny,nx,~]=size(g.u);
% zero padding with a short taper avoids wrap-around of the long-range field
py=2*ceil(ny/4); px=2*ceil(nx/4);
w=taper(ny)*taper(nx)'; full=zeros(ny+2*py,nx+2*px,3); ins=@(u) embed(full,u,w,py,px); U=ins(g.u);
S=tfm3dFourierSolver(size(U,1),size(U,2),g.dx,p.YoungModulus,p.PoissonRatio,p.gelThickness,depth);
cut=@(A) A(py+(1:ny),px+(1:nx),:);
r.lcurve=[]; L=p.regParam;
if ~strcmpi(p.regMethod,'fixed')
    Ls=10.^(-4:0.125:1.5); rho=zeros(size(Ls)); eta=rho;
    [lam,c2]=tfm3dFourierModes(S,U,p.zWeight,p.components);
    n=numel(lam);
    for i=1:numel(Ls)
        q=lam+Ls(i); rho(i)=sqrt(sum(c2.*(Ls(i)./q).^2)); eta(i)=sqrt(sum(c2.*lam./q.^2));
    end
    [L,r.lcurve]=tfm3dChooseL(p.regMethod,Ls,rho,eta,lam,c2,sum(c2),n);
    if strcmpi(p.regMethod,'CV')
        % 5-fold cross-validation on beads: hide 1/5 of them, reconstruct from the rest,
        % predict the hidden displacement. Unlike the L-curve this also sees the error of
        % interpolating between beads. One-standard-error rule: smoothest acceptable L.
        Lc=10.^(-4:0.25:1.5); K=5; nb=size(pos,1); fold=1+mod((1:nb)',K);
        E=zeros(K,numel(Lc)); W=[1 1 p.zWeight]; if strcmpi(p.components,'xy'), W(3)=0; end
        for k=1:K
            h=fold==k & pos(:,1)>g.x(1)+0.1*(g.x(end)-g.x(1)) & pos(:,1)<g.x(end)-0.1*(g.x(end)-g.x(1)) ...
                      & pos(:,2)>g.y(1)+0.1*(g.y(end)-g.y(1)) & pos(:,2)<g.y(end)-0.1*(g.y(end)-g.y(1));
            gk=tfm3dGridField(pos(fold~=k,:),vec(fold~=k,:),g.dx,lim); Uk=ins(gk.u);
            for i=1:numel(Lc)
                v=cut(tfm3dFourierApply(S,tfm3dFourierInvert(S,Uk,Lc(i),p.zWeight,p.components)));
                for a=1:3
                    d=interp2(g.x,g.y,v(:,:,a),pos(h,1),pos(h,2),'cubic')-vec(h,a); d=d-median(d);
                    E(k,i)=E(k,i)+W(a)^2*mean(d.^2);
                end
            end
        end
        m=mean(E,1); se=std(E,0,1)/sqrt(K); [~,j]=min(m); i=find(m<=m(j)+se(j),1,'last');
        L=Lc(i); r.lcurve.cv=struct('L',Lc,'err',m,'se',se,'min',j,'chosen',i,'folds',E);
    end
end
t=tfm3dFourierInvert(S,U,L,p.zWeight,p.components); S0=tfm3dFourierSolver(size(U,1),size(U,2),g.dx,p.YoungModulus,p.PoissonRatio,p.gelThickness,0);
r.x=g.x; r.y=g.y; r.dx=g.dx; r.u=g.u; r.t=cut(t); r.uSurf=cut(tfm3dFourierApply(S0,t)); r.L=L;
end
function w=taper(n)
m=max(2,round(0.06*n)); w=ones(n,1); e=0.5*(1-cos(pi*((1:m)'-0.5)/m)); w(1:m)=e; w(end-m+1:end)=flipud(e);
end
function U=embed(U,u,w,py,px)
for a=1:3, U(py+(1:size(w,1)),px+(1:size(w,2)),a)=u(:,:,a).*w; end
end
