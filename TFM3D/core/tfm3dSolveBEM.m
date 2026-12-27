function r = tfm3dSolveBEM(pos,vec,depth,p,lim)
%TFM3DSOLVEBEM  Traction by the boundary element method (3 components, L2 or L1).
% Fits the beads where they are (no interpolation, own depth of every bead).
% Same functionals as the 2D FastBEM: L2 ('QR') and L1 by iterative reweighting
% ('1NormReg'). A free rigid shift is fitted together with the traction.
a=p.gridSpacing; nx=2*floor((lim(2)-lim(1))/a/2); ny=2*floor((lim(4)-lim(3))/a/2);
x=mean(lim(1:2))+((1:nx)-(nx+1)/2)*a; y=mean(lim(3:4))+((1:ny)-(ny+1)/2)*a; [X,Y]=meshgrid(x,y);
use=true(ny,nx);
if ~isempty(p.forceMask)
    [my,mx]=find(p.forceMask); st=max(1,floor(numel(mx)/4000)); k=1:st:numel(mx);
    j=tfm3dNeighbors([mx(k) my(k)]*p.pixelSize,1,[X(:) Y(:)]); q=k(j)';
    use(:)=hypot(mx(q)*p.pixelSize-X(:),my(q)*p.pixelSize-Y(:))<=p.forceMaskMargin;
end
nodes=[X(use) Y(use)]; nn=size(nodes,1); nb=size(pos,1);
if nn*3>9000, warning('tfm3d:bem','BEM with %d nodes: large, consider FTTC or a forceMask.',nn); end
M=tfm3dForwardMap(pos,depth,nodes,a,p)*p.YoungModulus;            % traction in units of E
w=[ones(2*nb,1); p.zWeight*ones(nb,1)]; d=vec(:);
if strcmpi(p.components,'xy'), M=M(:,1:2*nn); w(2*nb+1:end)=0; end
B=[ones(nb,1) zeros(nb,2);zeros(nb,1) ones(nb,1) zeros(nb,1);zeros(nb,2) ones(nb,1)];
if any(w==0), B=B(:,1:2); end
A=bsxfun(@times,M,w); b=w.*d; Q=orth(bsxfun(@times,B,w)); A=A-Q*(Q'*A); b=b-Q*(Q'*b); % eliminate shift
H=A'*A; g=A'*b; I=speye(size(H,1)); l1=strcmpi(p.solMethodBEM,'1NormReg');
cell2=(lim(2)-lim(1))*(lim(4)-lim(3))/nb/a^2; H=H*cell2; g=g*cell2;  % L has the same meaning for every grid, and in FTTC
r.lcurve=[]; L=p.regParam;
if strcmpi(p.regMethod,'CV')
    if min(3*nn,3*nb)<=3000
        [L,r.lcurve]=bemCV(M,B,w,d,pos,lim,cell2);
    else  % too large: find L on a coarser grid, still with every bead at its own depth
        q=p; q.gridSpacing=a*sqrt(1.1*nn/1000); q=tfm3dSolveBEM(pos,vec,depth,q,lim); L=q.L; r.lcurve=q.lcurve;
    end
    p.regMethod='fixed';
end
if ~strcmpi(p.regMethod,'fixed')
    [V,D]=eig((H+H')/2); lam=max(diag(D),0); vg=V'*g; ok=lam>1e-12*max(lam); lam=lam(ok); vg=vg(ok);
    c2=vg.^2./lam; yy=(b'*b)*cell2;                       % data projections, in the scale of H
    Ls=10.^(-4:0.125:1.5); rho=zeros(size(Ls)); eta=rho;
    for i=1:numel(Ls)
        q=lam+Ls(i); eta(i)=sqrt(sum((vg./q).^2)); rho(i)=sqrt(max(0,yy-sum(c2))+sum(c2.*(Ls(i)./q).^2));
    end
    [L,r.lcurve]=tfm3dChooseL(p.regMethod,Ls,rho,eta,lam,c2,yy,sum(w>0)-size(Q,2));
end
t=(H+L*I)\g;
if l1
    % L1 weight that gives the same penalty as L2 at the scale of the L2 solution
    L1=L*norm(t)^2/max(norm(t,1),eps); tol=1e-3*max(abs(t));
    for it=1:40
        old=t; t=(H+spdiags(L1./max(abs(t),tol),0,numel(t),numel(t)))\g;
        if norm(t-old)<1e-3*(1e-12+norm(old)), break; end
    end
    r.L1=L1;
end
t=t*p.YoungModulus; if numel(t)<3*nn, t(3*nn)=0; end
r.t=zeros(ny,nx,3); for c=1:3, T=zeros(ny,nx); T(use)=t((c-1)*nn+(1:nn)); r.t(:,:,c)=T; end
r.x=x; r.y=y; r.dx=a; r.L=L; g2=tfm3dGridField(pos,vec,a,lim); r.u=g2.u;
S0=tfm3dForwardMap([X(:) Y(:)],zeros(ny*nx,1),nodes,a,p)*[t(1:nn);t(nn+(1:nn));t(2*nn+(1:nn))];
r.uSurf=reshape(S0,ny,nx,3);
end
function [L,lc]=bemCV(M,B,w,d,pos,lim,cell2)
% 5-fold cross-validation over beads with the one-standard-error rule, as in FTTC,
% but with every bead at its own depth.
nb=size(pos,1); K=5; fold=1+mod((1:nb)',K); Ls=10.^(-4:0.25:1.5); E=zeros(K,numel(Ls));
in=pos(:,1)>lim(1)+0.1*(lim(2)-lim(1)) & pos(:,1)<lim(2)-0.1*(lim(2)-lim(1)) & ...
   pos(:,2)>lim(3)+0.1*(lim(4)-lim(3)) & pos(:,2)<lim(4)-0.1*(lim(4)-lim(3));
for k=1:K
    tr=repmat(fold~=k,3,1) & w>0; h=fold==k & in; ho=repmat(h,3,1);
    A=bsxfun(@times,M(tr,:),w(tr)); b=w(tr).*d(tr); Q=orth(bsxfun(@times,B(tr,:),w(tr)));
    A=A-Q*(Q'*A); b=b-Q*(Q'*b); c=cell2*K/(K-1);       % fewer beads: larger cell per bead
    if size(A,1)<size(A,2)
        X=A*A'; [V,D]=eig((X+X')/2); P=M(ho,:)*(A'*V); y=V'*b;   % same solution, smaller matrix
    else
        X=A'*A; [V,D]=eig((X+X')/2); P=M(ho,:)*V; y=V'*(A'*b);
    end
    D=max(diag(D),0); nh=sum(h); wh=w(ho);
    for i=1:numel(Ls)
        e=reshape(P*(y./(D+Ls(i)/c))-d(ho),nh,3); e=bsxfun(@minus,e,median(e,1));
        E(k,i)=sum(mean(bsxfun(@times,e,reshape(wh,nh,3)).^2,1));
    end
end
m=mean(E,1); se=std(E,0,1)/sqrt(K); [~,j]=min(m); i=find(m<=m(j)+se(j),1,'last'); L=Ls(i);
lc.cv=struct('L',Ls,'err',m,'se',se,'min',j,'chosen',i,'folds',E);
end
