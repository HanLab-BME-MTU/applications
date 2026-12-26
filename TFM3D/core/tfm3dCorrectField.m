function f = tfm3dCorrectField(f,p,ref,img)
%TFM3DCORRECTFIELD  Outlier removal, re-tracking and rigid-rest subtraction.
% f: struct with .pos (um) .vec (um, stage drift removed) .vox (voxel positions)
%    .shift (voxel drift used in the tracking). ref,img needed for re-tracking.
noise=[0.03 0.03 0.06];                            % um, floor of the median test
bad=flag(f,f.vec,p,noise);
f.nOutlier=sum(bad&~any(isnan(f.vec),2)); f.nRetracked=0;
if p.retrack && nargin>3 && any(bad) && sum(~bad)>p.nNeighbors
    v=[p.pixelSize p.pixelSize p.zStep]; good=find(~bad); b=find(bad);
    N=tfm3dNeighbors(f.pos(good,1:2),p.nNeighbors,f.pos(b,1:2)); g=zeros(numel(b),3);
    for a=1:3, x=f.vec(good,a); g(:,a)=median(reshape(x(N),size(N)),2); end
    sgn=[1 1 p.zUp]; gv=bsxfun(@times,g,sgn./v); gv=bsxfun(@plus,gv,f.shift);
    o=struct('half',p.templateSize/2./v,'refine',tfm3dHalf(p.refineSize,v),'init',[2 2 2],'max',[3 3 2],'sigCrit',p.sigCrit,'minScore',p.minScore);
    [r,~,q,G]=trackTemplates3D(ref,img,f.vox(b,:),o,gv); if isfield(f,'fit'), f.fit(b)=q; f.grad(b,:)=G; end
    r=bsxfun(@times,bsxfun(@minus,r,f.shift),v.*sgn);
    vec=f.vec; vec(b,:)=r; bad2=flag(f,vec,p,noise);
    f.nRetracked=sum(~bad2(b)); f.vec=vec; bad=bad2;
end
k=~bad; f.pos=f.pos(k,:); f.vec=f.vec(k,:); f.vox=f.vox(k,:);
for c={'score','fit','grad'}, if isfield(f,c{1}), f.(c{1})=f.(c{1})(k,:); end, end
% residual rigid shift and tracking noise, from the beads near the image border
lo=min(f.pos(:,1:2)); hi=max(f.pos(:,1:2)); w=0.12*(hi-lo);
e=any(bsxfun(@lt,f.pos(:,1:2),lo+w)|bsxfun(@gt,f.pos(:,1:2),hi-w),2);
switch p.restMode
    case 'mean',   f.rest=mean(f.vec,1);
    case 'border', f.rest=median(f.vec(e,:),1);
    otherwise,     f.rest=[0 0 0];
end
f.vec=bsxfun(@minus,f.vec,f.rest);
% noise: local scatter of border beads around their neighbours' median
q=find(e); N=tfm3dNeighbors(f.pos(:,1:2),p.nNeighbors); f.noise=[0 0 0];
for a=1:3, x=f.vec(:,a); d=x(q)-median(reshape(x(N(q,:)),numel(q),[]),2); f.noise(a)=1.4826*median(abs(d)); end
f.noise=max(f.noise,1e-4);
end
function bad=flag(f,vec,p,noise)
% Median test. Next to adhesions a correct vector can differ from its neighbours' median
% only because the gradient is steep; it is kept if it agrees with the neighbours'
% displacement extrapolated with their measured local strain.
bad=detectVectorFieldOutliers3D(f.pos(:,1:2),vec,p.nNeighbors,p.outlierThreshold,noise); if ~isfield(f,'grad'), return; end
bad=bad | f.fit<0.5;                 % the deformed box never matched: do not trust the vector
b=find(bad&~any(isnan(vec),2)&f.fit>0.8); if isempty(b), return; end
v=[p.pixelSize p.pixelSize p.zStep];
[u,~,s]=tfm3dPredict(f.vox,bsxfun(@rdivide,vec,v.*[1 1 p.zUp]),f.grad,f.fit>0.8,p.nNeighbors,b);
d=abs(bsxfun(@times,u,v.*[1 1 p.zUp])-vec(b,:)); s=bsxfun(@plus,bsxfun(@times,s,v),noise);
bad(b(all(d<=p.outlierThreshold*s,2)))=false;
end
