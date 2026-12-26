function [pos,amp] = tfm3dDetectBeads(I,sig,K,minDist,vox)
%TFM3DDETECTBEADS  Beads in a 3D stack, subpixel. pos=[x y z] voxels.
% Difference-of-Gaussians filter, local maxima above K robust standard deviations,
% Gaussian three-point subpixel fit, then thinning to minDist (um), brightest
% first. sig=[xy z] and vox=[xy z] in voxels and um/voxel.
s=sig([1 1 2]); F=tfm3dGaussFilt(I,s*0.7)-tfm3dGaussFilt(I,s*2.2);
md=median(F(:)); th=md+K*1.4826*median(abs(F(:)-md));
B=true(size(F));
for a=-1:1, for b=-1:1, for c=-1:1 %#ok<ALIGN>
    if a==0&&b==0&&c==0, continue; end
    N=-inf(size(F)); ny=size(F,1); nx=size(F,2); nz=size(F,3);
    y=max(1,1-a):min(ny,ny-a); x=max(1,1-b):min(nx,nx-b); z=max(1,1-c):min(nz,nz-c);
    N(y,x,z)=F(y+a,x+b,z+c); B=B&(F>N|(F==N&(a*9+b*3+c)>0));
end, end, end
id=find(B&F>th); [~,o]=sort(F(id),'descend'); id=id(o); amp=F(id);
[y,x,z]=ind2sub(size(F),id); pos=[x y z];
for i=1:numel(id), q=subpixelPeak3D(F,[y(i) x(i) z(i)]); pos(i,:)=pos(i,:)+q([2 1 3]); end
um=bsxfun(@times,pos,vox([1 1 2])); keep=true(numel(id),1);
for i=1:numel(id)
    if ~keep(i), continue; end
    j=i+1:numel(id); r=(um(j,1)-um(i,1)).^2+(um(j,2)-um(i,2)).^2+(um(j,3)-um(i,3)).^2;
    keep(j(r<minDist^2))=false;
end
pos=pos(keep,:); amp=amp(keep);
end
