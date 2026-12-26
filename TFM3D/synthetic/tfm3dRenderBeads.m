function I = tfm3dRenderBeads(posVox,amp,imSize,sigVox,bg,readNoise)
%TFM3DRENDERBEADS  Confocal-like bead stack: Gaussian PSF, Poisson + read noise.
% posVox=[x y z] in voxels (1-based), sigVox=[xy z] voxels.
I=zeros(imSize); rx=ceil(4*sigVox(1)); rz=ceil(4*sigVox(2));
for i=1:size(posVox,1)
    c=round(posVox(i,:));
    x=max(1,c(1)-rx):min(imSize(2),c(1)+rx); y=max(1,c(2)-rx):min(imSize(1),c(2)+rx);
    z=max(1,c(3)-rz):min(imSize(3),c(3)+rz);
    if isempty(x)||isempty(y)||isempty(z), continue; end
    gx=exp(-(x-posVox(i,1)).^2/(2*sigVox(1)^2)); gy=exp(-(y-posVox(i,2)).^2/(2*sigVox(1)^2));
    gz=exp(-(z-posVox(i,3)).^2/(2*sigVox(2)^2));
    P=gy'*gx;
    for k=1:numel(z), I(y,x,z(k))=I(y,x,z(k))+amp(i)*gz(k)*P; end
end
I=I+bg;
% Gaussian approximation of Poisson noise (no toolbox needed; fine for bg >~ 10)
I=I+sqrt(I+readNoise^2).*randn(imSize);
I=uint16(max(0,min(65535,round(I))));
end
