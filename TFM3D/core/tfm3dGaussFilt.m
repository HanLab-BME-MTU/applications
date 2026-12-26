function J = tfm3dGaussFilt(I,s)
%TFM3DGAUSSFILT  Separable 3D Gaussian filter, normalised at the borders.
J=double(I); N=ones(size(J));
for d=1:3
    if s(d)<=0 || size(J,d)==1, continue; end
    r=ceil(3*s(d)); g=exp(-(-r:r).^2/(2*s(d)^2)); g=g/sum(g);
    sh=[1 1 1]; sh(d)=numel(g); g=reshape(g,sh);
    J=convn(J,g,'same'); N=convn(N,g,'same');
end
J=J./N;
end
