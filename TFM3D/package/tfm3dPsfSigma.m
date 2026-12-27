function s = tfm3dPsfSigma(NA,lambda,n)
%TFM3DPSFSIGMA  Expected Gaussian sigma of a point, [xy z] um, widefield.
% NA numerical aperture, lambda emission (nm), n refractive index (default 1.33, gel).
% Paraxial Gaussian approximation, Zhang et al. 2007, Appl Opt 46:1819. A first guess only:
% the bead size and spherical aberration make real beads larger, confocal makes them smaller.
if nargin<3, n = 1.33; end
s = [0.225*lambda/NA, 0.78*n*lambda/NA^2]/1000; s = round(s*100)/100;
end
