function a = tfm3dMeanSpacing(pos,depth)
%TFM3DMEANSPACING  Grid spacing (um) = mean lateral distance between beads.
% a = tfm3dMeanSpacing(pos,depth) counts every bead by what it can see of the finest
% pattern that the grid describes well, wavelength 4a. It fades as exp(-pi*depth/(2a)), so
% deep beads do not justify a finer force grid. depth in um below the gel surface.
% (Wavelength 2a was also tested: slightly larger shear error with beads at the surface.)
s=max(pos(:,1:2))-min(pos(:,1:2)); a=sqrt(prod(s)/size(pos,1));
if nargin>1
    lo=a; hi=max(s);                         % count falls with a finer grid: one solution, bisection
    for i=1:40, a=(lo+hi)/2; if a^2*sum(exp(-pi*depth(:)/(2*a)))<prod(s), lo=a; else, hi=a; end, end
end
a=max(a,0.5);
end
