function G = tfmFourierGreen(ni, nj, dx_um, E, nu)
%TFMFOURIERGREEN  Boussinesq Green's tensor of an elastic half-space in
%Fourier space on an ni x nj grid (dim 1 = x, dim 2 = y, as in grid_mat).
%   G.xx, G.xy, G.yy (um/Pa): u_hat = G * t_hat for traction t in Pa and
%   displacement u in um. G.k (1/um). The k = 0 mode is set to 0 (a net
%   force cannot be resolved; the mean traction is 0).
%   Eigen-decomposition per mode for fast Tikhonov: G.s1, G.s2 (eigenvalues,
%   >= 0) and G.c, G.s (cos/sin of the eigenvector angle of s1).
% Sangyoon J. Han / 2026
kx = 2*pi/(ni*dx_um) * [0:(ni/2-1), (-ni/2):-1]';
ky = 2*pi/(nj*dx_um) * [0:(nj/2-1), (-nj/2):-1];
KX = repmat(kx, 1, nj); KY = repmat(ky, ni, 1); K = hypot(KX, KY);
K0 = K; K0(1,1) = 1;
A = 2*(1+nu)./(E*K0);
G.xx = A.*((1-nu) + nu*KY.^2./K0.^2);
G.yy = A.*((1-nu) + nu*KX.^2./K0.^2);
G.xy = -A.*nu.*KX.*KY./K0.^2;
G.xx(1,1) = 0; G.yy(1,1) = 0; G.xy(1,1) = 0;
G.k = K;
% eigen decomposition of the symmetric 2x2 [xx xy; xy yy]
tr = G.xx + G.yy; dif = G.xx - G.yy; rt = sqrt(dif.^2/4 + G.xy.^2);
G.s1 = tr/2 + rt; G.s2 = tr/2 - rt;
th = 0.5*atan2(2*G.xy, dif); G.c = cos(th); G.s = sin(th);
end
