function [ux, uy] = tfmForward(tx, ty, G)
%TFMFORWARD  Displacement (um) of a half-space under traction (Pa) on a
%regular grid (periodic, Fourier). The k = 0 (net force) mode is dropped.
T1 = fft2(tx); T2 = fft2(ty);
U1 = G.xx.*T1 + G.xy.*T2; U2 = G.xy.*T1 + G.yy.*T2;
ux = real(ifft2(U1)); uy = real(ifft2(U2));
end
