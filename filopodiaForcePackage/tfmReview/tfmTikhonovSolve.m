function [tx, ty, uxFit, uyFit] = tfmTikhonovSolve(ux, uy, G, lambda)
%TFMTIKHONOVSOLVE  0th-order Tikhonov FTTC traction (Pa) from displacement
%(um) on a regular grid, for one lambda ((um/Pa)^2). Also the displacement the
%solution predicts (uxFit, uyFit).
% Sangyoon J. Han / 2026
U1 = fft2(ux); U2 = fft2(uy);
a = G.c.*U1 + G.s.*U2; b = -G.s.*U1 + G.c.*U2;
f1 = G.s1./(G.s1.^2 + lambda); f2 = G.s2./(G.s2.^2 + lambda);
f1(1,1) = 0; f2(1,1) = 0;
A = f1.*a; B = f2.*b;
tx = real(ifft2(G.c.*A - G.s.*B)); ty = real(ifft2(G.s.*A + G.c.*B));
if nargout > 2
    A2 = G.s1.*A; B2 = G.s2.*B;
    uxFit = real(ifft2(G.c.*A2 - G.s.*B2)); uyFit = real(ifft2(G.s.*A2 + G.c.*B2));
end
end
