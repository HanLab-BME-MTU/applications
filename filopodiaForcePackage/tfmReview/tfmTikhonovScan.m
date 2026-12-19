function out = tfmTikhonovScan(ux, uy, G, lambdas, sigma)
%TFMTIKHONOVSCAN  0th-order Tikhonov FTTC for many regularization values at
%once, with the quantities used by the usual parameter-choice rules.
%   ux, uy  displacement on the regular grid (um), ni x nj
%   G       from tfmFourierGreen
%   lambdas regularization values ((um/Pa)^2), vector
%   sigma   displacement noise SD per component on the grid (um), or []
% Out (one value per lambda):
%   res2    ||G t - u||^2 (unitary FFT, both components, k = 0 left out)
%   sol2    ||t||^2
%   dof     sum of filter factors s^2/(s^2+lambda) (resolved modes)
%   gcv     M*res2/(M - dof)^2, M = number of modes
%   logEv   log evidence, noise fixed to sigma (Bayesian TFM)
%   logEvB  log evidence with the noise level free; sigEst = the noise it implies
% Model: each traction mode t ~ N(0, tau^2), noise ~ N(0, sigma^2), u = s t + n.
% The posterior mean is the Tikhonov solution with lambda = sigma^2/tau^2,
% and var(u) = sigma^2 (s^2/lambda + 1).
% Sangyoon J. Han / 2026
[ni, nj] = size(ux); N = ni*nj;
U1 = fft2(ux)/sqrt(N); U2 = fft2(uy)/sqrt(N);
a = G.c.*U1 + G.s.*U2; b = -G.s.*U1 + G.c.*U2;         % eigenbasis of G per mode
m = true(ni,nj); m(1,1) = false;
s2 = [G.s1(m).^2; G.s2(m).^2]; p2 = [abs(a(m)).^2; abs(b(m)).^2];
M = numel(s2); nL = numel(lambdas); z = nan(1,nL);
out = struct('lambda',lambdas(:)','res2',z,'sol2',z,'dof',z,'gcv',z,'logEv',z,'logEvB',z,'sigEst',z,'M',M);
for i = 1:nL
    L = lambdas(i); phi = s2./(s2 + L);
    out.res2(i) = sum((1-phi).^2.*p2);
    out.sol2(i) = sum(phi.^2.*p2./max(s2,realmin));
    out.dof(i)  = sum(phi);
    out.gcv(i)  = M*out.res2(i)/(M - out.dof(i))^2;
    if ~isempty(sigma) && sigma > 0
        v = sigma^2*(s2/L + 1);
        out.logEv(i) = -sum(log(v) + p2./v);
    end
    w = s2 + L; c = mean(p2./w);
    out.logEvB(i) = -sum(log(c*w) + p2./(c*w));
    out.sigEst(i) = sqrt(c*L);
end
end
