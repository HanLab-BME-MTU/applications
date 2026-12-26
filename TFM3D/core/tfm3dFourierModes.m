function [lam,c2] = tfm3dFourierModes(S,U,wz,components)
%TFM3DFOURIERMODES  Singular spectrum of the 2.5D problem and data power in it.
% lam: squared singular values of W*E*G (um^2); c2: squared data projections.
% k=0 is left out. Used by the L-curve and by the Bayesian choice of L.
E=S.E; m=numel(S.K); U1=fft2(U(:,:,1))/sqrt(m); U2=fft2(U(:,:,2))/sqrt(m); U3=wz*fft2(U(:,:,3))/sqrt(m);
Ul=S.cx.*U1+S.cy.*U2; Ut=-S.cy.*U1+S.cx.*U2; k=true(size(S.K)); k(1,1)=false;
lam=(E*S.St(k)).^2; c2=abs(Ut(k)).^2; a=E*S.M11(k); Ul=Ul(k); U3=U3(k);
if strcmpi(components,'xy'), lam=[lam;a.^2]; c2=[c2;abs(Ul).^2]; return; end
b=E*S.M12(k); c=wz*E*S.M21(k); e=wz*E*S.M22(k);
% K=GG' for G=[a ib;-ic e]: Hermitian 2x2 with entries p,q real and i*r
p=a.^2+b.^2; q=c.^2+e.^2; r=a.*c+b.*e; D=sqrt(((p-q)/2).^2+r.^2); M=(p+q)/2;
l1=M+D; l2=max(M-D,0);
t=0.5*atan2(2*r,p-q); C=cos(t); s=sin(t);      % eigenvectors [C;-i s], [-i s;C]
v1=C.*Ul+1i*s.*U3; v2=1i*s.*Ul+C.*U3;
lam=[lam;l1;l2]; c2=[c2;abs(v1).^2;abs(v2).^2];
end
