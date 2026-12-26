function t = tfm3dFourierInvert(S,u,L,wz,components)
%TFM3DFOURIERINVERT  2.5D FTTC: 0th-order Tikhonov inverse in Fourier space.
%
% t = tfm3dFourierInvert(S,u,L,wz,components)
%   minimises |W*(G t - u)|^2 + L*|E^-1 t|^2 for every wavevector, the same
%   functional as the 2D package's reg_fourier_TFM, with a 3x3 G.
%   L   regularisation parameter in um^2 (traction is normalised by E)
%   wz  weight of the z displacement, = sigma_xy/sigma_z (<=1; default 1)
%   components  'xyz' (default) or 'xy' (shear only, u_z ignored)
if nargin<4||isempty(wz), wz=1; end
if nargin<5||isempty(components), components='xyz'; end
E=S.E; U1=fft2(u(:,:,1)); U2=fft2(u(:,:,2));
Ul=S.cx.*U1+S.cy.*U2; Ut=-S.cy.*U1+S.cx.*U2;
a=E*S.M11; s=E*S.St;
Tt=s.*Ut./(s.^2+L);
if strcmpi(components,'xy')
    Tl=a.*Ul./(a.^2+L); Tz=zeros(size(Tl));
else
    U3=fft2(u(:,:,3)); w2=wz^2;
    b=E*S.M12; c=E*S.M21; e=E*S.M22;
    % G=[a ib; -ic e]:  H=G'W'WG+L,  r=G'W'W u
    h11=a.^2+w2*c.^2+L; h22=b.^2+w2*e.^2+L; h12=1i*(a.*b+w2*c.*e);
    r1=a.*Ul+1i*w2*c.*U3; r2=-1i*b.*Ul+w2*e.*U3;
    D=h11.*h22-abs(h12).^2;
    Tl=(h22.*r1-h12.*r2)./D; Tz=(h11.*r2-conj(h12).*r1)./D;
end
if L==0, Tt(1,1)=0; Tl(1,1)=0; Tz(1,1)=0; end
if isinf(S.h), Tt(1,1)=0; Tl(1,1)=0; Tz(1,1)=0; end
t=E*cat(3,real(ifft2(S.cx.*Tl-S.cy.*Tt)),real(ifft2(S.cy.*Tl+S.cx.*Tt)),real(ifft2(Tz)));
end
