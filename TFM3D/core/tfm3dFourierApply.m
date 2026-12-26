function u = tfm3dFourierApply(S,t)
%TFM3DFOURIERAPPLY  Displacement (um) from surface traction (Pa). Arrays (y,x,3).
T1=fft2(t(:,:,1)); T2=fft2(t(:,:,2)); T3=fft2(t(:,:,3));
Tl=S.cx.*T1+S.cy.*T2; Tt=-S.cy.*T1+S.cx.*T2;
Ul=S.M11.*Tl+1i*S.M12.*T3; Uz=-1i*S.M21.*Tl+S.M22.*T3; Ut=S.St.*Tt;
u=cat(3,real(ifft2(S.cx.*Ul-S.cy.*Ut)),real(ifft2(S.cy.*Ul+S.cx.*Ut)),real(ifft2(Uz)));
end
