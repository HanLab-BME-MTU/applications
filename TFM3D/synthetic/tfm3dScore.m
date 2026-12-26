function s = tfm3dScore(force,truth,scale,blur)
%TFM3DSCORE  Compare a reconstructed traction with the known one.
% s.rel  relative L2 error [shear normal]; s.corr correlation [shear normal];
% s.dtma traction magnitude ratio at the adhesions, reconstructed/true (1=perfect,
% <1 = under-estimated) [shear normal]; s.bg noise in the traction-free area (Pa).
c=truth.cell; [X,Y]=meshgrid(force.x,force.y); n=5; o=((1:n)-(n+1)/2)/n*force.dx; T=0;
for i=1:n, for j=1:n, T=T+c.eval(X+o(i),Y+o(j)); end, end %#ok<ALIGN>
T=T/n^2*scale; R=force.t; nm=@(A) sqrt(sum(A(:).^2));
g={1:2,3}; free=hypot(X-c.x0,Y-c.y0)>c.R+2; adh=false(size(X));
for i=1:numel(c.x)-1, adh=adh|hypot(X-c.x(i),Y-c.y(i))<1.0; end
for q=1:2
    A=T(:,:,g{q}); B=R(:,:,g{q}); s.rel(q)=nm(A-B)/nm(A);
    x=A(:)-mean(A(:)); y=B(:)-mean(B(:)); s.corr(q)=(x'*y)/sqrt((x'*x)*(y'*y)+eps);
    ma=sqrt(sum(A.^2,3)); mb=sqrt(sum(B.^2,3)); s.dtma(q)=mean(mb(adh))/mean(ma(adh));
    s.bg(q)=sqrt(mean(mb(free).^2));
end
end
