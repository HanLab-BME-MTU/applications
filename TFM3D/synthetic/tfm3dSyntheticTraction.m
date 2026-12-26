function c = tfm3dSyntheticTraction(s)
%TFM3DSYNTHETICTRACTION  Ground-truth cell: focal adhesions + nuclear push.
% Each patch has the smooth profile (1-rho^2)^1.5. Peripheral adhesions pull
% inward and upward, a central patch pushes down. The net force is zero in x, y
% and z. c.eval(X,Y) returns traction (Pa) (y,x,3), z positive = up.
tfm3dSeed(s.seed+10);
n=s.nAdhesions; X0=s.imSize(2)*s.pixelSize/2; Y0=s.imSize(1)*s.pixelSize/2;
th=2*pi*((1:n)'+0.35*(rand(n,1)-0.5))/n; r=s.cellRadius*(0.72+0.12*rand(n,1));
c.x=X0+r.*cos(th); c.y=Y0+r.*sin(th); c.th=th;
c.a=1.8+0.7*rand(n,1); c.b=0.8+0.3*rand(n,1);     % half axes, um
amp=0.6+0.4*rand(n,1); amp=amp/max(amp);
c.t=[-s.peakShear*amp.*cos(th), -s.peakShear*amp.*sin(th), s.peakNormal*amp];
% nucleus: pushes down; central disc also balances the residual shear
c.x(end+1)=X0; c.y(end+1)=Y0; c.th(end+1)=0; c.a(end+1)=4.5; c.b(end+1)=4.5;
A=c.a.*c.b; c.t(end+1,:)=-sum(c.t.*repmat(A(1:n),1,3),1)/A(end);
c.eval=@(X,Y) evalT(c,X,Y); c.x0=X0; c.y0=Y0; c.R=s.cellRadius;
end
function T=evalT(c,X,Y)
T=zeros([size(X) 3]);
for i=1:numel(c.x)
    dx=X-c.x(i); dy=Y-c.y(i);
    u=dx*cos(c.th(i))+dy*sin(c.th(i)); v=-dx*sin(c.th(i))+dy*cos(c.th(i));
    w=max(0,1-(u/c.a(i)).^2-(v/c.b(i)).^2).^1.5;
    for j=1:3, T(:,:,j)=T(:,:,j)+c.t(i,j)*w; end
end
end
