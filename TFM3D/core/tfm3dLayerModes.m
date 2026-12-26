function [M11,M12,M21,M22,S] = tfm3dLayerModes(k,E,nu,h,d)
%TFM3DLAYERMODES  Elastic response of a gel to a surface load, per wavenumber.
%
% [M11,M12,M21,M22,S] = tfm3dLayerModes(k,E,nu,h,d)
%   k   wavenumber magnitudes |k| > 0 (rad/um), any shape
%   E   Young's modulus (Pa);  nu  Poisson's ratio (0.5 is allowed)
%   h   gel thickness (um), bonded to rigid glass. Inf = Boussinesq half-space
%   d   depth of the observation plane below the free surface (um), 0 = surface
%
% With z pointing UP out of the gel, i=sqrt(-1), l = along k, t = across k:
%   u_l =     M11*t_l + i*M12*t_z
%   u_z = -i* M21*t_l +   M22*t_z
%   u_t =     S  *t_t
% The field in the gel is a sum of exp(+-kz) solutions of the Navier equation,
% written so that nothing diverges at nu = 0.5. See doc/THEORY.md.
%
% Part of TFM3D (2.5D traction force microscopy).
mu = E/(2*(1+nu));  sz = size(k);  k = k(:);  n = numel(k);
if d<0 || d>h, error('tfm3d:depth','Bead depth must be between 0 and the gel thickness.'); end
if isinf(h)
    ex = exp(-k*d)./(2*mu*k);  kd = k*d;  q = 3-4*nu;
    % unit T (N=0): d1=1, c1=-(1-2nu);  unit N (T=0): d1=-1, c1=2-2nu   [/(2 mu k)]
    M11 = ex.*(-(1-2*nu)+q - kd);      M21 = ex.*(-(1-2*nu) - kd);
    M12 = ex.*((2-2*nu)-q + kd);       M22 = ex.*((2-2*nu) + kd);
    S   = 2*ex;
else
    S = (exp(-k*d)-exp(-k*(2*h-d)))./(1+exp(-2*k*h))./(mu*k);
    M11=zeros(n,1); M12=M11; M21=M11; M22=M11;  q=3-4*nu;
    for j=1:n
        kj=k(j); H=kj*h; e=exp(-H);
        % unknowns [c+ d+ c- d-]: "+" ~ exp(kz), "-" ~ exp(-k(z+h))
        A=[ 2      4-4*nu      2*e   (-(4-4*nu)+2*H)*e;      % shear stress  / (mu k)
            1      1-2*nu     -e     ((1-2*nu)-H)*e;         % normal stress / (2 mu k)
            e      (q-H)*e    -1     q;                      % u_l = 0 on glass
            e      -H*e        1     0];                     % u_z = 0 on glass
        X=A\[1/(mu*kj) 0; 0 1/(2*mu*kj); 0 0; 0 0];
        z=-kj*d; p=exp(z); m=exp(-(H+z)); zp=z+H;
        r=[p (q+z)*p -m (q-zp)*m; p z*p m zp*m]*X;
        M11(j)=r(1,1); M12(j)=r(1,2); M21(j)=r(2,1); M22(j)=r(2,2);
    end
end
M11=reshape(M11,sz); M12=reshape(M12,sz); M21=reshape(M21,sz); M22=reshape(M22,sz); S=reshape(S,sz);
end
