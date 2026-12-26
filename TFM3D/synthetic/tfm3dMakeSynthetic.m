function d = tfm3dMakeSynthetic(s,outDir)
%TFM3DMAKESYNTHETIC  Virtual 3D TFM experiment with known traction.
%
% d = tfm3dMakeSynthetic(s)          everything in memory
% d = tfm3dMakeSynthetic(s,outDir)   also writes TIFF stacks in the layout that
%     MovieData reads: beads/t001.tif ..., cell/t001.tif ..., reference/ref.tif
%
% d.ref (y,x,z) relaxed beads;  d.beads{t};  d.cell{t};  d.truth: bead positions,
% displacement (um), drift (um) and the traction function (Pa).
if nargin<1||isempty(s), s=tfm3dSyntheticParams(); end
if nargin<2, outDir=''; end
c=tfm3dSyntheticTraction(s);
tfm3dSeed(s.seed);
ny=s.imSize(1); nx=s.imSize(2); nz=s.imSize(3); px=s.pixelSize; dz=s.zStep; pad=5;
W=nx*px; H=ny*px;
nb=round(s.beadDensity*(W+2*pad)*(H+2*pad)*s.beadLayer);
pos=[rand(nb,1)*(W+2*pad)-pad, rand(nb,1)*(H+2*pad)-pad, rand(nb,1)*s.beadLayer]; % z = depth
amp=s.beadPhotons*(0.6+0.8*rand(nb,1));
U=tfm3dForward(c,pos,s.YoungModulus,s.PoissonRatio,s.gelThickness);
nT=s.nFrames; fs=s.forceScale; if isempty(fs), fs=(1:nT)/nT; end
dr=s.drift; if isempty(dr), dr=(rand(nT,3)-0.5).*repmat([2.5 2.5 1.2],nT,1); end
sig=[s.psfSigma(1)/px s.psfSigma(2)/dz];
toVox=@(P) [P(:,1)/px+0.5, P(:,2)/px+0.5, zvox(P(:,3),s)];
P0=[pos(:,1:2) s.surfaceZ-pos(:,3)];              % x, y, z up (um)
d.ref=tfm3dRenderBeads(toVox(P0),amp,s.imSize,sig,s.background,s.readNoise);
for t=1:nT
    P=P0+fs(t)*U+repmat(dr(t,:),nb,1);
    d.beads{t}=tfm3dRenderBeads(toVox(P),amp,s.imSize,sig,s.background,s.readNoise);
    d.cell{t}=cellImage(c,s,dr(t,:));
end
d.truth=struct('pos',P0,'vec',U,'forceScale',fs(:)','drift',dr,'cell',c);
d.settings=s;
[X,Y]=meshgrid(((1:nx)-0.5)*px,((1:ny)-0.5)*px); d.mask=(X-c.x0).^2+(Y-c.y0).^2<c.R^2;
if ~isempty(outDir)
    for q={'beads','cell','reference'}, if ~exist(fullfile(outDir,q{1}),'dir'), mkdir(fullfile(outDir,q{1})); end, end
    tfm3dWriteTiff(d.ref,fullfile(outDir,'reference','ref.tif'));
    for t=1:nT
        tfm3dWriteTiff(d.beads{t},fullfile(outDir,'beads',sprintf('t%03d.tif',t)));
        tfm3dWriteTiff(d.cell{t},fullfile(outDir,'cell',sprintf('t%03d.tif',t)));
    end
    truth=rmfield(d.truth,'cell'); settings=s; patches=rmfield(c,'eval'); %#ok<NASGU>
    save(fullfile(outDir,'groundTruth.mat'),'truth','settings','patches');
end
end
function k=zvox(z,s)
k=z/s.zStep+0.5; if s.zUp<0, k=s.imSize(3)+1-k; end
end
function I=cellImage(c,s,dr)
% simple dome-shaped cytoplasm with a brighter nucleus, for display only
[X,Y,K]=meshgrid(((1:s.imSize(2))-0.5)*s.pixelSize,((1:s.imSize(1))-0.5)*s.pixelSize,1:s.imSize(3));
k=K; if s.zUp<0, k=s.imSize(3)+1-K; end
Z=(k-0.5)*s.zStep-s.surfaceZ-dr(3); X=X-c.x0-dr(1); Y=Y-c.y0-dr(2);
r2=(X.^2+Y.^2)/c.R^2; th=atan2(Y,X); edge=1-0.10*cos(s.nAdhesions*th); r2=r2.*edge.^2;
top=0.25+2.4*max(0,1-r2).^1.5;
in=1./(1+exp(-(top-Z)/0.15))./(1+exp(-(Z)/0.15))./(1+exp((sqrt(r2)-1)/0.03));
nuc=1./(1+exp((sqrt((X/4.5).^2+(Y/3.8).^2+((Z-1.1)/1.0).^2)-1)/0.08));
I=20+200*in+260*nuc; I=uint16(max(0,I+sqrt(I).*randn(size(I))));
end
