% DEMO_TFM3D  Virtual experiment -> tracking -> traction -> 3D viewer.
% No microscope data needed. About two minutes; change s.* to test other conditions.
setupTFM3D
outDir=fullfile(pwd,'TFM3D_demo');

% 1. virtual experiment with known traction
s=tfm3dSyntheticParams();             % see the file for all settings
d=tfm3dMakeSynthetic(s,outDir);       % also writes TIFF stacks to outDir

% 2. reconstruction (here nothing of the truth is used, except the cell outline
%    that in a real experiment comes from the cell image)
p=tfm3dDefaultParams();
p.pixelSize=s.pixelSize; p.zStep=s.zStep; p.zUp=s.zUp; p.psfSigma=s.psfSigma;
p.YoungModulus=s.YoungModulus; p.PoissonRatio=s.PoissonRatio; p.gelThickness=s.gelThickness;
p.method='FastBEM'; p.forceMask=d.mask;     % or p.method='FTTC' (faster, no mask)
out=tfm3dRun(d.ref,d.beads,p);

% 3. comparison with the truth
for t=1:s.nFrames
    q=tfm3dScore(out.force(t),d.truth,d.truth.forceScale(t));
    fprintf('t%d: relative error shear %.2f normal %.2f | correlation %.2f %.2f | adhesion traction recovered %.0f%% %.0f%%\n', ...
        t,q.rel,q.corr,100*q.dtma);
end

% 4. 3D viewer (one HTML file, opens in the browser)
f=tfm3dViewer(out,struct('beads',{d.beads},'cell',{d.cell},'ref',d.ref),fullfile(outDir,'viewer.html'), ...
    'title','TFM3D synthetic cell','open',true);
save(fullfile(outDir,'result.mat'),'out');
