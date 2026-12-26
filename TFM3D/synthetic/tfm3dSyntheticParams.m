function s = tfm3dSyntheticParams()
%TFM3DSYNTHETICPARAMS  Settings of the virtual experiment.
p=tfm3dDefaultParams();
s.imSize=[256 256 36];    % [y x z] voxels
s.pixelSize=p.pixelSize; s.zStep=p.zStep; s.zUp=1;
s.YoungModulus=5000; s.PoissonRatio=0.45; s.gelThickness=Inf;
s.surfaceZ=8.1;           % um, height of the gel surface in the stack
s.beadLayer=0.5;          % um, beads fill this depth below the surface
s.beadDensity=3.6;        % beads per um^3
s.psfSigma=[0.16 0.45];   % um [xy z]
s.beadPhotons=400;        % mean peak photons of a bead
s.background=20;          % photons
s.readNoise=3;            % photons, Gaussian
s.nFrames=3;              % time points
s.forceScale=[];          % force of each time point, [] = linspace(1/n,1,n)
s.peakShear=2000;         % Pa
s.peakNormal=800;         % Pa
s.nAdhesions=8;
s.cellRadius=12;          % um
s.drift=[];               % nFrames x 3 stage drift [x y z] um, [] = random
s.seed=1;
end
