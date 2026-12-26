function calculateMovieDisplacementField3D(MD,varargin)
%CALCULATEMOVIEDISPLACEMENTFIELD3D  Step 2: 3D bead detection and tracking.
% displField(t): .pos .vec [x y z] in um, z up towards the cell; NaN = not tracked.
in = []; if ~isempty(varargin), in = varargin{1}; end
[proc,q] = tfm3dStep(MD,'DisplacementFieldCalculation3DProcess',in);
[s,reg] = tfm3dNeed(MD,'StageDriftCorrection3DProcess'); p = tfm3dParams(MD);
ref = tfm3dReadTiff(reg.funParams_.referenceFramePath); ch = reg.funParams_.ChannelIndex(1);
beads = tfm3dPrepareBeads(ref,p); fprintf('%d beads, gel surface at z = %.2f um\n',size(beads.vox,1),beads.surfaceZ);
for t=1:MD.nFrames_
    f = tfm3dTrackFrame(ref,MD.channels_(ch).loadStack(t),beads,s.drift(t,:),p);
    fprintf('Tracking %d/%d: %d of %d beads\n',t,MD.nFrames_,sum(~isnan(f.vec(:,1))),size(f.vec,1));
    displField(t) = f; %#ok<AGROW>
end
f = [q.OutputDirectory filesep 'displField.mat']; save(f,'displField','beads');
proc.setInFilePaths(reg.outFilePaths_); proc.setOutFilePaths({f});
end
