function correctMovieDisplacementField3D(MD,varargin)
%CORRECTMOVIEDISPLACEMENTFIELD3D  Step 3: outliers, re-tracking, rigid rest.
in = []; if ~isempty(varargin), in = varargin{1}; end
[proc,q] = tfm3dStep(MD,'DisplacementFieldCorrection3DProcess',in);
[s,prev] = tfm3dNeed(MD,'DisplacementFieldCalculation3DProcess'); [~,reg] = tfm3dNeed(MD,'StageDriftCorrection3DProcess');
p = tfm3dParams(MD); ref = tfm3dReadTiff(reg.funParams_.referenceFramePath); ch = reg.funParams_.ChannelIndex(1);
for t=1:MD.nFrames_
    f = tfm3dCorrectField(s.displField(t),p,ref,MD.channels_(ch).loadStack(t));
    fprintf('Correction %d/%d: %d outliers, %d beads recovered, %d kept\n',t,MD.nFrames_,f.nOutlier,f.nRetracked,size(f.pos,1));
    displField(t) = f; %#ok<AGROW>
end
f = [q.OutputDirectory filesep 'displField.mat']; beads = s.beads; save(f,'displField','beads');
proc.setInFilePaths(prev.outFilePaths_); proc.setOutFilePaths({f});
end
