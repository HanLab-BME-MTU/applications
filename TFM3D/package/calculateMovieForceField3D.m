function calculateMovieForceField3D(MD,varargin)
%CALCULATEMOVIEFORCEFIELD3D  Step 4: traction with three components.
% forceField(t): .x .y (um) .t (y,x,3) Pa .uSurf (y,x,3) um .L .lcurve .summary
% .pos .vec: the same as lists, in the style of the 2D forceField ([x y], [tx ty tz]).
in = []; if ~isempty(varargin), in = varargin{1}; end
[proc,q] = tfm3dStep(MD,'ForceFieldCalculation3DProcess',in); p = tfm3dParams(MD);
i = MD.getProcessIndex('DisplacementFieldCorrection3DProcess',1,0);
if ~isempty(i) && MD.processes_{i}.checkChannelOutput(), [s,prev] = tfm3dNeed(MD,'DisplacementFieldCorrection3DProcess');
else
    [s,prev] = tfm3dNeed(MD,'DisplacementFieldCalculation3DProcess'); p0 = p; p0.outlierThreshold = inf; p0.retrack = false;
    for t=1:numel(s.displField), g(t) = tfm3dCorrectField(s.displField(t),p0); end %#ok<AGROW> only drops NaN and shift
    s.displField = g;
end
if ~isempty(q.maskPath), m = imread(q.maskPath); p.forceMask = m(:,:,1)>0;
    assert(isequal(size(p.forceMask),MD.imSize_),'tfm3d:mask','The mask must have the size of the images.'); end
a = zeros(1,4); P = vertcat(s.displField.pos); a([1 3]) = min(P(:,1:2)); a([2 4]) = max(P(:,1:2));
if isempty(p.gridSpacing), p.gridSpacing = mean(arrayfun(@(f) tfm3dMeanSpacing(f.pos),s.displField)); end   % one grid for the movie
for t=1:MD.nFrames_
    r = tfm3dSolveForce(s.displField(t),s.beads.surfaceZ,p,a); [X,Y] = meshgrid(r.x,r.y);
    r.pos = [X(:) Y(:)]; r.vec = reshape(r.t,[],3);
    fprintf('Force %d/%d: L=%.1e, max shear %.0f Pa, max normal %.0f Pa, energy %.2f fJ\n',t,MD.nFrames_,r.L,r.summary.maxShear,r.summary.maxNormal,r.summary.strainEnergy);
    forceField(t) = r; %#ok<AGROW>
end
f = [q.OutputDirectory filesep 'forceField.mat']; params = p; save(f,'forceField','params');
proc.setInFilePaths(prev.outFilePaths_); proc.setOutFilePaths({f});
end
