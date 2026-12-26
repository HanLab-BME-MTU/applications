function out = tfm3dRun(ref,stacks,p)
%TFM3DRUN  Complete 2.5D TFM on stacks in memory (no MovieData needed).
%
% out = tfm3dRun(ref,stacks,p)
%   ref     (y,x,z) relaxed bead stack;  stacks  cell array, one stack per time
%   p       parameters, see tfm3dDefaultParams
% out.beads, out.drift (um), out.displ(t) (.pos .vec um), out.force(t) (.x .y um,
% .t Pa (y,x,3), .uSurf um, .summary).  View with tfm3dViewer(out,...).
if nargin<3, p=tfm3dDefaultParams(); end
if ~iscell(stacks), stacks={stacks}; end
v=[p.pixelSize p.pixelSize p.zStep]; say=@(varargin) p.verbose&&fprintf(varargin{:});
out.params=p; out.beads=tfm3dPrepareBeads(ref,p);
say('%d beads, gel surface at z = %.2f um\n',size(out.beads.vox,1),out.beads.surfaceZ);
for t=1:numel(stacks)
    [T,c]=registerStack3D(ref,stacks{t},p.maxDrift./v); out.drift(t,:)=T.*v.*[1 1 p.zUp];
    f=tfm3dTrackFrame(ref,stacks{t},out.beads,T,p); nt=sum(~isnan(f.vec(:,1)));
    f=tfm3dCorrectField(f,p,ref,stacks{t});
    r=tfm3dSolveForce(f,out.beads.surfaceZ,p);
    out.displ(t)=f; out.force(t)=r;
    say(['t%d: drift [%.2f %.2f %.2f] um (corr %.2f), %d tracked, %d outliers, %d recovered; ' ...
         'L=%.1e, max shear %.0f Pa, max normal %.0f Pa, energy %.2f fJ\n'],t,out.drift(t,:),c,nt, ...
         f.nOutlier,f.nRetracked,r.L,r.summary.maxShear,r.summary.maxNormal,r.summary.strainEnergy);
end
end
