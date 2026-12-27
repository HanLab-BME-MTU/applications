function r = tfm3dSolveForce(f,surfaceZ,p,lim)
%TFM3DSOLVEFORCE  Traction of one time point with the chosen method.
if nargin<4||isempty(lim), lim=[min(f.pos(:,1)) max(f.pos(:,1)) min(f.pos(:,2)) max(f.pos(:,2))]; end
if isempty(p.gridSpacing), p.gridSpacing=tfm3dAutoSpacing(f,surfaceZ,p); end
if isempty(p.zWeight), p.zWeight=min(1,mean(f.noise(1:2))/f.noise(3)); end
depth=max(0,surfaceZ-f.pos(:,3)); if ~isinf(p.gelThickness), depth=min(depth,p.gelThickness); end
if strcmpi(p.method,'FTTC'), r=tfm3dSolveFTTC(f.pos,f.vec,mean(depth),p,lim);
elseif strcmpi(p.method,'FastBEM'), r=tfm3dSolveBEM(f.pos,f.vec,depth,p,lim);
else, error('tfm3d:method','Unknown method %s',p.method); end
r.zWeight=p.zWeight; r.depth=mean(depth); r.surfaceZ=surfaceZ; r.summary=tfm3dForceSummary(r);
end
