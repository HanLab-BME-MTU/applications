function b = tfm3dPrepareBeads(ref,p)
%TFM3DPREPAREBEADS  Detect reference beads; find the gel surface and bead depth.
% b.vox voxels; b.pos um (z up, 0 at the bottom of the stack); b.depth um; b.surfaceZ.
v=[p.pixelSize p.zStep];
b.vox=tfm3dDetectBeads(ref,p.psfSigma./v,p.detectK,p.minBeadDist,v);
if size(b.vox,1)<20, error('tfm3d:beads','Only %d beads found. Check psfSigma, detectK and the channel.',size(b.vox,1)); end
k=b.vox(:,3); if p.zUp<0, k=size(ref,3)+1-k; end
b.pos=[(b.vox(:,1:2)-0.5)*p.pixelSize (k-0.5)*p.zStep];
b.surfaceZ=p.surfaceZ;
if isempty(b.surfaceZ), z=sort(b.pos(:,3)); b.surfaceZ=z(ceil(0.99*numel(z))); end
b.depth=max(0,b.surfaceZ-b.pos(:,3)); 
if ~isinf(p.gelThickness), b.depth=min(b.depth,p.gelThickness); end
keep=b.depth<=p.maxBeadDepth; b.vox=b.vox(keep,:); b.pos=b.pos(keep,:); b.depth=b.depth(keep);
end
