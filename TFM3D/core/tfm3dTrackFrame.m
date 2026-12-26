function f = tfm3dTrackFrame(ref,img,beads,shift,p)
%TFM3DTRACKFRAME  Displacement of all beads in one time point.
% beads: struct from tfm3dPrepareBeads; shift: stage drift [x y z] voxels.
% Pass 1: growing-range template matching of every bead on its own.
% Further passes (p.nPasses): where the strain is large the undeformed template no longer
% resembles the image. The deformation is then predicted from the neighbours, removed from
% the stack, and the bead matched again. The result with the higher correlation is kept,
% so correct tracks spread from the outside toward the adhesions.
v=[p.pixelSize p.pixelSize p.zStep]; n=size(beads.vox,1);
o=struct('half',p.templateSize/2./v,'refine',tfm3dHalf(p.refineSize,v),'init',p.initSearch./v,'max',p.maxSearch./v,'sigCrit',p.sigCrit,'minScore',p.minScore);
[d,f.score,fit,G]=trackTemplates3D(ref,img,beads.vox,o,repmat(shift,n,1));
f.nImproved=0;
if ~isempty(p.refineSize)
    for k=1:p.nPasses
        q=find(fit<0.95 | any(isnan(d),2)); if isempty(q), break; end
        [u,g]=tfm3dPredict(beads.vox,d,G,fit>0.8,6,q); m=~any(isnan(u),2); q=q(m); if isempty(q), break; end
        [d2,s2,fit2,G2]=trackTemplates3D(ref,img,beads.vox(q,:),o,u(m,:),g(m,:));
        b=fit2>fit(q)+0.01 & fit2>0.6; if ~any(b), break; end
        j=q(b); d(j,:)=d2(b,:); f.score(j)=s2(b); fit(j)=fit2(b); G(j,:)=G2(b,:); f.nImproved=f.nImproved+sum(b);
    end
    f.fit=fit; f.grad=G;
end
f.pos=beads.pos; f.vox=beads.vox; f.shift=shift;
f.vec=bsxfun(@times,bsxfun(@minus,d,shift),v.*[1 1 p.zUp]);     % um, z up
end
