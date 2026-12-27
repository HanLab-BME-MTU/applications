function a = tfm3dAutoSpacing(f,surfaceZ,p)
%TFM3DAUTOSPACING  Force grid spacing (um) for displacement fields f (one or more frames).
% FastBEM uses every bead at its own depth, so the depth counts. FTTC interpolates all
% beads to one plane and needs a grid as fine as the beads, or it aliases.
a=zeros(1,numel(f));
for t=1:numel(f)
    if strcmpi(p.method,'FastBEM'), a(t)=tfm3dMeanSpacing(f(t).pos,max(0,surfaceZ-f(t).pos(:,3)));
    else, a(t)=tfm3dMeanSpacing(f(t).pos); end
end
a=mean(a);
end
