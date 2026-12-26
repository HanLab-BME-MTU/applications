function a = tfm3dMeanSpacing(pos)
%TFM3DMEANSPACING  Grid spacing (um) = mean lateral distance between beads.
s=max(pos(:,1:2))-min(pos(:,1:2)); a=sqrt(prod(s)/size(pos,1)); a=max(a,0.5);
end
