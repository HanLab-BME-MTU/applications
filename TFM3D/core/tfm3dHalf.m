function h = tfm3dHalf(s,v)
%TFM3DHALF  Half box size in voxels; empty stays empty.
h=[]; if ~isempty(s), h=s/2./v; end
end
