function s = tfm3dChannelLabel(MD,k)
%TFM3DCHANNELLABEL  Text 'number: name' of a movie channel for TFM3DGUI ('' for 0).
s = ''; if k<1, return; end
h = MD.channels_(k); n = h.name_; if isempty(n), n = h.fluorophore_; end
if isempty(n), n = h.channelPath_; else, n = [n '  ' h.channelPath_]; end
s = sprintf('%d: %s',k,n);
end
