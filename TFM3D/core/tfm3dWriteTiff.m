function tfm3dWriteTiff(I,f)
%TFM3DWRITETIFF  Write a (y,x,z) uint8/uint16 stack as a multi-page TIFF.
for k=1:size(I,3)
    if k==1, imwrite(I(:,:,k),f,'tif','Compression','none');
    else,    imwrite(I(:,:,k),f,'tif','WriteMode','append','Compression','none'); end
end
end
