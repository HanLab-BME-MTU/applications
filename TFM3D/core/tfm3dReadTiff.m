function I = tfm3dReadTiff(f)
%TFM3DREADTIFF  Read a multi-page TIFF as a (y,x,z) stack.
n=numel(imfinfo(f)); a=imread(f,1); I=zeros([size(a,1) size(a,2) n],class(a));
for k=1:n, I(:,:,k)=imread(f,k); end
end
