function idx = tfm3dNeighbors(pos,k,q)
%TFM3DNEIGHBORS  k nearest neighbours (excluding itself when q is omitted).
self=nargin<3; if self, q=pos; end
n=size(q,1); k=min(k,size(pos,1)-self); idx=zeros(n,k);
for i=1:n
    r=sum(bsxfun(@minus,pos,q(i,:)).^2,2); if self, r(i)=inf; end
    [~,o]=sort(r); idx(i,:)=o(1:k);
end
end
