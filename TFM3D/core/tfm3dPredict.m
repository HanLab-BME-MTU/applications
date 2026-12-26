function [u,G,s] = tfm3dPredict(vox,vec,grad,good,k,q)
%TFM3DPREDICT  Displacement and gradient at beads q, extrapolated from their neighbours.
% Every trusted neighbour j predicts vec_j+grad_j*(x-x_j); the median over the k nearest
% is taken. vox, vec in voxels, grad n x 9 (d/dx, d/dy, d/dz). s: spread of the predictions.
nq=numel(q); u=nan(nq,3); G=zeros(nq,9); s=inf(nq,3); good=good & ~any(isnan(vec),2);
w=[1 1 2];                                             % slices are about twice a pixel
for i=1:nq
    a=find(good); a(a==q(i))=[]; if numel(a)<3, continue; end
    d=bsxfun(@minus,vox(q(i),:),vox(a,:)); [~,o]=sort(sum(bsxfun(@times,d,w).^2,2)); o=o(1:min(k,numel(o)));
    d=d(o,:); g=grad(a(o),:);
    e=vec(a(o),:)+bsxfun(@times,g(:,1:3),d(:,1))+bsxfun(@times,g(:,4:6),d(:,2))+bsxfun(@times,g(:,7:9),d(:,3));
    u(i,:)=median(e,1); G(i,:)=median(g,1); s(i,:)=median(abs(bsxfun(@minus,e,u(i,:))),1);
end
end
