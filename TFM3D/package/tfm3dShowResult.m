function h = tfm3dShowResult(proc)
%TFM3DSHOWRESULT  Quick 2D figure of a TFM3D step (last time point).
s = load(proc.outFilePaths_{1}); h = figure('Name',proc.getName(),'Color','w');
if isfield(s,'forceField')
    r = s.forceField(end); T = {hypot(r.t(:,:,1),r.t(:,:,2)),r.t(:,:,3)}; n = {'Shear traction (Pa)','Normal traction, + up (Pa)'};
    for k=1:2, subplot(1,2,k); imagesc(r.x,r.y,T{k}); axis image; colorbar; title(n{k}); xlabel('x (um)'); ylabel('y (um)'); hold on; end
    subplot(1,2,1); [X,Y] = meshgrid(r.x,r.y); quiver(X,Y,r.t(:,:,1),r.t(:,:,2),'w');
elseif isfield(s,'displField')
    f = s.displField(end); subplot(1,2,1); quiver(f.pos(:,1),f.pos(:,2),f.vec(:,1),f.vec(:,2)); axis ij equal tight; title('In-plane displacement'); xlabel('x (um)'); ylabel('y (um)');
    subplot(1,2,2); scatter(f.pos(:,1),f.pos(:,2),14,f.vec(:,3),'filled'); axis ij equal tight; colorbar; title('Vertical displacement, + up (um)'); xlabel('x (um)');
elseif isfield(s,'drift')
    plot(bsxfun(@times,s.drift,s.voxelSize),'-o'); legend('x','y','z'); xlabel('Time point'); ylabel('Stage drift (um)');
elseif isfield(s,'summary')
    subplot(1,2,1); plot([s.summary.strainEnergy],'-o'); xlabel('Time point'); ylabel('Strain energy (fJ)');
    subplot(1,2,2); plot([[s.summary.shearForce]' [s.summary.upForce]' [s.summary.downForce]'],'-o'); legend('shear','up','down'); xlabel('Time point'); ylabel('Force (nN)');
end
end
