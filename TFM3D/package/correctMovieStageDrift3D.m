function correctMovieStageDrift3D(MD,varargin)
%CORRECTMOVIESTAGEDRIFT3D  Step 1: 3D registration to the reference stack.
% As in the 2D package, images are not resampled: the drift is stored and taken
% into account in the tracking, so no interpolation error is added.
[proc,q] = tfm3dStep(MD,'StageDriftCorrection3DProcess',opt(varargin));
assert(~isempty(q.referenceFramePath) && exist(q.referenceFramePath,'file')==2,'tfm3d:ref','Reference stack not found: %s',q.referenceFramePath);
ref = tfm3dReadTiff(q.referenceFramePath);
assert(isequal([size(ref,1) size(ref,2)],MD.imSize_),'tfm3d:ref','The reference stack and the movie have a different image size.');
v = [MD.pixelSize_ MD.pixelSize_ MD.pixelSizeZ_]/1000; nT = MD.nFrames_;
drift = zeros(nT,3); score = zeros(nT,1);                        % drift [x y z] in voxels
for t=1:nT
    I = MD.channels_(q.ChannelIndex(1)).loadStack(t);
    assert(size(I,3)==size(ref,3),'tfm3d:ref','The reference has %d slices, the movie %d.',size(ref,3),size(I,3));
    [drift(t,:),score(t)] = registerStack3D(ref,I,q.maxDrift./v);
    fprintf('Registration %d/%d: drift [%.2f %.2f %.2f] um, correlation %.2f\n',t,nT,drift(t,:).*v,score(t));
    if score(t)<0.3, warning('tfm3d:registration','Low correlation at time point %d. Check the reference stack.',t); end
end
f = [q.OutputDirectory filesep 'drift.mat']; voxelSize = v; %#ok<NASGU>
save(f,'drift','score','voxelSize'); done(MD,proc,f,q.ChannelIndex(1));
end
function o=opt(c), o=[]; if ~isempty(c), o=c{1}; end, end
function done(MD,proc,f,ch)
in=cell(1,numel(MD.channels_)); in{1}=MD.channels_(ch).channelPath_; proc.setInFilePaths(in); proc.setOutFilePaths({f});
end
