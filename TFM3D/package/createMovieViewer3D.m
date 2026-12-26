function createMovieViewer3D(MD,varargin)
%CREATEMOVIEVIEWER3D  Step 6: self-contained HTML 3D viewer, optional VTK files.
in = []; if ~isempty(varargin), in = varargin{1}; end
[proc,q] = tfm3dStep(MD,'Viewer3DProcess',in);
[s,prev] = tfm3dNeed(MD,'ForceFieldCalculation3DProcess'); [g,reg] = tfm3dNeed(MD,'StageDriftCorrection3DProcess');
out.params = s.params; out.force = s.forceField; out.drift = bsxfun(@times,g.drift,g.voxelSize.*[1 1 s.params.zUp]);
i = MD.getProcessIndex('DisplacementFieldCorrection3DProcess',1,0); c = 'DisplacementFieldCalculation3DProcess';
if ~isempty(i) && MD.processes_{i}.checkChannelOutput(), c = 'DisplacementFieldCorrection3DProcess'; end
d = tfm3dNeed(MD,c); out.beads = d.beads;
for t=1:numel(d.displField), k = ~any(isnan(d.displField(t).vec),2); out.displ(t) = struct('pos',d.displField(t).pos(k,:),'vec',d.displField(t).vec(k,:)); end
vols = struct(); ch = reg.funParams_.ChannelIndex(1);
for t=1:MD.nFrames_
    if q.showBeads, vols.beads{t} = MD.channels_(ch).loadStack(t); end
    if q.cellChannel>0, vols.cell{t} = MD.channels_(q.cellChannel).loadStack(t); end
end
if q.showBeads, vols.ref = tfm3dReadTiff(reg.funParams_.referenceFramePath); end
f = [q.OutputDirectory filesep 'viewer.html']; [~,name] = fileparts(MD.outputDirectory_);
tfm3dViewer(out,vols,f,'title',['TFM3D ' name],'dt',MD.timeInterval_,'maxVoxels',q.maxVoxels,'open',logical(q.openViewer) && usejava('desktop'));
if q.exportVTK, tfm3dExportVTK(out,[q.OutputDirectory filesep 'vtk'],vols); end
proc.setInFilePaths(prev.outFilePaths_); proc.setOutFilePaths({f});
end
