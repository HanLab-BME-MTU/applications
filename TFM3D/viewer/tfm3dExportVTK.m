function files = tfm3dExportVTK(out,dirName,vols)
%TFM3DEXPORTVTK  Write results for ParaView / napari-like tools (legacy VTK).
% surface_t001.vtk: deformed gel surface with traction (Pa) and displacement (um)
% beads_t001.vtk  : beads with their measured displacement (um)
% volume_t001.vtk : bead stack, if vols.beads is given.   Coordinates in um, z up.
if ~exist(dirName,'dir'), mkdir(dirName); end
z0=out.beads.surfaceZ; files={};
for t=1:numel(out.force)
    f=out.force(t); [X,Y]=meshgrid(f.x,f.y); u=reshape(f.uSurf,[],3); T=reshape(f.t,[],3); P=[X(:) Y(:) 0*X(:)]+u; n=size(P,1);
    fn=fullfile(dirName,sprintf('surface_t%03d.vtk',t)); h=hd(fn,'STRUCTURED_GRID'); 
    fprintf(h,'DIMENSIONS %d %d 1\nPOINTS %d float\n',numel(f.y),numel(f.x),n); wr(h,P);
    fprintf(h,'POINT_DATA %d\nVECTORS traction_Pa float\n',n); wr(h,T); fprintf(h,'VECTORS displacement_um float\n'); wr(h,u); fclose(h); files{end+1}=fn; %#ok<AGROW>
    d=out.displ(t); P=[d.pos(:,1:2) d.pos(:,3)-z0]; n=size(P,1);
    fn=fullfile(dirName,sprintf('beads_t%03d.vtk',t)); h=hd(fn,'POLYDATA'); fprintf(h,'POINTS %d float\n',n); wr(h,P);
    fprintf(h,'VERTICES %d %d\n',n,2*n); fwrite(h,[ones(1,n);0:n-1],'int32',0,'ieee-be');
    fprintf(h,'\nPOINT_DATA %d\nVECTORS displacement_um float\n',n); wr(h,d.vec); fclose(h); files{end+1}=fn; %#ok<AGROW>
    if nargin>2 && isfield(vols,'beads')
        v=vols.beads{t}; if out.params.zUp<0, v=v(:,:,end:-1:1); end; p=out.params;
        fn=fullfile(dirName,sprintf('volume_t%03d.vtk',t)); h=hd(fn,'STRUCTURED_POINTS');
        fprintf(h,'DIMENSIONS %d %d %d\nORIGIN %g %g %g\nSPACING %g %g %g\nPOINT_DATA %d\nSCALARS beads unsigned_short 1\nLOOKUP_TABLE default\n', ...
            size(v,2),size(v,1),size(v,3),p.pixelSize/2,p.pixelSize/2,p.zStep/2-z0,p.pixelSize,p.pixelSize,p.zStep,numel(v));
        fwrite(h,uint16(permute(v,[2 1 3])),'uint16',0,'ieee-be'); fclose(h); files{end+1}=fn; %#ok<AGROW>
    end
end
end
function h=hd(fn,k), h=fopen(fn,'w'); fprintf(h,'# vtk DataFile Version 3.0\nTFM3D\nBINARY\nDATASET %s\n',k); end
function wr(h,A), fwrite(h,A','float32',0,'ieee-be'); fprintf(h,'\n'); end
