function calculateMovieStrainEnergy3D(MD,varargin)
%CALCULATEMOVIESTRAINENERGY3D  Step 5: forces (nN) and strain energy (fJ).
in = []; if ~isempty(varargin), in = varargin{1}; end
[proc,q] = tfm3dStep(MD,'StrainEnergyCalculation3DProcess',in); [s,prev] = tfm3dNeed(MD,'ForceFieldCalculation3DProcess');
for t=1:numel(s.forceField)
    r = s.forceField(t); mask = [];
    if ~isempty(s.params.forceMask)
        [X,Y] = meshgrid(r.x,r.y); k = s.params.forceMask; px = s.params.pixelSize;
        mask = interp2(((1:size(k,2))-0.5)*px,((1:size(k,1))-0.5)*px,double(k),X,Y,'nearest',0)>0;
    end
    summary(t) = tfm3dForceSummary(r,mask); %#ok<AGROW>
end
f = [q.OutputDirectory filesep 'strainEnergy.mat']; save(f,'summary');
if q.exportCSV
    h = fopen([q.OutputDirectory filesep 'strainEnergy.csv'],'w');
    fprintf(h,'timePoint,shearForce_nN,upForce_nN,downForce_nN,netFx_nN,netFy_nN,netFz_nN,strainEnergy_fJ,strainEnergyShear_fJ,maxShear_Pa,maxNormal_Pa,area_um2\n');
    for t=1:numel(summary), z = summary(t); fprintf(h,'%d,%g,%g,%g,%g,%g,%g,%g,%g,%g,%g,%g\n',t,z.shearForce,z.upForce,z.downForce,z.netForce,z.strainEnergy,z.strainEnergyShear,z.maxShear,z.maxNormal,z.area); end
    fclose(h);
end
proc.setInFilePaths(prev.outFilePaths_); proc.setOutFilePaths({f});
end
