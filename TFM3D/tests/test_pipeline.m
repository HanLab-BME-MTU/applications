function test_pipeline(which)
%TEST_PIPELINE  Stacks -> traction on several virtual experiments.
% test_pipeline() runs all cases; test_pipeline(k) only case k.
C={ 'standard, FTTC',              {},                                             {}
    'standard, BEM + cell mask',   {},                                             {'method','FastBEM'}
    'gel 10 um thick, BEM',        {'gelThickness',10},                            {'method','FastBEM','gelThickness',10}
    'same gel, assumed half-space',{'gelThickness',10},                            {'method','FastBEM'}
    'soft gel, large displacement',{'YoungModulus',1500},                          {'method','FastBEM','YoungModulus',1500}
    'nu = 0.5, dim beads',         {'PoissonRatio',0.5,'beadPhotons',120},         {'method','FastBEM','PoissonRatio',0.5}
    'shear only (xy)',             {},                                             {'method','FTTC','components','xy'}
    'no force at all',             {'peakShear',0,'peakNormal',0},                 {'method','FTTC'}
    'beads down to 2 um',          {'beadLayer',2,'beadDensity',1},                {'method','FastBEM'}
    'many deep beads (3 um)',      {'beadLayer',3,'beadDensity',1.8},              {'method','FastBEM'} };
if nargin<1, which=1:size(C,1); end
for k=which
    s=tfm3dSyntheticParams(); s.nFrames=1; a=C{k,2}; for i=1:2:numel(a), s.(a{i})=a{i+1}; end
    p=tfm3dDefaultParams(); p.verbose=false; a=C{k,3}; for i=1:2:numel(a), p.(a{i})=a{i+1}; end
    d=tfm3dMakeSynthetic(s); if strcmp(p.method,'FastBEM'), p.forceMask=d.mask; end
    o=tfm3dRun(d.ref,d.beads,p); r=o.force; q=tfm3dScore(r,d.truth,1);
    fprintf('%-30s max|u| %.2f um | error shear %.2f normal %.2f | corr %.2f %.2f | recovered %.2f %.2f | outside cell %.0f %.0f Pa\n', ...
        C{k,1},max(sqrt(sum(d.truth.vec.^2,2))),q.rel,q.corr,q.dtma,q.bg);
    if s.peakShear==0, assert(r.summary.maxShear<60,'FAILED: traction without force');
    else, assert(q.corr(1)>0.75 && all(q.rel(1)<0.75),['FAILED: ' C{k,1}]); end
    if k==10, assert(q.dtma(1)>0.6,'FAILED: force strongly underestimated with deep beads'); end
end
disp('test_pipeline: passed');
end
