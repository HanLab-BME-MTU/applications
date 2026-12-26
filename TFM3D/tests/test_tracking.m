% Registration, detection, tracking and outlier repair against known displacement.
ok=@(c,m) assert(c,['FAILED: ' m]);
s=tfm3dSyntheticParams(); s.nFrames=1; s.imSize=[160 160 30]; s.cellRadius=8; s.nAdhesions=6; s.surfaceZ=6.5; s.drift=[1.43 -2.17 0.62];
for up=[1 -1]                                        % both slice orders
    s.zUp=up; d=tfm3dMakeSynthetic(s); p=tfm3dDefaultParams(); p.zUp=up; p.verbose=false;
    v=[p.pixelSize p.pixelSize p.zStep]; b=tfm3dPrepareBeads(d.ref,p); T=registerStack3D(d.ref,d.beads{1},p.maxDrift./v);
    ok(max(abs(T.*v.*[1 1 up]-s.drift))<0.05,'drift within 50 nm');
    f=tfm3dTrackFrame(d.ref,d.beads{1},b,T,p); g=~isnan(f.vec(:,1));
    in=all(bsxfun(@gt,f.pos(:,1:2),2.8),2)&all(bsxfun(@lt,f.pos(:,1:2),25.6-2.8),2); ok(mean(g(in))>0.95,'95% of the inner beads tracked');
    u=tfm3dForward(d.truth.cell,[f.pos(:,1:2) max(0.02,s.surfaceZ-f.pos(:,3))],s.YoungModulus,s.PoissonRatio,Inf);
    e=bsxfun(@minus,f.vec-u,s.drift-T.*v.*[1 1 up]); m=1.4826*median(abs(e(g,:)));
    fprintf('zUp=%+d: tracking error (robust SD) x %.1f y %.1f z %.1f nm\n',up,1000*m); ok(all(m<[0.02 0.02 0.03]),'tracking precision');
    a=[u(g&in,1) ones(sum(g&in),1)]\f.vec(g&in,1); ok(abs(a(1)-1)<0.08,'no under-estimation of the displacement');
    k=find(g&in); k=k(1:15:end); w=f; w.vec(k,:)=w.vec(k,:)+0.8*sign(rand(numel(k),3)-0.5);
    c=tfm3dCorrectField(w,p,d.ref,d.beads{1}); fprintf('   %d corrupted vectors, %d recovered\n',numel(k),c.nRetracked);
    ok(c.nRetracked>=0.85*numel(k),'corrupted vectors recovered');
end
disp('test_tracking: all passed');
