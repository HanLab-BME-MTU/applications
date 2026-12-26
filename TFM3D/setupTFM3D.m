function setupTFM3D()
%SETUPTFM3D  Add TFM3D to the path (once per session, or savepath afterwards).
% Needs the lab repositories "common" and "extern". If they are not on the path yet,
% the few folders the calculation needs are taken from ../../common and ../../extern
% (the usual checkout next to "applications"). The package part (TFM3DPackage, MovieData)
% needs all of "common" on the path, as every other package does.
r=fileparts(mfilename('fullpath'));
for d={'','core','synthetic','viewer','package','tests'}, addpath(fullfile(r,d{1})); end
lab=fileparts(fileparts(r));
need={'registerStack3D','common','imageRegistration'; 'trackTemplates3D','common','imageAnalysis'; ...
    'subpixelPeak3D','common','mathfun'; 'detectVectorFieldOutliers3D','common','mathfun'};
for i=1:size(need,1)
    if exist(need{i,1},'file')==2, continue; end
    f=fullfile(lab,need{i,2},need{i,3});
    if ~exist(fullfile(f,[need{i,1} '.m']),'file')
        error('tfm3d:setup','%s.m not found. Update the lab repository "%s" and add it to the path.',need{i,1},need{i,2});
    end
    addpath(f,'-end');
end
if exist('OCTAVE_VERSION','builtin'), fftw('threads',1); end
end
