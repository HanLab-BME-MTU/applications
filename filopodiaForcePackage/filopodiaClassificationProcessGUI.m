function varargout = filopodiaClassificationProcessGUI(varargin)
%FILOPODIACLASSIFICATIONPROCESSGUI  Settings window for Process 4 (filopodia
%classification) of the FilopodiaForcePackage. Channel + the main acceptance
%and shaft-tracing parameters, plus a preview that shows accepted filopodia
%(tip->base shaft, colored) versus rejected tip tracks (grey) on the talin
%frame. Classification uses the whole movie, so the preview reflects the
%SAVED result; change a parameter and re-run P4 to update it.
%
% Called by packageGUI:  filopodiaClassificationProcessGUI('mainFig',fig,procID)
% Sangyoon J. Han / 2026

if numel(varargin) < 3
    error('Call from packageGUI only: crtProcGUI(''mainFig'',mainFig,procID)');
end
mainFig = varargin{2}; procID = varargin{3};

ud_main = get(mainFig,'UserData');
pkg = ud_main.crtPackage; MD = pkg.getOwner();
proc = pkg.getProcess(procID);
if isempty(proc)
    % Create process only if not already in MD.processes_ (prevents duplicates).
    % Then link to the package slot so packageGUI tracks it correctly.
    constrs = pkg.getDefaultProcessConstructors(procID);
    proc = constrs{1}(MD, MD.outputDirectory_);
    existIdx = MD.getProcessIndex(class(proc), 1, 0);
    if isempty(existIdx)
        MD.addProcess(proc);
    else
        proc = MD.processes_{existIdx};  % reuse existing
    end
    pkg.setProcess(procID, proc);
end
fp = proc.funParams_;

W = 1000; H = 680;
fig = uifigure('Name',[proc.getName() ' Settings'],'Position',[120 120 W H],'Resize','on');
g = uigridlayout(fig,[1 2]); g.ColumnWidth = {380,'1x'}; g.RowHeight = {'1x'};

left = uipanel(g,'Title','Settings');
sp = uigridlayout(left,[22 2]);
sp.ColumnWidth = {190,'1x'}; sp.RowHeight = repmat({26},1,22);
sp.Padding=[10 10 10 10]; sp.RowSpacing=4;

ud = struct();
ud.mainFig=mainFig; ud.procID=procID; ud.MD=MD; ud.pkg=pkg; ud.proc=proc; ud.fp=fp;
ud.previewFig = -1;

r=0;
r=r+1; lbl(sp,r,'Channel');
chanNames = MD.getChannelPaths(); shortNames = cellfun(@(s) shortenPath(s), chanNames,'unif',false);
ci = fp.ChannelIndex; if isempty(ci)||ci<1, ci=1; end
ud.ddChannel = uidropdown(sp,'Items',shortNames,'ItemsData',1:numel(chanNames),'Value',min(ci,numel(chanNames)));
ud.ddChannel.Layout.Row=r; ud.ddChannel.Layout.Column=2;

r=r+1; lbl(sp,r,'Filopodia from');
srcNow = lower(gf(fp,'FilopodiaSource','punctum')); if ~any(strcmp(srcNow,{'punctum','morph','path'})), srcNow = 'punctum'; end    % (the former 'hybrid' is replaced by 'path')
ud.ddSource = uidropdown(sp,'Items',{'punctum','morph','path'},'Value',srcNow, ...
    'Tooltip','punctum: tracked talin punctum = tip, shaft traced to the body. morph: filopodia re-detected in every frame from the ridge response and linked by base. path: filopodium = path with a lifetime, detected per 10 s window, anchored by the P3 punctum tracks on it and read per frame along the path (tip adhesion from P3 + morphological tip)');
ud.ddSource.Layout.Row=r; ud.ddSource.Layout.Column=2;

mp0 = gf(fp,'Morph',struct()); if ~isstruct(mp0), mp0 = struct(); end
r=r+1; lbl(sp,r,'Morph: min length (px)');
ud.efMorphLen = uieditfield(sp,'numeric','Value',gf(mp0,'MinLen',6),'Limits',[1 Inf], ...
    'Tooltip','morph only: shortest filopodium kept. Raise (e.g. 20 to 30) to drop the many short stubs along the edge');
ud.efMorphLen.Layout.Row=r; ud.efMorphLen.Layout.Column=2;

r=r+1; lbl(sp,r,'Morph: threshold (bg %)');
ud.efMorphPct = uieditfield(sp,'numeric','Value',gf(mp0,'NullPct',99),'Limits',[50 99.99], ...
    'Tooltip','morph only: percentile of the background ridge statistic used as detection threshold. Higher = stricter (99, 99.5, 99.9)');
ud.efMorphPct.Layout.Row=r; ud.efMorphPct.Layout.Column=2;

r=r+1; lbl(sp,r,'Min tip lifetime (s)');
ud.efLife = uieditfield(sp,'numeric','Value',gf(fp,'MinTipLifetime_s',22),'Limits',[0 Inf], ...
    'Tooltip','Tip track must persist at least this long (seconds; at least 3 frames are always required)');
ud.efLife.Layout.Row=r; ud.efLife.Layout.Column=2;

r=r+1; lbl(sp,r,'Min linear fraction');
ud.efLin = uieditfield(sp,'numeric','Value',gf(fp,'MinLinearFrac',0.6),'Limits',[0 1], ...
    'Tooltip','Fraction of trajectory variance on principal axis to count as linear');
ud.efLin.Layout.Row=r; ud.efLin.Layout.Column=2;

r=r+1; lbl(sp,r,'Min tip dist (px)');
ud.efTipDist = uieditfield(sp,'numeric','Value',gf(fp,'MinTipDist',6),'Limits',[0 Inf], ...
    'Tooltip','Tip must reach at least this far outside the body');
ud.efTipDist.Layout.Row=r; ud.efTipDist.Layout.Column=2;

r=r+1; lbl(sp,r,'Shaft band (px)');
ud.efShaftBand = uieditfield(sp,'numeric','Value',gf(fp,'ShaftBand',4),'Limits',[0 Inf]);
ud.efShaftBand.Layout.Row=r; ud.efShaftBand.Layout.Column=2;

r=r+1; lbl(sp,r,'Max shaft len (px)');
ud.efMaxShaft = uieditfield(sp,'numeric','Value',gf(fp,'MaxShaftLen',200),'Limits',[0 Inf]);
ud.efMaxShaft.Layout.Row=r; ud.efMaxShaft.Layout.Column=2;

r=r+1; lbl(sp,r,'Body max angle (deg)');
ud.efBodyAng = uieditfield(sp,'numeric','Value',gf(fp,'BodyMaxAngle',150),'Limits',[0 180], ...
    'Tooltip','Shaft must point within this angle of body-ward');
ud.efBodyAng.Layout.Row=r; ud.efBodyAng.Layout.Column=2;

r=r+1; lbl(sp,r,'Min reach fraction');
ud.efReach = uieditfield(sp,'numeric','Value',gf(fp,'MinReachFrac',0.5),'Limits',[0 1], ...
    'Tooltip','Accept tip track if it acts as a tip in >= this fraction of frames');
ud.efReach.Layout.Row=r; ud.efReach.Layout.Column=2;

r=r+1; lbl(sp,r,'Ridge-guided shafts');
ud.cbRidge = uicheckbox(sp,'Text','follow steerable ridge (curved)','Value',logical(gf(fp,'RidgeGuide',true)), ...
    'Tooltip','Trace shafts along the P1 steerable ridge to the body; off = straight rays only');
ud.cbRidge.Layout.Row=r; ud.cbRidge.Layout.Column=2;

r=r+1; lbl(sp,r,'Min shaft support (0-1)');
ud.efSupport = uieditfield(sp,'numeric','Value',gf(fp,'MinShaftSupport',0.5),'Limits',[0 1], ...
    'Tooltip','Min fraction of the shaft path lying on the steerable ridge; rejects connections drawn across background');
ud.efSupport.Layout.Row=r; ud.efSupport.Layout.Column=2;

r=r+1; lbl(sp,r,'Length penalty');
ud.efLenPen = uieditfield(sp,'numeric','Value',gf(fp,'LenPenalty',0.6),'Limits',[0 Inf], ...
    'Tooltip','Higher prefers shorter, more radial shafts');
ud.efLenPen.Layout.Row=r; ud.efLenPen.Layout.Column=2;

r=r+1; lbl(sp,r,'Kymograph tip (morph)');
ud.cbKymo = uicheckbox(sp,'Text','read tip along a fixed path','Value',strcmpi(gf(fp,'TipRefine','none'),'kymograph'), ...
    'Tooltip','morph only, applied in the run (not in this single-frame preview): tip and base are read from a kymograph along one reference path per filopodium, which removes frame-to-frame tip jitter');
ud.cbKymo.Layout.Row=r; ud.cbKymo.Layout.Column=2;

r=r+1; lbl(sp,r,'Merge tips on one shaft');
ud.cbMerge = uicheckbox(sp,'Text','merge tracks lying on a longer shaft','Value',logical(gf(fp,'MergeTips',true)), ...
    'Tooltip','Several tips detected on one filopodium become one (preview: same frame; batch: over time)');
ud.cbMerge.Layout.Row=r; ud.cbMerge.Layout.Column=2;

r=r+1; lbl(sp,r,'Display brightness');
ud.slBright = uislider(sp,'Limits',[0.05 1],'Value',1);
ud.slBright.Layout.Row=r; ud.slBright.Layout.Column=2;

r=r+1; lbl(sp,r,'Preview frame');
ud.efFrame = uieditfield(sp,'numeric','Value',max(1,round(MD.nFrames_/2)),'Limits',[1 MD.nFrames_],'RoundFractionalValues',true);
ud.efFrame.Layout.Row=r; ud.efFrame.Layout.Column=2;

r=r+1;
ud.btnPreview = uibutton(sp,'Text','Update preview','ButtonPushedFcn',@(~,~)doPreview(fig));
ud.btnPreview.Layout.Row=r; ud.btnPreview.Layout.Column=[1 2];

r=r+1;
ud.cbApplyAll = uicheckbox(sp,'Text','Apply settings to all movies','Value',false);
ud.cbApplyAll.Layout.Row=r; ud.cbApplyAll.Layout.Column=[1 2];

r=r+1;
ud.btnDone = uibutton(sp,'Text','Done (save to this movie)','ButtonPushedFcn',@(~,~)doApply(fig));
ud.btnDone.Layout.Row=r; ud.btnDone.Layout.Column=1;
ud.btnCancel = uibutton(sp,'Text','Cancel','ButtonPushedFcn',@(~,~)delete(fig));
ud.btnCancel.Layout.Row=r; ud.btnCancel.Layout.Column=2;

right = uipanel(g,'Title','Live preview (colored = traced tip\rightarrowbase; grey = no base or low ridge support)');
rg = uigridlayout(right,[1 1]); rg.Padding=[6 6 6 6];
ud.ax = uiaxes(rg); title(ud.ax,'Click "Update preview"'); ud.ax.XTick=[]; ud.ax.YTick=[];

fig.UserData = ud;
ud.slBright.ValueChangedFcn = @(s,~) doPreview(fig);
ud.ddChannel.ValueChangedFcn = @(s,~) doPreview(fig);
ud.efFrame.ValueChangedFcn = @(s,~) doPreview(fig);
ud.ddSource.ValueChangedFcn = @(s,~) doPreview(fig);
ud.efMorphLen.ValueChangedFcn = @(s,~) doPreview(fig);
ud.efMorphPct.ValueChangedFcn = @(s,~) doPreview(fig);
% shaft-tracing params recompute the preview live (true tuning)
ud.efMaxShaft.ValueChangedFcn = @(s,~) doPreview(fig);
ud.efBodyAng.ValueChangedFcn  = @(s,~) doPreview(fig);
ud.efTipDist.ValueChangedFcn  = @(s,~) doPreview(fig);
ud.efShaftBand.ValueChangedFcn= @(s,~) doPreview(fig);
ud.cbRidge.ValueChangedFcn    = @(s,~) doPreview(fig);
ud.efSupport.ValueChangedFcn  = @(s,~) doPreview(fig);
ud.cbMerge.ValueChangedFcn    = @(s,~) doPreview(fig);
ud.efLenPen.ValueChangedFcn   = @(s,~) doPreview(fig);
fig.UserData = ud;

doPreview(fig);
if nargout>0, varargout{1}=fig; end
end

% ===================================================================
function doPreview(fig)
ud = fig.UserData;
fr = min(max(round(ud.efFrame.Value),1),ud.MD.nFrames_);
iChan = ud.ddChannel.Value;
img = loadFilopodiaImage(ud.MD, iChan, fr);
p = collectParams(ud);

imshow(img,[],'Parent',ud.ax); hold(ud.ax,'on');
mn=min(img(:)); mx=max(img(:)); b=1; try, b=ud.slBright.Value; catch, end
if mx>mn, hi=mn+b*(mx-mn); if hi<=mn, hi=mn+1e-6; end, ud.ax.CLim=[mn hi]; end

% body outline for this frame
seg = loadSegFrame(ud.MD, fr, iChan); bodyMask = seg.bodyMask;
if ~isempty(bodyMask)&&any(bodyMask(:))
    B=bwboundaries(bodyMask); for k=1:numel(B), plot(ud.ax,B{k}(:,2),B{k}(:,1),'c-','LineWidth',0.8); end
end

% tips present in this frame, taken from the P3 tracks (live, not from a
% previous P4 run), then shaft-traced with the CURRENT parameters.
isHyb = strcmp(p.FilopodiaSource,'hybrid'); nMorphPrev = 0;
if any(strcmp(p.FilopodiaSource,{'morph','hybrid','path'}))
    % morph source: the filopodia of this frame are detected live, exactly as
    % the P4 worker does per frame (linking over time happens only in the run)
    fm = [];
    if ~isempty(bodyMask) && any(bodyMask(:))
        mp = struct(); if isfield(p,'Morph') && isstruct(p.Morph), mp = p.Morph; end
        rs = seg.res; th = seg.theta;
        tWin = 1; if isfield(mp,'TemporalWin') && ~isempty(mp.TemporalWin), tWin = mp.TemporalWin; end
        try   % same temporal average of the ridge maps as the P4 run
            ipS = ud.MD.getProcessIndex('FilopodiaSegmentationProcess',1,0);
            if ~isempty(ipS) && tWin > 0 && ~isempty(rs) && ~isempty(th)
                [~, rs, th] = loadFilopodiaRidge(ud.MD.processes_{ipS}.funParams_.OutputDirectory, fr, tWin);
            end
        catch
        end
        fm = detectFilopodiaMorph(img, bodyMask, mp, rs, th);
    end
    cmap = lines(7);
    for f = 1:numel(fm)
        c = cmap(mod(f-1,7)+1,:);
        plot(ud.ax,fm(f).path(:,1),fm(f).path(:,2),'-','Color',c,'LineWidth',1.5);
        plot(ud.ax,fm(f).tipPos(1),fm(f).tipPos(2),'.','Color',c,'MarkerSize',12);
        plot(ud.ax,fm(f).basePos(1),fm(f).basePos(2),'o','Color',c,'MarkerSize',4,'LineWidth',1);
    end
    nMorphPrev = numel(fm);
    if ~isHyb
        hold(ud.ax,'off');
        if strcmp(p.FilopodiaSource,'path')
            title(ud.ax, sprintf('frame %d   ridge filopodia=%d   (single-frame detection only; the run detects per window, links paths and attaches P3 tracks)', fr, numel(fm)));
        else
            title(ud.ax, sprintf('frame %d   morph filopodia=%d   (live preview, single frame)', fr, numel(fm)));
        end
        ud.ax.XTick=[]; ud.ax.YTick=[]; return;
    end
end
tipXY = loadTipsAtFrame(ud.MD, iChan, fr);
if isempty(tipXY)
    hold(ud.ax,'off');
    title(ud.ax, sprintf('frame %d   (no tracks: run P3 first)', fr));
    ud.ax.XTick=[]; ud.ax.YTick=[]; return;
end

filo = classifyFilopodiaPreviewFrame(tipXY, seg, p);
cmap = lines(7); nAcc=0; nRej=0; nMrg=0;
for f = 1:numel(filo)
    tp = filo(f).tipPos;
    if filo(f).accepted && filo(f).mergedInto == 0
        nAcc = nAcc + 1; c = cmap(mod(f-1,7)+1,:);
        bp = filo(f).basePos; P = filo(f).path;
        plot(ud.ax,P(:,1),P(:,2),'-','Color',c,'LineWidth',1.5);
        plot(ud.ax,tp(1),tp(2),'.','Color',c,'MarkerSize',12);
        plot(ud.ax,bp(1),bp(2),'o','Color',c,'MarkerSize',4,'LineWidth',1);
    elseif filo(f).accepted
        nMrg = nMrg + 1;
        plot(ud.ax,tp(1),tp(2),'x','Color',[1 1 1],'MarkerSize',6,'LineWidth',1);
    else
        nRej = nRej + 1;
        plot(ud.ax,tp(1),tp(2),'.','Color',[0.6 0.6 0.6],'MarkerSize',9);
    end
end
hold(ud.ax,'off');
if isHyb
    title(ud.ax, sprintf('frame %d   morph=%d   punctum tips: traced=%d merged=%d (x) rejected=%d   (hybrid; merging between the two happens in the run)', fr, nMorphPrev, nAcc, nMrg, nRej));
else
    title(ud.ax, sprintf('frame %d   traced=%d   merged=%d (x)   rejected=%d   (live preview)', fr, nAcc, nMrg, nRej));
end
ud.ax.XTick=[]; ud.ax.YTick=[];
end

% ===================================================================
function tipXY = loadTipsAtFrame(MD, iChan, fr)
% tip candidate positions in this frame = all tracked positions present at fr
tipXY = zeros(0,2);
try
    ip = MD.getProcessIndex('FilopodiaTrackingProcess',1,0);
    if isempty(ip), return; end
    pr = MD.processes_{ip};
    f = pr.outFilePaths_{1,iChan};
    if isempty(f)||exist(f,'file')~=2, f = fullfile(pr.funParams_.OutputDirectory,'filoTracks.mat'); end
    if exist(f,'file')~=2, return; end
    vars = who('-file', f);
    if ~ismember('adhesionTracks', vars), return; end
    S = load(f,'adhesionTracks'); T = S.adhesionTracks;
    for t = 1:numel(T)
        j = find(T(t).frames==fr,1);
        if ~isempty(j), tipXY(end+1,:) = T(t).pos(j,:); end %#ok<AGROW>
    end
catch
end
end

% ===================================================================
function seg = loadSegFrame(MD, fr, iChan)
% P1 output for this frame (bodyMask, theta, res, shaftMask); if P1 has not
% been run for the frame, segment the body on the fly (straight rays only).
seg = struct('bodyMask',[],'theta',[],'res',[],'shaftMask',[]);
try
    ip = MD.getProcessIndex('FilopodiaSegmentationProcess',1,0);
    if isempty(ip), return; end
    pr = MD.processes_{ip};
    fn = fullfile(pr.funParams_.OutputDirectory, sprintf('filoSeg_frame_%04d.mat', fr));
    if exist(fn,'file')==2
        vars = who('-file',fn);
        S = load(fn, vars{ismember(vars,{'bodyMask','theta','res','shaftMask'})});
        for nm = fieldnames(S)', seg.(nm{1}) = S.(nm{1}); end
        return;
    end
    img = loadFilopodiaImage(MD, iChan, fr);
    seg.bodyMask = segmentFilopodiaBody(img, pr.funParams_);
catch
end
end

% ===================================================================
function p = collectParams(ud)
p = ud.proc.funParams_;
p.ChannelIndex   = ud.ddChannel.Value;
p.FilopodiaSource = ud.ddSource.Value;
if ~isfield(p,'Morph') || ~isstruct(p.Morph), p.Morph = struct(); end
p.Morph.MinLen  = ud.efMorphLen.Value;
p.Morph.NullPct = ud.efMorphPct.Value;
p.MinTipLifetime_s = ud.efLife.Value;
p.MinLinearFrac  = ud.efLin.Value;
p.MinTipDist     = ud.efTipDist.Value;
p.ShaftBand      = ud.efShaftBand.Value;
p.MaxShaftLen    = ud.efMaxShaft.Value;
p.BodyMaxAngle   = ud.efBodyAng.Value;
p.MinReachFrac   = ud.efReach.Value;
p.MinShaftSupport= ud.efSupport.Value;
    p.RidgeGuide     = ud.cbRidge.Value;
    p.MergeTips      = ud.cbMerge.Value;
    if ud.cbKymo.Value, p.TipRefine = 'kymograph'; else, p.TipRefine = 'none'; end
p.LenPenalty     = ud.efLenPen.Value;
end

% ===================================================================
function doApply(fig)
ud = fig.UserData;
p = collectParams(ud);

ok=false;
try, ud.proc.setPara(p); ok=true;
catch ME1
    try, ud.proc.funParams_=p; ok=true;
    catch ME2
        if isvalid(fig), uialert(fig, sprintf('%s\n(fallback: %s)',ME1.message,ME2.message),'Error saving parameters'); end
        return;
    end
end
if ~ok, return; end
try, ud.MD.save(); catch ME
    if isvalid(fig), uialert(fig, ME.message, 'Saved params but MD.save failed'); end
end

    % Never let 'apply to all' propagate OutputDirectory: each movie must
    % keep its own output path. Strip it before passing to processGUI_ApplyFcn.
    safeParams = ud.proc.funParams_;
    if isfield(safeParams,'OutputDirectory'), safeParams = rmfield(safeParams,'OutputDirectory'); end
appliedOK=false;
try
    ud2.crtPackage=ud.pkg; ud2.crtProc=ud.proc; ud2.procID=ud.procID;
    ud2.MD=ud.MD; ud2.mainFig=ud.mainFig; ud2.handles_main=guidata(ud.mainFig);
    % Only create a new process on other movies if they don't already have one
    % of this class. Passing an empty procConstr prevents processGUI_ApplyFcn
    % from adding a duplicate when apply-to-all runs on a movie that already
    % has this process registered.
    % Do not pass procConstr: prevents ApplyFcn from creating duplicate processes.
    % Params are applied to existing processes only (parseProcessParams).
    set(fig,'UserData',mergeStruct(get(fig,'UserData'),ud2));
    handles.figure1 = fig;
    if isfield(ud,'cbApplyAll') && isvalid(ud.cbApplyAll), handles.checkbox_applytoall = ud.cbApplyAll; end
    processGUI_ApplyFcn(fig, [], handles, safeParams);
    appliedOK=true;
catch ME
    fprintf(2,'[filopodiaClassificationProcessGUI] processGUI_ApplyFcn failed: %s\n', ME.message);
end
if ~appliedOK
    try, h=guidata(ud.mainFig); packageGUI('refreshPackage_Callback', h.figure1, [], h);
    catch ME, fprintf(2,'[filopodiaClassificationProcessGUI] refresh fallback failed: %s\n', ME.message); end
end
if ishandle(ud.previewFig), delete(ud.previewFig); end
if isvalid(fig), delete(fig); end
end

% ===================================================================
function lbl(parent,row,txt)
L=uilabel(parent,'Text',[txt ':'],'HorizontalAlignment','right'); L.Layout.Row=row; L.Layout.Column=1;
end
function v = gf(s,n,d), if isfield(s,n)&&~isempty(s.(n)), v=s.(n); else, v=d; end, end
function s = mergeStruct(s, add), fn=fieldnames(add); for i=1:numel(fn), s.(fn{i})=add.(fn{i}); end, end
function s = shortenPath(p)
parts=strsplit(p,filesep); if numel(parts)>=2, s=fullfile(parts{end-1},parts{end}); else, s=p; end
end
