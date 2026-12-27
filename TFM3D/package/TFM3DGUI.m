function varargout = TFM3DGUI(varargin)
%TFM3DGUI  Start window of TFM3D: choose the movie or images, check them, run.
%
% Run setupTFM3D once, then
%   TFM3DGUI          new movie from image folders, or "Open movie" for a movieData.mat
%   TFM3DGUI(MD)      start from a MovieData, for example one made with movieSelectorGUI
%   1. new movie: choose the image folders ("Example data" makes a virtual experiment)
%      existing movie: choose which channel shows the beads and which one the cell
%   2. enter what the movie does not know yet (pixel size, z step, NA, ...) and the gel
%   3. "Check images" reads the stacks, finds the beads and shows both views
%   4. "Run all steps" calculates everything and opens the 3D viewer, or
%      "Open step window" gives the usual package window to run step by step
% Everything is stored in the MovieData: pixelSize_, pixelSizeZ_, timeInterval_,
% numAperture_, camBitdepth_, channels_ (emissionWavelength_) and TFM3DPackage.
%
% h = TFM3DGUI(...)  returns handles (h.fig, h.ctl, h.do), used by the tests.
h = startWindow();
if nargin>0 && ~isempty(varargin{1}), keepMovie(h.fig,varargin{1}); h.do.show(); end
if nargout, varargout{1} = h; end
end
function h = startWindow()
bg = [0.94 0.94 0.94]; W = 1010; Hf = 690; scr = get(0,'ScreenSize');
fig = figure('Name','TFM3D - start','NumberTitle','off','MenuBar','none','ToolBar','none','Resize','off','Color',bg, ...
    'Tag','TFM3DGUI','Position',[max(1,(scr(3)-W)/2) max(1,(scr(4)-Hf)/2) W Hf]);
ctl = struct(); d = tfm3dDefaultParams(); y = Hf-44;
button('Example data',14,y,120,@() example()); button('Open movie...',142,y,120,@() openMovie()); button('New movie',270,y,120,@() newMovie());
head('Images');
pathRow('beadDir','Beads (folder or channel)','chan'); pathRow('refPath','Reference stack (TIFF)','tif');
pathRow('cellDir','Cell (optional)','chan'); pathRow('outDir','Results (folder)','dir');
note('One multi-page TIFF per time point (at least 2), one TIFF of the relaxed gel.');
head('Microscope');
pair('pixelSize','Pixel size (nm)',d.pixelSize*1000,'zStep','Z step (nm)',d.zStep*1000);
pair('timeInterval','Time interval (s)',1,'numAperture','Numerical aperture',[]);
pair('emissionWavelength','Bead emission (nm)',[],'camBitdepth','Camera bit depth',[]);
pair('psfSigma','Bead sigma xy, z (um)',d.psfSigma,'','',[]); button('Estimate from NA',300,y-3,130,@() estimate());
list('zUp','Cell is on the side of',{'the last slice','the first slice'},[1 -1]);
head('Gel');
pair('YoungModulus','Young''s modulus (Pa)',d.YoungModulus,'PoissonRatio','Poisson''s ratio',d.PoissonRatio);
pair('gelThickness','Thickness (um), Inf = thick',d.gelThickness,'','',[]);
head('Force calculation');
list('method','Method',{'FTTC (fast, no mask needed)','FastBEM (more accurate with a cell mask)'},{'FTTC','FastBEM'});
pathRow('maskPath','Cell mask (for FastBEM)','img');
button('Check images',14,14,120,@() check()); button('Run all steps',142,14,120,@() run());
button('Open step window',270,14,140,@() steps());
ax(1) = axes('Parent',fig,'Units','pixels','Position',[600 370 380 280]); ax(2) = axes('Parent',fig,'Units','pixels','Position',[600 185 380 110]);
set(ax,'Visible','off');
stat = uicontrol(fig,'Style','edit','Max',10,'Min',0,'Enable','inactive','HorizontalAlignment','left','BackgroundColor','w','Position',[545 14 450 118], ...
    'String',{'Choose the images, or press "Example data" to try it without microscope data.'});
h.fig = fig; h.ctl = ctl; h.status = stat; h.ax = ax;
h.do = struct('get',@() readForm(),'fill',@(c) fillForm(c),'check',@() check(),'run',@() run(),'example',@(f) example(f),'show',@() showMovie('Movie loaded.'));

    % ---- layout helpers: every call moves down one row
    function head(s)
        y = y-34; uicontrol(fig,'Style','text','String',s,'FontWeight','bold','HorizontalAlignment','left','BackgroundColor',bg,'Position',[14 y 400 20]);
    end
    function note(s)
        y = y-20; uicontrol(fig,'Style','text','String',s,'ForegroundColor',[.35 .35 .35],'HorizontalAlignment','left','BackgroundColor',bg,'FontSize',8,'Position',[14 y 515 17]);
    end
    function lab(s,x,w)
        uicontrol(fig,'Style','text','String',s,'HorizontalAlignment','left','BackgroundColor',bg,'Position',[x y w 20]);
    end
    function button(s,x,yy,w,f)
        uicontrol(fig,'Style','pushbutton','String',s,'Position',[x yy w 30],'Callback',@(~,~) guard(f));
    end
    function pathRow(f,s,kind)
        y = y-28; lab(s,14,190);
        ctl.(f) = uicontrol(fig,'Style','edit','String','','HorizontalAlignment','left','BackgroundColor','w','Position',[205 y 285 23]);
        uicontrol(fig,'Style','pushbutton','String','...','Position',[495 y 32 23],'Callback',@(~,~) guard(@() choose(f,kind)));
    end
    function choose(f,kind)
        browse(ctl.(f),kind,fig); if ~strcmp(f,'beadDir') || ~hasMovie(fig), return; end
        v = beadEmission(fig,get(ctl.beadDir,'String')); u = ctl.emissionWavelength;   % belongs to the channel
        if isempty(v), set(u,'String','','Enable','on'); else, set(u,'String',num2str(v),'Enable','off'); end
    end
    function pair(f1,s1,v1,f2,s2,v2)
        y = y-28; lab(s1,14,190); ctl.(f1) = num(v1,205); if isempty(f2), return; end
        lab(s2,300,150); ctl.(f2) = num(v2,452);
    end
    function c = num(v,x)
        t = ''; if ~isempty(v), t = mat2str(v); end
        c = uicontrol(fig,'Style','edit','String',t,'BackgroundColor','w','Position',[x y 75 23]);
    end
    function list(f,s,names,vals)
        y = y-28; lab(s,14,190); if ~iscell(vals), vals = num2cell(vals); end
        ctl.(f) = uicontrol(fig,'Style','popupmenu','String',names,'UserData',vals,'BackgroundColor','w','Position',[205 y 322 23]);
    end

    % ---- form <-> struct
    function c = readForm()
        f = fieldnames(ctl);
        for k=1:numel(f)
            u = ctl.(f{k}); v = get(u,'String');
            if strcmp(get(u,'Style'),'popupmenu'), w = get(u,'UserData'); c.(f{k}) = w{get(u,'Value')};
            elseif ~isempty(strfind('beadDir refPath cellDir outDir maskPath',f{k})), c.(f{k}) = strtrim(v); %#ok<STREMP>
            else
                if isempty(strtrim(v)), v = '[]'; end
                [x,ok] = str2num(v); %#ok<ST2NM> Inf and [a b] are valid entries
                if ~ok || (isempty(x) && ~any(strcmp(f{k},{'numAperture','emissionWavelength','camBitdepth'}))), error('tfm3d:form','"%s" is not a number (%s).',v,f{k}); end
                c.(f{k}) = x;
            end
        end
    end
    function fillForm(c)
        f = fieldnames(c);
        for k=1:numel(f)
            if ~isfield(ctl,f{k}), continue; end
            u = ctl.(f{k}); v = c.(f{k});
            if strcmp(get(u,'Style'),'popupmenu'), set(u,'Value',find(cellfun(@(q) isequal(q,v),get(u,'UserData')),1));
            elseif ischar(v), set(u,'String',v); elseif isempty(v), set(u,'String',''); else, set(u,'String',mat2str(v)); end
        end
    end
    function say(s)
        if ~iscell(s), s = {s}; end
        if ishandle(stat), set(stat,'String',s); drawnow; end
        fprintf('%s\n',s{:});
    end
    function guard(f)
        % every button: show an error in the window instead of losing it
        set(fig,'Pointer','watch'); drawnow;
        try, f(); catch e
            say([{'STOPPED:'} strsplit(e.message,sprintf('\n'))]);
            for k=1:min(3,numel(e.stack)), fprintf(2,'  in %s, line %d\n',e.stack(k).name,e.stack(k).line); end
        end
        if ishandle(fig), set(fig,'Pointer','arrow'); end
    end

    % ---- actions
    function example(folder)
        if hasMovie(fig), error('tfm3d:gui','Press "New movie" first.'); end
        if nargin<1, folder = uigetdir(pwd,'Folder for the example images (about 35 MB)'); if isequal(folder,0), return; end, end
        folder = fullfile(folder,'TFM3D_example'); say('Making the virtual stacks, this can take a minute...');
        s = tfm3dSyntheticParams(); m = tfm3dMakeSynthetic(s,folder); mk = fullfile(folder,'cellMask.png'); imwrite(uint8(255*m.mask),mk);
        fillForm(struct('beadDir',fullfile(folder,'beads'),'refPath',fullfile(folder,'reference','ref.tif'),'cellDir',fullfile(folder,'cell'), ...
            'outDir',fullfile(folder,'results'),'maskPath',mk,'pixelSize',s.pixelSize*1000,'zStep',s.zStep*1000,'timeInterval',30, ...
            'psfSigma',s.psfSigma,'zUp',s.zUp,'YoungModulus',s.YoungModulus,'PoissonRatio',s.PoissonRatio,'gelThickness',s.gelThickness,'method','FastBEM'));
        say({'Example data ready (simulated images).','Now press "Check images" or "Run all steps".'});
    end
    function openMovie()
        [f,p] = uigetfile('*.mat','Open a MovieData (movieData.mat)'); if isequal(f,0), return; end
        keepMovie(fig,fullfile(p,f)); showMovie('Movie opened.');
    end
    function showMovie(txt)
        % the movie is now the source of images and metadata: show it, lock what it already has
        [c,locked] = movieSettings(fig); fillForm(c); set([ctl.beadDir ctl.cellDir ctl.outDir],'Enable','inactive','BackgroundColor',bg);
        for k=1:numel(locked), set(ctl.(locked{k}),'Enable','off'); end
        set(fig,'Name',['TFM3D - ' c.outDir]);
        if nargin, say({txt,'Check the bead and cell channel, the reference stack and the gel.','"Run all steps" repeats only the steps whose settings changed.'}); end
    end
    function newMovie()
        delete(fig); TFM3DGUI();
    end
    function estimate()
        c = readForm(); if isempty(c.numAperture) || isempty(c.emissionWavelength), error('tfm3d:gui','Enter the numerical aperture and the bead emission first.'); end
        v = tfm3dPsfSigma(c.numAperture,c.emissionWavelength); fillForm(struct('psfSigma',v));
        say(sprintf('Bead sigma estimated for widefield: %.2f um in xy, %.2f um in z. Measured values are better.',v));
    end
    function check()
        c = readForm(); say('Reading the images...'); [msg,info] = checkMovie(fig,c,true); showImages(ax,c,info); say(msg);
    end
    function run()
        c = readForm(); say(checkMovie(fig,c,false)); storeMovie(fig,c); showMovie();
        t0 = tic; f = runMovie(fig,@say);
        say({sprintf('Finished in %.0f s.',toc(t0)),['Results: ' f],'3D view: viewer3D/viewer.html (opens in the web browser).'});
    end
    function steps()
        c = readForm(); say(checkMovie(fig,c,false)); storeMovie(fig,c); showMovie(); showSteps(fig);
        say({'Step window opened. The settings button of a step shows all of its settings.','After changes there, reopen the movie here before using this window again.'});
    end
end
% ---- the movie is kept in the figure (appdata 'MD') and only handled by these functions
function keepMovie(fig,m)
if ischar(m), m = MovieData.load(m); end
if ~isa(m,'MovieData'), error('tfm3d:gui','This is not a MovieData.'); end
setappdata(fig,'MD',m);
end
function [c,locked] = movieSettings(fig)
[c,locked] = tfm3dProjectSettings(getappdata(fig,'MD'));
end
function [msg,info] = checkMovie(fig,c,findBeads)
[msg,info] = tfm3dCheckInput(c,findBeads,getappdata(fig,'MD'));
end
function storeMovie(fig,c)
setappdata(fig,'MD',tfm3dOpenProject(c,getappdata(fig,'MD')));
end
function v = hasMovie(fig)
v = ~isempty(getappdata(fig,'MD'));
end
function v = beadEmission(fig,label)
v = []; MD = getappdata(fig,'MD'); if ~isempty(label), v = MD.channels_(sscanf(label,'%d',1)).emissionWavelength_; end
end
function f = runMovie(fig,say)
MD = getappdata(fig,'MD'); f = fullfile(MD.outputDirectory_,'TFM3DPackage');
runTFM3DPackage(MD,@(i,n,s) say({sprintf('Step %d of %d: %s ...',i,n,s),'Details are in the Command Window. Ctrl+C there stops the run.'})); MD.save();
end
function showSteps(fig)
MD = getappdata(fig,'MD'); MD.packages_{MD.getPackageIndex('TFM3DPackage')}.GUI(MD);
end
function browse(u,kind,fig)
MD = getappdata(fig,'MD');
if ~isempty(MD) && strcmp(kind,'chan')          % channels of the movie instead of folders
    n = cell(1,numel(MD.channels_)); for k=1:numel(n), n{k} = tfm3dChannelLabel(MD,k); end
    [k,ok] = listdlg('ListString',[n {'(none)'}],'SelectionMode','single','ListSize',[420 140],'PromptString','Channel');
    if ok, n{end+1} = ''; set(u,'String',n{k}); end
    return;
elseif ~isempty(MD) && strcmp(kind,'dir'), error('tfm3d:gui','The folder belongs to the movie. Press "New movie" to choose another one.');
end
old = get(u,'String'); if isempty(old), old = pwd; end
switch kind
    case {'dir','chan'}, p = uigetdir(old); if ~isequal(p,0), set(u,'String',p); end
    case 'tif', [f,p] = uigetfile({'*.tif;*.tiff','TIFF stacks'},'Reference stack',old); if ~isequal(f,0), set(u,'String',fullfile(p,f)); end
    case 'img', [f,p] = uigetfile({'*.tif;*.tiff;*.png','Images'},'Cell mask',old); if ~isequal(f,0), set(u,'String',fullfile(p,f)); end
end
end
function showImages(ax,c,info)
% top view and side view: beads green, cell orange. In the side view the cell must be on top.
px = c.pixelSize/1000; dz = c.zStep/1000; B = info.beads; n = size(B);
x = ((1:n(2))-0.5)*px; yy = ((1:n(1))-0.5)*px; z = ((1:n(3))-0.5)*dz;
if c.zUp<0, B = B(:,:,end:-1:1); end
C = info.cell; if ~isempty(C) && c.zUp<0, C = C(:,:,end:-1:1); end
for q=1:2, delete(get(ax(q),'Children')); end
side = @(V) permute(max(V,[],1),[3 2 1]); 
if isempty(C), T = mix(max(B,[],3),[]); S = mix(side(B),[]); else, T = mix(max(B,[],3),max(C,[],3)); S = mix(side(B),side(C)); end
set(ax,'Visible','on');
image('Parent',ax(1),'XData',x([1 end]),'YData',yy([1 end]),'CData',T); set(ax(1),'YDir','reverse','DataAspectRatio',[1 1 1],'XLim',[0 n(2)*px],'YLim',[0 n(1)*px]);
title(ax(1),'Top view: beads green, cell orange'); ylabel(ax(1),'y (um)');
image('Parent',ax(2),'XData',x([1 end]),'YData',z([1 end]),'CData',S); set(ax(2),'YDir','normal','XLim',[0 n(2)*px],'YLim',[0 n(3)*dz]);
line([0 n(2)*px],[1 1]*info.surfaceZ,'Parent',ax(2),'Color','w','LineStyle','--');
title(ax(2),'Side view: the cell must be ABOVE the dashed gel surface'); xlabel(ax(2),'x (um)'); ylabel(ax(2),'z (um)');
end
function R = mix(b,c)
g = scale01(b); o = 0*g; if ~isempty(c), o = scale01(c); end
R = cat(3,min(1,o*0.95+0.2*g),min(1,g+0.55*o),min(1,0.45*g+0.1*o));
end
function v = scale01(v)
v = double(v); s = sort(v(:)); a = s(max(1,round(0.3*end))); b = s(max(1,round(0.998*end))); v = min(1,max(0,(v-a)/max(b-a,1)));
end
