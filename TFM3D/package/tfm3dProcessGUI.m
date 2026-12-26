function varargout = tfm3dProcessGUI(varargin)
%TFM3DPROCESSGUI  Settings window shared by all TFM3D steps.
% Called by packageGUI as tfm3dProcessGUI('mainFig',fig,procID). The fields come
% from getParamLabels of the process class. Values are MATLAB expressions.
mainFig = varargin{2}; id = varargin{3}; ud = get(mainFig,'UserData'); pkg = ud.crtPackage; MD = pkg.getOwner();
cls = pkg.getProcessClassNames(id); cls = cls{1}; proc = pkg.processes_{id};
if isempty(proc), c = pkg.getDefaultProcessConstructors(id); proc = c{1}(MD,MD.outputDirectory_); end
fp = proc.funParams_; defs = feval(str2func(['@() ' cls '.getParamLabels()'])); n = size(defs,1); H = n*32+70;
fig = figure('Name',[proc.getName() ' - settings'],'NumberTitle','off','MenuBar','none','ToolBar','none','Resize','off','Position',[200 200 660 H]);
ctl = cell(1,n);
for k=1:n
    y = H-32*k-8; v = fp.(defs{k,1});
    uicontrol(fig,'Style','text','String',defs{k,2},'HorizontalAlignment','left','Position',[14 y-4 340 22]);
    if islogical(v), ctl{k} = uicontrol(fig,'Style','checkbox','Value',v,'Position',[360 y 30 24]);
    elseif ischar(v), ctl{k} = uicontrol(fig,'Style','edit','String',v,'HorizontalAlignment','left','Position',[360 y 220 24]);
    else, ctl{k} = uicontrol(fig,'Style','edit','String',mat2str(v),'HorizontalAlignment','left','Position',[360 y 220 24]); end
    if ~isempty(regexp(defs{k,1},'Path$','once'))
        uicontrol(fig,'String','...','Position',[586 y 34 24],'Callback',@(~,~) pick(ctl{k}));
    end
end
uicontrol(fig,'String','Apply','Position',[440 14 90 28],'Callback',@(~,~) apply());
uicontrol(fig,'String','Cancel','Position',[540 14 90 28],'Callback',@(~,~) delete(fig));
if nargout, varargout{1} = fig; end
    function apply()
        for q=1:n
            old = fp.(defs{q,1});
            if islogical(old), fp.(defs{q,1}) = logical(get(ctl{q},'Value'));
            elseif ischar(old), fp.(defs{q,1}) = strtrim(get(ctl{q},'String'));
            else
                [x,ok] = str2num(get(ctl{q},'String')); %#ok<ST2NM> [] and Inf are valid entries
                if ~ok, errordlg(['Not a number: ' defs{q,2}]); return; end
                fp.(defs{q,1}) = x;
            end
        end
        if isempty(pkg.processes_{id}), MD.addProcess(proc); pkg.setProcess(id,proc); end
        proc.setPara(fp); MD.save();
        packageGUI_RefreshFcn(guidata(mainFig),'refresh');
        if ishandle(fig), delete(fig); end
    end
end
function pick(c)
[f,d] = uigetfile({'*.tif;*.tiff;*.png','Images'}); if ~isequal(f,0), set(c,'String',fullfile(d,f)); end
end
