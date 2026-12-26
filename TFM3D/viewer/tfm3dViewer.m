function file = tfm3dViewer(out,vols,file,varargin)
%TFM3DVIEWER  Interactive 3D view of a 2.5D TFM result, as one HTML file.
%
% file = tfm3dViewer(out,vols,file)          writes the file
% file = tfm3dViewer(...,'open',true)        and opens it in the web browser
%   out   result of tfm3dRun (or the struct built by the package)
%   vols  struct, every field optional:  .beads {t} (y,x,z)   .cell {t}   .ref
%   options: 'title', 'dt' (s between time points), 'maxVoxels' ([x y z] per
%            volume, larger stacks are reduced; default [192 192 64])
%
% The file contains the data and the WebGL renderer. It needs no internet, no
% MATLAB and no installation, so it can be sent to a collaborator as it is.
% In MATLAB it can also be shown inside a uifigure:  uihtml(fig,'HTMLSource',file)
o=struct('open',false,'title','TFM3D result','dt',[],'maxVoxels',[192 192 64]);
for i=1:2:numel(varargin), o.(varargin{i})=varargin{i+1}; end
if nargin<2||isempty(vols), vols=struct(); end
p=out.params; nT=numel(out.force); r=out.force(1); ny=numel(r.y); nx=numel(r.x);
% ---- fields on a common grid (all frames share the grid of frame 1)
T=zeros(nx*ny*3,nT); U=T; [X,Y]=meshgrid(r.x,r.y); sm=cell(1,nT);
for t=1:nT
    f=out.force(t); a=f.t; b=f.uSurf;
    if ~isequal(f.x,r.x)||~isequal(f.y,r.y), a=regrid(f,a,X,Y); b=regrid(f,b,X,Y); end
    a=permute(a,[2 1 3]); b=permute(b,[2 1 3]); T(:,t)=a(:); U(:,t)=b(:);
    s=f.summary; sm{t}=sprintf('{"shear":%.5g,"up":%.5g,"down":%.5g,"energy":%.5g,"maxShear":%.5g,"maxNormal":%.5g}', ...
        s.shearForce,s.upForce,s.downForce,s.strainEnergy,s.maxShear,s.maxNormal);
end
B=[]; off=0; z0=out.beads.surfaceZ;
for t=1:nT, d=out.displ(t); B=[B; d.pos(:,1:2) d.pos(:,3)-z0 d.vec]; off(end+1)=size(B,1); end %#ok<AGROW>
% ---- volumes
nm={'beads','ref','cell'}; id={'dBeads','dRef','dCell'}; sz=[]; dat={'','',''};
for q=1:3
    if ~isfield(vols,nm{q})||isempty(vols.(nm{q})), continue; end
    v=vols.(nm{q}); if ~iscell(v), v={v}; end
    if strcmp(nm{q},'cell'), pc=[0.30 0.999]; else, pc=[0.50 0.9995]; end
    s=sort(double(v{end}(1:7:end))); lo=s(ceil(pc(1)*numel(s))); hi=max(lo+1,s(ceil(pc(2)*numel(s))));
    full=size(v{1}); W=[]; 
    for t=1:numel(v), w=double(v{t});
        if ~strcmp(nm{q},'ref') && isfield(out,'drift') && size(out.drift,1)>=t   % undo the stage drift
            k=round(out.drift(t,:)./[p.pixelSize p.pixelSize p.zStep]).*[1 1 p.zUp]; w=circshift(w,-k([2 1 3]));
        end
        w=shrink(w,o.maxVoxels,strcmp(nm{q},'cell')); 
        if p.zUp<0, w=w(:,:,end:-1:1); end
        w=uint8(255*min(1,max(0,(w-lo)/(hi-lo)))); sz=size(w); w=permute(w,[2 1 3]); W=[W; w(:)]; end %#ok<AGROW>
    dat{q}=b64(W);
end
if isempty(sz), vj='{"nx":1,"ny":1,"nz":1,"z0":-3,"z1":6,"beads":false,"ref":false,"cell":false}'; bx=[max(r.x)+r.dx max(r.y)+r.dx];
else
    vj=sprintf('{"nx":%d,"ny":%d,"nz":%d,"z0":%.5g,"z1":%.5g,"beads":%s,"ref":%s,"cell":%s}',sz(2),sz(1),sz(3), ...
        -z0,full(3)*p.zStep-z0,tf(dat{1}),tf(dat{2}),tf(dat{3})); bx=[full(2) full(1)]*p.pixelSize;
end
dt='null'; if ~isempty(o.dt), dt=sprintf('%g',o.dt); end
meta=sprintf('{"title":"%s","nFrames":%d,"dt":%s,"box":{"x":%.5g,"y":%.5g},"grid":{"nx":%d,"ny":%d,"dx":%.6g,"x0":%.6g,"y0":%.6g},"vol":%s,"beadOffsets":[%s],"summary":[%s]}', ...
    regexprep(o.title,'["\\<]',' '),nT,dt,bx,nx,ny,r.dx,r.x(1),r.y(1),vj,strjoin(arrayfun(@(k)sprintf('%d',k),off,'UniformOutput',false),','),strjoin(sm,','));
S={'meta','application/json',meta; 'dT','text/plain',b64(single(T(:))); 'dU','text/plain',b64(single(U(:))); 'dVec','text/plain',b64(single(reshape(B',[],1)))};
for q=1:3, if ~isempty(dat{q}), S(end+1,:)={id{q},'text/plain',dat{q}}; end, end %#ok<AGROW>
here=fileparts(mfilename('fullpath')); tp=getBytes(fullfile(here,'viewer_template.html'));   % bytes, no re-encoding
js=[getBytes(threeFile(here)) uint8(sprintf('\n')) getBytes(fullfile(here,'tfm3dViewer.js'))];
js=uint8(strrep(char(js),'</script','<\/script'));                                       % must not end the script tag
mj='/*BUNDLE*/'; k=strfind(char(tp),mj); k=k(1); tp=[tp(1:k-1) js tp(k+numel(mj):end)];
 mk='<!--TFM3D_DATA-->'; k=strfind(char(tp),mk); k=k(1);
fid=fopen(file,'w'); if fid<0, error('tfm3d:viewer','Cannot write %s',file); end
raw=@(s) fwrite(fid,unicode2native(s,'UTF-8'),'uint8');
fwrite(fid,tp(1:k-1),'uint8');
for q=1:size(S,1), raw(sprintf('<script id="%s" type="%s">',S{q,1},S{q,2})); raw(S{q,3}); raw(sprintf('</script>\n')); end
fwrite(fid,tp(k+numel(mk):end),'uint8'); fclose(fid);
if o.open
    if exist('OCTAVE_VERSION','builtin'), disp(['Open in a browser: ' file]);
    else, web(['file:///' strrep(strrep(tfm3dAbsPath(file),'\','/'),' ','%20')],'-browser'); end
end
end
function b=getBytes(f)
h=fopen(f,'r'); if h<0, error('tfm3d:viewer','Cannot read %s',f); end
b=fread(h,[1 inf],'uint8=>uint8'); fclose(h);
end
function f=threeFile(here)
% three.js from the lab repository "extern": on the path, or next to "applications"
n='three.iife.min.js'; f=fullfile(here,'..','..','..','extern','threejs',n); if exist(f,'file'), return; end
f=which(n); if isempty(f), error('tfm3d:viewer','threejs/%s not found. Update the lab repository "extern" and add it to the path.',n); end
end
function s=tf(d), if isempty(d), s='false'; else, s='true'; end, end
function b=regrid(f,a,X,Y)
b=zeros([size(X) 3]); for c=1:3, b(:,:,c)=interp2(f.x,f.y,a(:,:,c),X,Y,'linear',0); end
end
function w=shrink(v,m,avg)
% block reduction: maximum for beads (they stay visible), mean for the cell
k=max(1,ceil(size(v)./m([2 1 3]))); w=v;
for d=1:3
    if k(d)==1, continue; end
    n=ceil(size(w,d)/k(d)); c=cell(1,n); ix={':',':',':'};
    for i=1:n, ix{d}=(i-1)*k(d)+1:min(i*k(d),size(w,d)); if avg, c{i}=mean(w(ix{:}),d); else, c{i}=max(w(ix{:}),[],d); end, end
    w=cat(d,c{:});
end
end
function s=b64(x)
if exist('OCTAVE_VERSION','builtin'), s=oct64(x); else, s=matlab.net.base64encode(typecast(x(:),'uint8')); end
s=char(s(:)');
end
function s=oct64(x)
b=double(typecast(x(:),'uint8')); n=numel(b); b(end+1:3*ceil(n/3))=0; b=reshape(b,3,[]); v=b(1,:)*65536+b(2,:)*256+b(3,:);
c=['A':'Z' 'a':'z' '0':'9' '+/']; s=c([floor(v/262144);mod(floor(v/4096),64);mod(floor(v/64),64);mod(v,64)]+1); s=s(:)';
r=mod(-n,3); if r, s(end-r+1:end)='='; end
end
