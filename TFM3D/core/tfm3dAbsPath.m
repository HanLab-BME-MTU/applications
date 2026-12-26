function f = tfm3dAbsPath(f)
%TFM3DABSPATH  Absolute path of a file or folder name.
if isempty(regexp(f,'^([A-Za-z]:|[\\/])','once')), f=fullfile(pwd,f); end
end
