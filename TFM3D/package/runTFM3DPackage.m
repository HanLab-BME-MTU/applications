function runTFM3DPackage(MD)
%RUNTFM3DPACKAGE  Run all steps whose settings or inputs changed (no GUI).
if ischar(MD), MD = MovieData.load(MD); end
pkg = MD.packages_{MD.getPackageIndex('TFM3DPackage')}; again = false;
for i=1:numel(pkg.processes_)
    pr = pkg.processes_{i}; if isempty(pr), continue; end
    if again || ~pr.success_ || pr.procChanged_ || ~pr.updated_, fprintf('--- %s\n',pr.getName()); pr.run(); again = true; end
end
end
