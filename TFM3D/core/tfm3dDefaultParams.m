function p = tfm3dDefaultParams()
%TFM3DDEFAULTPARAMS  All parameters of the 2.5D pipeline, with units.
% --- acquisition -------------------------------------------------------
p.pixelSize   = 0.16;     % um, x and y
p.zStep       = 0.30;     % um between slices
p.zUp         = 1;        % +1: slice number increases toward the cell; -1: toward the glass
% --- gel ---------------------------------------------------------------
p.YoungModulus= 5000;     % Pa
p.PoissonRatio= 0.45;
p.gelThickness= Inf;      % um, bonded to glass. Inf = Boussinesq half-space
p.surfaceZ    = [];       % um, z of the relaxed gel surface; [] = estimated from the beads
p.maxBeadDepth= 3;        % um, beads deeper than this below the surface are not used
% --- 1 registration ----------------------------------------------------
p.maxDrift    = [6 6 3];  % um, search range of the stage drift [x y z]
% --- 2 bead detection and tracking -------------------------------------
p.psfSigma    = [0.16 0.45]; % um, Gaussian sigma of a bead image [xy z]
p.detectK     = 6;        % detection threshold, in robust standard deviations
p.minBeadDist = 0.5;      % um, minimum distance between tracked beads
p.templateSize= [2.4 2.4 3.0];   % um, full size of the correlation box [x y z]
p.refineSize  = [1.4 1.4 2.2];   % um, box of the subpixel fit with local strain; [] = off
p.nPasses     = 4;        % extra passes, deformation predicted from the neighbours; 0 = off
p.initSearch  = [0.8 0.8 0.9];   % um, first search radius; doubled until significant
p.maxSearch   = [3.2 3.2 2.4];   % um, largest search radius
p.sigCrit     = 0.8;      % 2nd peak / 1st peak must be below this
p.minScore    = 0.4;      % smallest accepted correlation
% --- 3 displacement correction -----------------------------------------
p.outlierThreshold = 3;   % normalised median test
p.nNeighbors  = 10;
p.retrack     = true;     % re-track rejected beads starting from the neighbours' median
p.restMode    = 'border'; % residual rigid shift: 'border' | 'mean' (as 2D package) | 'none'
% --- 4 force -----------------------------------------------------------
p.method      = 'FTTC';   % 'FTTC' | 'FastBEM'
p.solMethodBEM= 'QR';     % 'QR' (L2) | '1NormReg' (L1), names as in the 2D package
p.components  = 'xyz';    % 'xyz' | 'xy' (shear only)
p.regMethod   = 'CV';     % 'CV' (leave beads out) | 'Lcurve' (as 2D package) | 'Bayes' | 'fixed' (regParam)
p.regParam    = 0.1;      % um^2, for 'fixed' (traction normalised by E)
p.gridSpacing = [];       % um, [] = from bead density (FastBEM: and depth)
p.zWeight     = [];       % sigma_xy/sigma_z of the tracking noise; [] = measured at the border
p.forceMask   = [];       % (y,x) logical image: BEM nodes only inside it (dilated), [] = everywhere
p.forceMaskMargin = 2;    % um
p.verbose     = true;
end
