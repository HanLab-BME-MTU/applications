classdef DisplacementFieldCalculation3DProcess < TFM3DProcess
    % Detects beads in the reference and tracks them in 3D (volume correlation).
    % Step of TFM3DPackage. The work is done by calculateMovieDisplacementField3D.
    methods
        function obj = DisplacementFieldCalculation3DProcess(owner,varargin)
            if nargin == 0
                super_args = {};
            else
                ip = inputParser;
                ip.addRequired('owner',@(x) isa(x,'MovieData'));
                ip.addOptional('outputDir',owner.outputDirectory_,@ischar);
                ip.addOptional('funParams',[],@(x) isempty(x)||isstruct(x));
                ip.parse(owner,varargin{:});
                funParams = ip.Results.funParams;
                if isempty(funParams)
                    funParams = DisplacementFieldCalculation3DProcess.getDefaultParams(owner,ip.Results.outputDir);
                end
                super_args = {owner,DisplacementFieldCalculation3DProcess.getName(),@calculateMovieDisplacementField3D,funParams};
            end
            obj = obj@TFM3DProcess(super_args{:});
        end
        function varargout = loadChannelOutput(obj,varargin)
            % loadChannelOutput(...,'output',name), name = displField, beads
            varargout{1} = obj.loadOutput({'displField','beads'},varargin{:});
        end
    end
    methods (Static)
        function name = getName()
            name = 'Displacement Field Calculation 3D';
        end
        function h = GUI()
            h = @tfm3dProcessGUI;
        end
        function funParams = getDefaultParams(owner,varargin)
            outputDir = owner.outputDirectory_;
            if ~isempty(varargin), outputDir = varargin{1}; end
            d = tfm3dDefaultParams(); %#ok<NASGU>
            funParams.OutputDirectory = [outputDir filesep 'TFM3DPackage' filesep 'displacementField3D'];
            funParams.zUp = d.zUp;
            funParams.psfSigma = d.psfSigma;
            funParams.detectK = d.detectK;
            funParams.minBeadDist = d.minBeadDist;
            funParams.templateSize = d.templateSize;
            funParams.refineSize = d.refineSize;
            funParams.nPasses = d.nPasses;
            funParams.initSearch = d.initSearch;
            funParams.maxSearch = d.maxSearch;
            funParams.sigCrit = d.sigCrit;
            funParams.minScore = d.minScore;
            funParams.surfaceZ = d.surfaceZ;
            funParams.maxBeadDepth = d.maxBeadDepth;
        end
        function defs = getParamLabels()
            % name and label of the parameters shown in the settings window
            defs = {'zUp','Slice order: 1 = last slice is on the cell side, -1 = on the glass side'; ...
                'psfSigma','Bead sigma [xy z] (um)'; ...
                'detectK','Detection threshold (robust SD)'; ...
                'minBeadDist','Minimum bead distance (um)'; ...
                'templateSize','Correlation box [x y z] (um)'; ...
                'refineSize','Subpixel fit box [x y z] (um), [] = off'; ...
                'nPasses','Extra passes for large strain, 0 = off'; ...
                'initSearch','First search radius [x y z] (um)'; ...
                'maxSearch','Largest search radius [x y z] (um)'; ...
                'sigCrit','Largest 2nd/1st peak ratio'; ...
                'minScore','Smallest correlation'; ...
                'surfaceZ','Gel surface height (um), [] = from beads'; ...
                'maxBeadDepth','Use beads down to this depth (um)'};
        end
    end
end
