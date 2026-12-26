classdef ForceFieldCalculation3DProcess < TFM3DProcess
    % Three-component traction by Fourier inversion (FTTC) or boundary elements (FastBEM).
    % Step of TFM3DPackage. The work is done by calculateMovieForceField3D.
    methods
        function obj = ForceFieldCalculation3DProcess(owner,varargin)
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
                    funParams = ForceFieldCalculation3DProcess.getDefaultParams(owner,ip.Results.outputDir);
                end
                super_args = {owner,ForceFieldCalculation3DProcess.getName(),@calculateMovieForceField3D,funParams};
            end
            obj = obj@TFM3DProcess(super_args{:});
        end
        function varargout = loadChannelOutput(obj,varargin)
            % loadChannelOutput(...,'output',name), name = forceField
            varargout{1} = obj.loadOutput({'forceField'},varargin{:});
        end
    end
    methods (Static)
        function name = getName()
            name = 'Force Field Calculation 3D';
        end
        function h = GUI()
            h = @tfm3dProcessGUI;
        end
        function funParams = getDefaultParams(owner,varargin)
            outputDir = owner.outputDirectory_;
            if ~isempty(varargin), outputDir = varargin{1}; end
            d = tfm3dDefaultParams(); %#ok<NASGU>
            funParams.OutputDirectory = [outputDir filesep 'TFM3DPackage' filesep 'forceField3D'];
            funParams.YoungModulus = d.YoungModulus;
            funParams.PoissonRatio = d.PoissonRatio;
            funParams.gelThickness = d.gelThickness;
            funParams.method = d.method;
            funParams.solMethodBEM = d.solMethodBEM;
            funParams.components = d.components;
            funParams.regMethod = d.regMethod;
            funParams.regParam = d.regParam;
            funParams.gridSpacing = d.gridSpacing;
            funParams.zWeight = d.zWeight;
            funParams.maskPath = '';
            funParams.forceMaskMargin = d.forceMaskMargin;
        end
        function defs = getParamLabels()
            % name and label of the parameters shown in the settings window
            defs = {'YoungModulus','Young''s modulus (Pa)'; ...
                'PoissonRatio','Poisson''s ratio'; ...
                'gelThickness','Gel thickness (um), Inf = half-space'; ...
                'method','Method: FTTC or FastBEM'; ...
                'solMethodBEM','BEM solution: QR (L2) or 1NormReg (L1)'; ...
                'components','Components: xyz or xy (shear only)'; ...
                'regMethod','Regularisation: CV, Lcurve, Bayes or fixed'; ...
                'regParam','Fixed regularisation parameter (um^2)'; ...
                'gridSpacing','Grid spacing (um), [] = bead distance'; ...
                'zWeight','Weight of z displacement, [] = from noise'; ...
                'maskPath','Cell mask image for BEM (TIFF/PNG, optional)'; ...
                'forceMaskMargin','Margin around the mask (um)'};
        end
    end
end
