classdef StrainEnergyCalculation3DProcess < TFM3DProcess
    % Total shear and normal force, net force and strain energy per time point.
    % Step of TFM3DPackage. The work is done by calculateMovieStrainEnergy3D.
    methods
        function obj = StrainEnergyCalculation3DProcess(owner,varargin)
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
                    funParams = StrainEnergyCalculation3DProcess.getDefaultParams(owner,ip.Results.outputDir);
                end
                super_args = {owner,StrainEnergyCalculation3DProcess.getName(),@calculateMovieStrainEnergy3D,funParams};
            end
            obj = obj@TFM3DProcess(super_args{:});
        end
        function varargout = loadChannelOutput(obj,varargin)
            % loadChannelOutput(...,'output',name), name = summary
            varargout{1} = obj.loadOutput({'summary'},varargin{:});
        end
    end
    methods (Static)
        function name = getName()
            name = 'Strain Energy Calculation 3D';
        end
        function h = GUI()
            h = @tfm3dProcessGUI;
        end
        function funParams = getDefaultParams(owner,varargin)
            outputDir = owner.outputDirectory_;
            if ~isempty(varargin), outputDir = varargin{1}; end
            d = tfm3dDefaultParams(); %#ok<NASGU>
            funParams.OutputDirectory = [outputDir filesep 'TFM3DPackage' filesep 'strainEnergy3D'];
            funParams.exportCSV = true;
        end
        function defs = getParamLabels()
            % name and label of the parameters shown in the settings window
            defs = {'exportCSV','Write a CSV table'};
        end
    end
end
