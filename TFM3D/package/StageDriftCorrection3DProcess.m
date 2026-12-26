classdef StageDriftCorrection3DProcess < TFM3DProcess
    % Rigid 3D registration of every time point to the relaxed reference stack.
    % Step of TFM3DPackage. The work is done by correctMovieStageDrift3D.
    methods
        function obj = StageDriftCorrection3DProcess(owner,varargin)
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
                    funParams = StageDriftCorrection3DProcess.getDefaultParams(owner,ip.Results.outputDir);
                end
                super_args = {owner,StageDriftCorrection3DProcess.getName(),@correctMovieStageDrift3D,funParams};
            end
            obj = obj@TFM3DProcess(super_args{:});
        end
        function varargout = loadChannelOutput(obj,varargin)
            % loadChannelOutput(...,'output',name), name = drift, score
            varargout{1} = obj.loadOutput({'drift','score'},varargin{:});
        end
    end
    methods (Static)
        function name = getName()
            name = 'Stage Drift Correction 3D';
        end
        function h = GUI()
            h = @tfm3dProcessGUI;
        end
        function funParams = getDefaultParams(owner,varargin)
            outputDir = owner.outputDirectory_;
            if ~isempty(varargin), outputDir = varargin{1}; end
            d = tfm3dDefaultParams(); %#ok<NASGU>
            funParams.OutputDirectory = [outputDir filesep 'TFM3DPackage' filesep 'registration3D'];
            funParams.ChannelIndex = 1;
            funParams.referenceFramePath = '';
            funParams.maxDrift = d.maxDrift;
        end
        function defs = getParamLabels()
            % name and label of the parameters shown in the settings window
            defs = {'ChannelIndex','Bead channel'; ...
                'referenceFramePath','Reference stack (multi-page TIFF of relaxed beads)'; ...
                'maxDrift','Largest drift [x y z] (um)'};
        end
    end
end
