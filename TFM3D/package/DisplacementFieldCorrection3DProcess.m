classdef DisplacementFieldCorrection3DProcess < TFM3DProcess
    % Rejects outliers, re-tracks them from their neighbours and removes the residual rigid shift.
    % Step of TFM3DPackage. The work is done by correctMovieDisplacementField3D.
    methods
        function obj = DisplacementFieldCorrection3DProcess(owner,varargin)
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
                    funParams = DisplacementFieldCorrection3DProcess.getDefaultParams(owner,ip.Results.outputDir);
                end
                super_args = {owner,DisplacementFieldCorrection3DProcess.getName(),@correctMovieDisplacementField3D,funParams};
            end
            obj = obj@TFM3DProcess(super_args{:});
        end
        function varargout = loadChannelOutput(obj,varargin)
            % loadChannelOutput(...,'output',name), name = displField
            varargout{1} = obj.loadOutput({'displField'},varargin{:});
        end
    end
    methods (Static)
        function name = getName()
            name = 'Displacement Field Correction 3D';
        end
        function h = GUI()
            h = @tfm3dProcessGUI;
        end
        function funParams = getDefaultParams(owner,varargin)
            outputDir = owner.outputDirectory_;
            if ~isempty(varargin), outputDir = varargin{1}; end
            d = tfm3dDefaultParams(); %#ok<NASGU>
            funParams.OutputDirectory = [outputDir filesep 'TFM3DPackage' filesep 'correctedDisplacementField3D'];
            funParams.outlierThreshold = d.outlierThreshold;
            funParams.nNeighbors = d.nNeighbors;
            funParams.retrack = d.retrack;
            funParams.restMode = d.restMode;
        end
        function defs = getParamLabels()
            % name and label of the parameters shown in the settings window
            defs = {'outlierThreshold','Outlier threshold (normalised median test)'; ...
                'nNeighbors','Neighbours in the test'; ...
                'retrack','Re-track rejected beads'; ...
                'restMode','Residual shift: border, mean or none'};
        end
    end
end
