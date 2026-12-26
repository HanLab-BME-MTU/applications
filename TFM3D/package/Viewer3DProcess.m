classdef Viewer3DProcess < TFM3DProcess
    % Writes one self-contained HTML file with the interactive 3D view.
    % Step of TFM3DPackage. The work is done by createMovieViewer3D.
    methods
        function obj = Viewer3DProcess(owner,varargin)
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
                    funParams = Viewer3DProcess.getDefaultParams(owner,ip.Results.outputDir);
                end
                super_args = {owner,Viewer3DProcess.getName(),@createMovieViewer3D,funParams};
            end
            obj = obj@TFM3DProcess(super_args{:});
        end
        function h = resultDisplay(obj)
            % "Result" button of the package GUI: open the viewer
            h = []; f = tfm3dAbsPath(obj.outFilePaths_{1});
            web(['file:///' strrep(strrep(f,'\','/'),' ','%20')],'-browser');
        end
    end
    methods (Static)
        function name = getName()
            name = '3D Viewer';
        end
        function h = GUI()
            h = @tfm3dProcessGUI;
        end
        function funParams = getDefaultParams(owner,varargin)
            outputDir = owner.outputDirectory_;
            if ~isempty(varargin), outputDir = varargin{1}; end
            d = tfm3dDefaultParams(); %#ok<NASGU>
            funParams.OutputDirectory = [outputDir filesep 'TFM3DPackage' filesep 'viewer3D'];
            funParams.cellChannel = 0;
            funParams.showBeads = true;
            funParams.maxVoxels = [192 192 64];
            funParams.exportVTK = false;
            funParams.openViewer = true;
        end
        function defs = getParamLabels()
            % name and label of the parameters shown in the settings window
            defs = {'cellChannel','Cell channel, 0 = none'; ...
                'showBeads','Include the bead stacks'; ...
                'maxVoxels','Largest volume in the viewer [x y z]'; ...
                'exportVTK','Also write VTK files for ParaView'; ...
                'openViewer','Open the viewer when finished'};
        end
    end
end
