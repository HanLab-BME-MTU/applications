classdef FilopodiaCellMotionProcess < DataProcessingProcess
    % Process 7. Whole-cell motion from the P1 body masks: area over time,
    % edge velocity around the boundary (sector x time map), and detection of
    % global cell-body contraction episodes (most of the perimeter retracting
    % while the area falls without recovery), as opposed to local edge
    % retraction/protrusion cycles. Output: cellMotion.mat (+ CSV, figure).

    methods (Access = public)
        function obj = FilopodiaCellMotionProcess(owner, varargin)
            if nargin == 0
                super_args = {};
            else
                ip = inputParser;
                ip.addRequired('owner', @(x) isa(x, 'MovieData'));
                ip.addOptional('outputDir', owner.outputDirectory_, @ischar);
                ip.addOptional('funParams', [], @isstruct);
                ip.parse(owner, varargin{:});
                outputDir = ip.Results.outputDir;
                funParams = ip.Results.funParams;

                super_args{1} = owner;
                super_args{2} = FilopodiaCellMotionProcess.getName;
                super_args{3} = @analyzeMovieCellMotion;
                if isempty(funParams)
                    funParams = FilopodiaCellMotionProcess.getDefaultParams(owner, outputDir);
                end
                super_args{4} = funParams;
            end
            obj = obj@DataProcessingProcess(super_args{:});
        end

        function varargout = loadChannelOutput(obj, iChan, varargin)
            outputList = {'cellMotion'};
            ip = inputParser;
            ip.addRequired('iChan', @(x) isscalar(x) && obj.checkChanNum(x));
            ip.addParamValue('output', outputList, @(x) all(ismember(x, outputList)));
            ip.addParamValue('useCache', true, @islogical);
            ip.parse(iChan, varargin{:});
            output = ip.Results.output; if ischar(output), output = {output}; end
            s = cached.load(obj.outFilePaths_{1, iChan}, '-useCache', ip.Results.useCache, output{:});
            for k = 1:numel(output), varargout{k} = s.(output{k}); end %#ok<AGROW>
        end

        function markSuccess(obj)
            obj.success_ = true;
            obj.updated_ = true;
        end
    end

    methods (Static)
        function name = getName(), name = 'Filopodia Cell Motion'; end
        function h = GUI(), h = @noSettingsProcessGUI; end

        function funParams = getDefaultParams(owner, varargin)
            ip = inputParser;
            ip.addRequired('owner', @(x) isa(x, 'MovieData'));
            ip.addOptional('outputDir', owner.outputDirectory_, @ischar);
            ip.parse(owner, varargin{:});
            outputDir = ip.Results.outputDir;

            funParams.OutputDirectory   = [outputDir filesep 'FilopodiaForcePackage' filesep 'FilopodiaCellMotion'];
            funParams.ChannelIndex      = 1;
            funParams.SegProcessIndex   = [];    % []->find FilopodiaSegmentationProcess (P1)
            funParams.VelHalfWindow_s   = 5;     % edge velocity from mask at t-w and t+w
            funParams.EdgeVelThresh_nmps = 5;    % |v| above this = protruding / retracting
            funParams.NSectors          = 36;    % angular sectors about the mean centroid
            funParams.AreaSmooth_s      = 30;    % moving mean on the area trace
            funParams.ContractWindow_s  = 60;    % window for the area-rate and retraction tests
            funParams.ContractRate_pctPerMin = 1.5; % area must shrink at least this fast (% of area per min)
            funParams.ContractNetRetr   = 0.1;   % and retracting minus protruding perimeter fraction >= this
            funParams.MinEpisode_s      = 60;    % shortest contraction episode kept
            funParams.ContractAreaDrop  = 0.05;  % episode must lose at least this fraction of the area
            funParams.NoRecoveryFrac    = 0.5;   % episode is "no recovery" if < this fraction of the drop comes back
            funParams.MakeFigures       = true;
        end
    end
end
