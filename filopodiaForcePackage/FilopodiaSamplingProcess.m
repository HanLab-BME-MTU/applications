classdef FilopodiaSamplingProcess < DataProcessingProcess
    % Process 5. Per window per frame: sample reconstructed traction
    % (magnitude + axial/lateral via projection on the local tangent) and
    % talin-GFP intensity. Traction is read from the TFMPackage's
    % ForceFieldCalculationProcess output 'tMapUnshifted' (lccb convention).

    methods (Access = public)
        function obj = FilopodiaSamplingProcess(owner, varargin)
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
                super_args{2} = FilopodiaSamplingProcess.getName;
                super_args{3} = @sampleMovieFilopodia;
                if isempty(funParams)
                    funParams = FilopodiaSamplingProcess.getDefaultParams(owner, outputDir);
                end
                super_args{4} = funParams;
            end
            obj = obj@DataProcessingProcess(super_args{:});
        end

        function varargout = loadChannelOutput(obj, iChan, varargin)
            outputList = {'filoSamples'};
            ip = inputParser;
            ip.addRequired('iChan', @(x) isscalar(x) && obj.checkChanNum(x));
            ip.addParamValue('output', outputList, @(x) all(ismember(x, outputList)));
            ip.addParamValue('useCache', true, @islogical);
            ip.parse(iChan, varargin{:});
            output = ip.Results.output; if ischar(output), output = {output}; end
            s = cached.load(obj.outFilePaths_{1, iChan}, '-useCache', ip.Results.useCache, output{:});
            for k = 1:numel(output), varargout{k} = s.(output{k}); end %#ok<AGROW>
        end
    end


    methods (Access = public)
        function markSuccess(obj)
            % Mark process as successfully completed (for GUI status display).
            % success_ is SetAccess=protected so only subclass methods can set it.
            obj.success_ = true;
            obj.updated_ = true;
        end
    end

    methods (Static)
        function name = getName(), name = 'Filopodia Force / Intensity Sampling'; end
        function h = GUI(), h = @filopodiaSamplingProcessGUI; end

        function funParams = getDefaultParams(owner, varargin)
            ip = inputParser;
            ip.addRequired('owner', @(x) isa(x, 'MovieData'));
            ip.addOptional('outputDir', owner.outputDirectory_, @ischar);
            ip.parse(owner, varargin{:});
            outputDir = ip.Results.outputDir;

            funParams.OutputDirectory   = [outputDir filesep 'FilopodiaForcePackage' filesep 'FilopodiaSampling'];
            funParams.ChannelIndex      = 1;
            funParams.ClassProcessIndex = [];     % []->find FilopodiaClassificationProcess (P4)
            % cross-package traction source (TFMPackage)
            funParams.ForcePackageName  = 'TFMPackage';
            funParams.ForceProcessName  = 'ForceFieldCalculationProcess';
            % sampling
            funParams.ShaftSampleStep   = 3;       % px; arc-length step along shaft
            funParams.SampleRadius      = 1;       % px; local averaging radius for talin
            funParams.NormProfileN      = 50;      % # points for length-normalized shaft profile (tip=0 -> base=1)
            funParams.SampleStat        = 'mean';  % 'mean'|'median'|'max'
            funParams.BatchMode         = false;
            % cell-edge (lamellipodial) traction, filopodia excluded
            funParams.DoEdgeTraction       = true;
            funParams.EdgeBandWidth_nm     = 2000;  % band inside the cell boundary
            funParams.EdgeExcludeRadius_nm = 1000;  % around filopodia bases / shafts
            funParams.EdgeBgDist_nm        = 4000;  % traction QC: background ring, inner distance from the cell
            funParams.EdgeBgOuter_nm       = 10000; % outer distance
            funParams.EdgeBgBorderFrac     = 0.12;  % image border fraction never used as background
            % extending / stalled / retracting states (Filopodyan thresholds), edge dynamics
            funParams.DoStates             = true;
            funParams.StateVelThresh_nmps  = 32.5;  % nm/s
            funParams.StateSmooth_s        = 10;    % s; rolling mean of tip movement
            funParams.LocalEdgeRIn_nm      = 1000;  % adjacent-edge annulus around the base
            funParams.LocalEdgeROut_nm     = 3000;
            % tip force kinetics (build-up / hold / release)
            funParams.DoKinetics           = true;
            funParams.MinKineticsLifetime  = 15;    % frames (legacy; used only if MinKineticsLifetime_s is empty)
            funParams.MinKineticsLifetime_s = 40;   % seconds (>= 10 frames always)
            funParams.AnalysisFrames       = [];    % frames to analyze (e.g. 1:36); [] = all. P5 and P6 both use it
            funParams.AnalysisRegionMask   = '';    % mask image path (nonzero = analyze); filopodia kept by median base position
            funParams.KineticsMaxDt_s      = 4;     % s; skip kinetics for movies sampled slower than this
            funParams.KineticsMaxLag       = 10;    % frames; talin-force cross-correlation
        end
    end
end
