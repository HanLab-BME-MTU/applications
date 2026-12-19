classdef FilopodiaClassificationProcess < DataProcessingProcess
    % Process 4. Assemble filopodia from tracked tip adhesions by tracing each
    % shaft from the tip to the body along the steerable ridge orientation.
    % The trace endpoint on the body is the base; shaft arc length is the
    % filopodium length L(t). Tracks whose shaft does not reach the body often
    % enough (background blobs) are rejected. No ridge-mask skeletons are used,
    % so per-frame tips are stable (they are tracked intensity blobs).

    methods (Access = public)
        function obj = FilopodiaClassificationProcess(owner, varargin)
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
                super_args{2} = FilopodiaClassificationProcess.getName;
                super_args{3} = @classifyMovieFilopodia;
                if isempty(funParams)
                    funParams = FilopodiaClassificationProcess.getDefaultParams(owner, outputDir);
                end
                super_args{4} = funParams;
            end
            obj = obj@DataProcessingProcess(super_args{:});
        end

        function varargout = loadChannelOutput(obj, iChan, varargin)
            outputList = {'filopodia', 'tipTracks', 'tipPos', 'basePos', 'shaftPos', 'shaftLines', 'roleByTrack'};
            ip = inputParser;
            ip.addRequired('iChan', @(x) isscalar(x) && obj.checkChanNum(x));
            ip.addOptional('iFrame', [], @(x) isempty(x) || all(obj.checkFrameNum(x)));
            ip.addParamValue('useCache', true, @islogical);
            ip.addParamValue('iZ', [], @(x) isempty(x) || ismember(x,1:obj.owner_.zSize_));
            ip.addParamValue('output', 'tipPos', @(x) all(ismember(x, outputList)));
            ip.parse(iChan, varargin{:});
            output = ip.Results.output; iFrame = ip.Results.iFrame;
            if ischar(output), output = {output}; end
            if isempty(iFrame), iFrame = 1; end
            s = cached.load(obj.outFilePaths_{1, iChan}, '-useCache', ip.Results.useCache);

            varargout = cell(numel(output), 1);
            for i = 1:numel(output)
                switch output{i}
                    case 'filopodia',   varargout{i} = s.filopodia;
                    case 'tipTracks'
                        tf = s.tipTracks;
                        if ~isempty(tf) && ~isempty(ip.Results.iFrame)
                            sel = getTrackSEL(tf);
                            valid = (iFrame >= sel(:,1) & iFrame <= sel(:,2));
                            [tf(~valid).tracksCoordAmpCG] = deal([]);
                            nC = (iFrame - sel(valid,1) + 1) * 8;
                            vOut = tf(valid);
                            for q = 1:numel(vOut)
                                vOut(q).tracksCoordAmpCG = vOut(q).tracksCoordAmpCG(:, 1:nC(q));
                            end
                            tf(valid) = vOut;
                        end
                        varargout{i} = tf;
                    case 'roleByTrack', varargout{i} = s.roleByTrack;
                    case 'tipPos',      varargout{i} = s.posByFrame.tip{iFrame};
                    case 'basePos',     varargout{i} = s.posByFrame.base{iFrame};
                    case 'shaftPos',    varargout{i} = s.posByFrame.shaft{iFrame};
                    case 'shaftLines',  varargout{i} = s.shaftByFrame{iFrame};
                end
            end
        end

        function output = getDrawableOutput(obj)
            output(1).name = 'Filopodium shafts';
            output(1).var  = 'shaftLines';
            output(1).type = 'overlay';
            output(1).formatData = [];
            output(1).defaultDisplayMethod = @(x) LineDisplay('Color',[1 1 0],'LineWidth',1);
            output(2).name = 'Tip adhesions';
            output(2).var  = 'tipPos';
            output(2).type = 'overlay';
            output(2).formatData = [];
            output(2).defaultDisplayMethod = @(x) LineDisplay('Marker','o', ...
                'LineStyle','none','Color',[1 0 0],'MarkerSize',9);
            output(3).name = 'Shaft adhesions';
            output(3).var  = 'shaftPos';
            output(3).type = 'overlay';
            output(3).formatData = [];
            output(3).defaultDisplayMethod = @(x) LineDisplay('Marker','.', ...
                'LineStyle','none','Color',[1 1 0],'MarkerSize',8);
            output(4).name = 'Base adhesions';
            output(4).var  = 'basePos';
            output(4).type = 'overlay';
            output(4).formatData = [];
            output(4).defaultDisplayMethod = @(x) LineDisplay('Marker','o', ...
                'LineStyle','none','Color',[0 1 1],'MarkerSize',7);
            output(5).name = 'Tip tracks';
            output(5).var  = 'tipTracks';
            output(5).type = 'overlay';
            output(5).formatData = @TrackingProcess.formatTracks2D;
            output(5).defaultDisplayMethod = @(x) TracksDisplay('Color',[1 0.3 0]);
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
        function name = getName(), name = 'Filopodia Classification'; end
        function h = GUI(), h = @filopodiaClassificationProcessGUI; end

        function funParams = getDefaultParams(owner, varargin)
            ip = inputParser;
            ip.addRequired('owner', @(x) isa(x, 'MovieData'));
            ip.addOptional('outputDir', owner.outputDirectory_, @ischar);
            ip.parse(owner, varargin{:});
            outputDir = ip.Results.outputDir;

            funParams.ChannelIndex    = 1;
            funParams.TrkProcessIndex = [];     % []->find FilopodiaTrackingProcess
            funParams.SegProcessIndex = [];     % []->find FilopodiaSegmentationProcess
            funParams.DetProcessIndex = [];     % []->find FilopodiaDetectionProcess
            % --- tip eligibility (only WELL-TRACKED adhesions drive geometry) ---
            funParams.FilopodiaSource = 'punctum'; % 'punctum' (tracked talin punctum = tip) | 'morph' (filopodia from the steerable ridge response, no punctum needed; puncta become shaft adhesions) | 'hybrid' (both, merged)
            % 'path' (recommended for dim or missing puncta): filopodium = path with a lifetime; detected once per PathWindow_s,
            % linked by path overlap, anchored by the P3 punctum tracks on it, read per frame along the path (see buildFilopodiaPathTracks)
            funParams.PathWindow_s    = 10;     % 'path': window (s) of time-averaged ridge maps per detection
            funParams.AttachDist      = 3;      % 'path': px, a P3 punctum within this distance of a path lies on it
            funParams.Morph           = struct();  % 'morph': overrides of detectFilopodiaMorph parameters, e.g. struct('MaxGap',20); also TemporalWin (frames on each side averaged, default 1)
            funParams.LinkBaseTol     = 12;     % px; 'morph': max base displacement between frames to continue a filopodium
            funParams.LinkTipTol      = 40;     % px; 'morph': max tip displacement between frames
            funParams.LinkGapFrames   = 2;      % 'morph': frames a filopodium may be missed and still continue
            funParams.TipRefine       = 'none'; % 'none' | 'kymograph': re-read tip and base of morph tracks along one fixed reference path per filopodium
            funParams.KymoK           = 3;      % kymograph threshold = median + KymoK robust SDs of the background on the same line
            funParams.KymoGapPx       = 8;      % px below threshold tolerated along the path
            funParams.DespikeHalfWin  = 2;      % frames on each side used to find isolated tip jumps (0 = off)
            funParams.DespikeMAD      = 3;      % a length this many robust SDs from its neighbours' median is an outlier
            funParams.DespikeMinPx    = 3;      % ... and at least this many px
            funParams.MinTipLifetime  = 5;      % frames (legacy; used only if MinTipLifetime_s is empty)
            funParams.MinTipLifetime_s = 22;    % seconds; min tip track lifetime (>= 3 frames always)
            funParams.MinLinearFrac   = 0.6;    % lower: allow lateral-sweeping filopodia
            funParams.MinTrajSpread   = 3;      % px; below this = stationary (linearity n/a)
            funParams.MinTipDist      = 6;      % px
            funParams.MinMaxLength_nm = 1000;   % nm; a filopodium must reach this length at least once, else it is dropped (0 = off)
            % --- shaft assignment & joint assembly ---
            funParams.ShaftBand       = 4;      % px
            funParams.WShaft          = 0.0;
            funParams.WLen            = 0.15;   % weaker length penalty
            funParams.WPrior          = 0.0;
            funParams.WOverlap        = 0.3;    % softer: dense filopodia should not block each other
            funParams.WBaseSep        = 0.3;    % softer base-sep penalty
            funParams.MinBaseSep      = 6;      % px
            funParams.NeighRadius     = 60;     % px
            % --- straight shaft direction ---
            funParams.MaxShaftLen     = 200;    % px
            funParams.SweepRange      = 60;     % deg; wider sweep
            funParams.SweepStep       = 2;      % deg
            funParams.BodyMaxAngle    = 150;    % deg; allow near-tangential filopodia
            funParams.AlignBand       = 3.5;    % px
            funParams.AlignWeight     = 0.12;
            funParams.LenPenalty      = 0.6;
            funParams.MinReachFrac    = 0.5;
            funParams.VelSmoothWin    = 3;
            % --- ridge-guided shaft tracing + tip merging (traceFilopodiaShafts) ---
            funParams.RidgeGuide      = true;   % follow P1 steerable ridge corridor
            funParams.RidgeBridge     = 2;      % px; dilation that closes ridge gaps
            funParams.RidgeSnap       = 6;      % px; tip -> corridor snap radius
            funParams.MaxTortuosity   = 1.5;    % path length / chord limit
            funParams.WAngle          = 0.1;    % soft edge-normal prior (straight fallback)
            funParams.StraightAngleStep = 3;    % deg
            funParams.BaseJumpTol     = 6;      % px; tolerance around the filopodium's persistent base
            funParams.RidgeTrackFrac  = 0.5;    % fraction of ridge frames to keep curved paths
            funParams.MinShaftSupport = 0.5;    % min fraction of the shaft path on ridge evidence
            funParams.SupportTol      = 2;      % px; tolerance around the P1 ridge mask
            funParams.MergeTips       = true;   % merge tips lying on a longer shaft
            funParams.MergeDist       = 5;      % px
            funParams.MergeFrac       = 0.5;    % fraction of common frames
            funParams.OutputDirectory = [outputDir filesep 'FilopodiaForcePackage' filesep 'FilopodiaClassification'];
        end
    end
end
