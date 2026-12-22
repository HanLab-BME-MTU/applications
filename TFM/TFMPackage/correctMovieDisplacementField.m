function correctMovieDisplacementField(movieData,varargin)
% correctMovieDisplacementField calculate the displacement field
%
% correctMovieDisplacementField
%
% SYNOPSIS correctMovieDisplacementField(movieData,paramsIn)
%
% INPUT
%   movieData - A MovieData object describing the movie to be processed
%
%   paramsIn - Structure with inputs for optional parameters. The
%   parameters should be stored as fields in the structure, with the field
%   names and possible values as described below
%
% Sebastien Besson, Sep 2011
% Sangyoon Han, from Oct 2014
%
% Cleaned up August 2026: fixed the wave-propagation retracking loop
% (search comments tagged "BUGFIX" below) which was silently leaving a
% large fraction of untracked beads as NaN forever instead of retrying
% them. See the two BUGFIX blocks inside the "for j = 1:nFrames" /
% "for k = 1:nFillingTries" loop under "if p.fillVectors".
%% ----------- Input ----------- %%
%Check input
ip = inputParser;
ip.CaseSensitive = false;
ip.addRequired('movieData', @(x) isa(x,'MovieData'));
ip.addOptional('paramsIn',[], @isstruct);
ip.parse(movieData,varargin{:});
paramsIn=ip.Results.paramsIn;
%Get the indices of any previous stage drift processes
iProc = movieData.getProcessIndex('DisplacementFieldCorrectionProcess',1,0);
%If the process doesn't exist, create it
if isempty(iProc)
    iProc = numel(movieData.processes_)+1;
    movieData.addProcess(DisplacementFieldCorrectionProcess(movieData,...
        movieData.outputDirectory_));
end
displFieldCorrProc = movieData.processes_{iProc};
%Parse input, store in parameter structure
p = parseProcessParams(displFieldCorrProc,paramsIn);
% Default values for 3D spatiotemporal filter parameters
% (added here for backward compatibility with older Process class definitions)
if ~isfield(p,'temporalWindow'),   p.temporalWindow   = 2;   end  % frames before/after
if ~isfield(p,'outlierThreshold3D'), p.outlierThreshold3D = 3; end  % MAD multiplier
if ~isfield(p,'spatialWeight3D'),  p.spatialWeight3D  = 0.6; end  % spatial vs temporal blend
if ~isfield(p,'temporalWeight3D'), p.temporalWeight3D = 0.4; end
%% Backup the original vectors to backup folder
if exist(p.OutputDirectory,'dir')
    disp('Backing up the original data')
    ii = 1;
    backupFolder = [p.OutputDirectory ' Backup ' num2str(ii)];
    while exist(backupFolder,'dir')
        backupFolder = [p.OutputDirectory ' Backup ' num2str(ii)];
        ii=ii+1;
    end
    mkdir(backupFolder);
    copyfile(p.OutputDirectory, backupFolder,'f')
end
mkClrDir(p.OutputDirectory);
%% --------------- Initialization ---------------%%
if feature('ShowFigureWindows')
    wtBar = waitbar(0,'Initializing...','Name',displFieldCorrProc.getName());
end
% Reading various constants
nFrames = movieData.nFrames_;
% Check displacement field process
iDisplFieldCalcProc =movieData.getProcessIndex('DisplacementFieldCalculationProcess',1,1);
if isempty(iDisplFieldCalcProc)
    error(['Displacement field calculation has not been run! '...
        'Please run displacement field calculation prior to force field calculation!'])
end
displFieldCalcProc=movieData.processes_{iDisplFieldCalcProc};
if ~displFieldCalcProc.checkChannelOutput
    error(['The channel must have a displacement field ! ' ...
        'Please calculate displacement field to all needed channels before '...
        'running force field calculation!'])
end
displParams = displFieldCalcProc.funParams_;
inFilePaths{1} = displFieldCalcProc.outFilePaths_{1};
displFieldCorrProc.setInFilePaths(inFilePaths);
% Set up the output directories
outputFile{1,1} = [p.OutputDirectory filesep 'displField.mat'];
outputFile{2,1} = [p.OutputDirectory filesep 'dispMaps.mat'];
mkClrDir(p.OutputDirectory);
displFieldCorrProc.setOutFilePaths(outputFile);
% get firstMask
iTFMPack = movieData.getPackageIndex('TFMPackage');
tfmPackageHere=movieData.packages_{iTFMPack}; iSDCProc=1;
SDCProc=tfmPackageHere.processes_{iSDCProc};
% iSDCProc =movieData.getProcessIndex('StageDriftCorrectionProcess',1,1);
pDistProc = displFieldCalcProc.funParams_;
if ~isempty(SDCProc)
%     SDCProc=movieData.processes_{iSDCProc};
    if ~SDCProc.checkChannelOutput(pDistProc.ChannelIndex)
        error(['The channel must have been corrected ! ' ...
            'Please apply stage drift correction to all needed channels before '...
            'running displacement field calclation tracking!'])
    end
    refFrame = double(imread(SDCProc.outFilePaths_{2,pDistProc.ChannelIndex}));
else
    refFrame = double(imread(pDistProc.referenceFramePath));
end
firstMask=refFrame>0;
%% --------------- Displacement field correction ---------------%%%
disp('Starting correcting displacement field...')
% Anonymous functions for reading input/output
displField=displFieldCalcProc.loadChannelOutput;
disp('Detecting and filtering vector field outliers...')
logMsg = 'Please wait, detecting and filtering vector field outliers';
timeMsg = @(t) ['\nEstimated time remaining: ' num2str(round(t/60)) 'min'];
tic;
useGrid=displParams.useGrid;
% %Parse input, store in parameter structure
% pd = parseProcessParams(displFieldCalcProc,paramsIn);
% Perform vector field outlier detection
if feature('ShowFigureWindows'), waitbar(0,wtBar,sprintf(logMsg)); end
if feature('ShowFigureWindows'),parfor_progress(nFrames); end
outlierThreshold=p.outlierThreshold;
% if useGrid
%     disp('In previous step, PIV was used, which does not require the current filtering step. skipping...')
% else
%     parfor j= 1:nFrames
    for j= 1:nFrames
        % Outlier detection
        dispMat = [displField(j).pos displField(j).vec];
        % Take out duplicate points (Sangyoon)
        [dispMat,~,~] = unique(dispMat,'rows'); %dispMat2 = dispMat(idata,:),dispMat = dispMat2(iudata,:)
        displField(j).pos=dispMat(:,1:2);
        displField(j).vec=dispMat(:,3:4);
        if ~isempty(outlierThreshold)
            [outlierIndex,sparselyLocatedIdx,~,neighborhood_distance(j)] = detectVectorFieldOutliersTFM(dispMat,outlierThreshold,1,'maxDist',2^(nextpow2(pDistProc.minCorLength)+1) + pDistProc.maxFlowSpeed);
            %displField(j).pos(outlierIndex,:)=[];
            %displField(j).vec(outlierIndex,:)=[];
            dispMat(outlierIndex,3:4)=NaN;
            dispMat(sparselyLocatedIdx,3:4)=NaN;
            % I deleted this part for later gap-closing
            % Filter out NaN from the initial data (but keep the index for the
            % outliers)
    %         ind= ~isnan(dispMat(:,3));
    %         dispMat=dispMat(ind,:);
            displField(j).pos=dispMat(:,1:2);
            displField(j).vec=dispMat(:,3:4);
            % I deleted this part because artificially interpolated vector can
            % cause more error or false force. - Sangyoon June 2013
    %         % Filling all NaNs with interpolated displacement vectors -
    %         % We also calculate the interpolated displacements with a bigger correlation length.
    %         % They are considered smoothed displacements at the data points. Sangyoon
    %         dispMat = [dispMat(:,2:-1:1) dispMat(:,2:-1:1)+dispMat(:,4:-1:3)];
    %         intDisp = vectorFieldSparseInterp(dispMat,...
    %             displField(j).pos(:,2:-1:1),...
    %             pd.minCorLength,pd.minCorLength,[],true);
    %         displField(j).vec = intDisp(:,4:-1:3) - intDisp(:,2:-1:1);
        end
        % Update the waitbar
    %     if mod(j,5)==1 && feature('ShowFigureWindows')
    %         tj=toc;
    %         waitbar(j/nFrames,wtBar,sprintf([logMsg timeMsg(tj*(nFrames-j)/j)]));
    %     end
        if feature('ShowFigureWindows'), parfor_progress; end
    end
% end
if feature('ShowFigureWindows'), parfor_progress(0); end
if p.fillVectors
    % Now this is the real cool step, to run trackStackFlow with known
    % information of existing displacement in neighbors
    % Check optional process Flow Tracking
    pStep2 = displParams;
    minCorLength = pStep2.minCorLength;
    enlargeFactor = 1;
    if ~isempty(SDCProc)
        s = load(SDCProc.outFilePaths_{3,pStep2.ChannelIndex},'T');
        residualT = s.T-round(s.T);
        refFrame = double(imread(SDCProc.outFilePaths_{2,pStep2.ChannelIndex}));
    else
        refFrame = double(imread(pStep2.referenceFramePath));
        residualT = zeros(nFrames,2);
    end
    logMsg = 'Please wait, retracking untracked points ...';
    timeMsg = @(t) ['\nEstimated time remaining: ' num2str(round(t/60)) 'min'];
    tic
    % -- Pre-load all images to avoid repeated I/O inside parfor --
    allImages = cell(nFrames,1);
    for j = 1:nFrames
        if ~isempty(SDCProc)
            allImages{j} = double(SDCProc.loadChannelOutput(pStep2.ChannelIndex(1),j));
        else
            allImages{j} = double(movieData.channels_(pStep2.ChannelIndex(1)).loadImage(j));
        end
    end
    % -- Temporal warm-start: average displacement of adjacent frames --
    % For missing (p,j), use mean of tracked adjacent frames as initial estimate.
    % Dramatically reduces number of tracking iterations needed for time-lapse.
    nPointsAll = size(displField(1).pos,1);
    allVecXpre = nan(nPointsAll, nFrames);
    allVecYpre = nan(nPointsAll, nFrames);
    for j = 1:nFrames
        allVecXpre(:,j) = displField(j).vec(:,1);
        allVecYpre(:,j) = displField(j).vec(:,2);
    end
    temporalWarmWindow = min(3, max(1, floor(nFrames/2)));
    nFillingTries = 1000;
    unTrackedBeadsOrgAll = cell(nFrames,1);
    % --- ETA tracking for the retracking wave-propagation loop ---
    % This loop is iterative and its length varies a lot per frame (some
    % frames converge in a handful of passes, others need hundreds), so a
    % plain "% frames done" progress bar is a poor time estimate -- it
    % assumes every frame costs the same, which is usually false here.
    % Instead, within each frame we track how the untracked fraction
    % shrinks per inner iteration and fit a rough exponential-decay model
    % to it (see estimateRemainingIters at the bottom of this file) to
    % predict how many more iterations -- and how much more time -- this
    % frame needs. Combined with the average time of frames already
    % completed, that gives a much more honest (if still approximate)
    % overall ETA than counting frames alone.
    frameDurations = nan(nFrames,1); % wall-clock time spent retracking each completed frame
    etaTargetRatio = 0.0001;         % matches the "ratioUntracked < 0.0001" break condition below
    etaReportEvery = 5;              % how often (in inner iterations) to refresh the ETA
    % -- WAVE PROPAGATION across frames (regular for loop) --
    % NOTE: parfor is intentionally NOT used here because
    % trackStackFlowWithHardCandidate already uses parfor internally.
    % Nested parfor would serialize the inner one, losing all parallelism.
    % The inner parfor (point-level) is more granular and gives better speedup.
    % Wave propagation: track most-constrained points first each iteration
    % -> geometric convergence vs random nFillingTries.
    for j = 1:nFrames
        frameTic     = tic;                 % for this frame's ETA + frameDurations
        kHist        = nan(nFillingTries,1);
        ratioHist    = nan(nFillingTries,1);
        iterTimeHist = nan(nFillingTries,1);
        dfj           = displField(j);
        currImage     = allImages{j};
        minNumNei     = 4;
        thresDist     = 4;
        nFailed       = 0;  nMaxFailed = 30;
        useNeighbors  = false;
        enlargeFactor = 1;
        minCorLengthJ = minCorLength;
        prevAttempt   = false;  prevNeiVecs = {};  prevIndices = [];
        % BUGFIX (see below): tracks, within prevIndices/prevNeiVecs, which
        % of those points were actually *attempted* (i.e. idCloseEnough was
        % true and trackStackFlowWithHardCandidate was called on them) in
        % the previous iteration, as opposed to points that were merely
        % excluded for lack of neighbors. Needed so the "skip if unchanged"
        % memoization below never skips a point that has never actually
        % been given a real attempt.
        prevAttemptedIdxWithinPrev = [];
        unTrackedBeadsOrg = isnan(dfj.vec(:,1));
        unTrackedBeadsOrgAll{j} = unTrackedBeadsOrg;
        % Temporal warm-start: inject mean of adjacent frames for missing points
        tWin = max(1,j-temporalWarmWindow) : min(nFrames,j+temporalWarmWindow);
        tWin = tWin(tWin ~= j);
        if ~isempty(tWin)
            tempCandX = nanmean(allVecXpre(:, tWin), 2);
            tempCandY = nanmean(allVecYpre(:, tWin), 2);
            needsTempInit = unTrackedBeadsOrg & ~isnan(tempCandX);
            dfj.vec(needsTempInit,1) = tempCandX(needsTempInit);
            dfj.vec(needsTempInit,2) = tempCandY(needsTempInit);
        end
        nTracked = 1000;
        for k = 1:nFillingTries
            iterTic = tic;
            zeroDisp = dfj.vec(:,1)==0 & dfj.vec(:,2)==0;
            dfj.vec(zeroDisp,:) = NaN(sum(zeroDisp),2);
            unTrackedBeads = isnan(dfj.vec(:,1));
            ratioUntracked = sum(unTrackedBeads)/length(unTrackedBeads);
            kHist(k) = k;
            ratioHist(k) = ratioUntracked;
            if ratioUntracked < 0.0001 || (nTracked==0 && nFailed>nMaxFailed)
                break
            end
            currentBeads  = dfj.pos(unTrackedBeads,:);
            neighborBeads = dfj.pos(~unTrackedBeads,:);
            neighborVecs  = dfj.vec(~unTrackedBeads,:);
            maxSearchDist = neighborhood_distance(j);
            [idxFull, distFull] = KDTreeBallQuery(neighborBeads, currentBeads, maxSearchDist);
            % BUGFIX #1 -- per-point adaptive search radius.
            % The previous version ("Single KDTree + binary search") picked
            % ONE shared radius so that the AVERAGE neighbor count across
            % ALL untracked points reached minNumNei, then applied that
            % same radius to every point via the fixed acceptance test
            % nNei>thresDist+1. Because the average is pulled up by points
            % sitting in denser regions of the bead field, points in
            % sparser regions systematically ended up under the acceptance
            % threshold at that shared radius -- every single iteration --
            % and were silently excluded from tracking (idCloseEnough was
            % always false for them). That is the main reason many vectors
            % were never (re)tracked at all: they simply never got a
            % radius big enough for THEM, only for the field on average.
            % KDTreeBallQuery already returns each point's own neighbor
            % list out to maxSearchDist, so instead we pick each point's
            % own minimal sufficient radius from its own sorted distances.
            %
            % NOTE on targetK: the acceptance test below is nNei>thresDist+1
            % (i.e. needs at least thresDist+2 neighbors), while minNumNei
            % is separately used as the relaxation knob that grows on
            % repeated frame-level failure (minNumNei = 3+nFailed, capped
            % at 7). Capping each point's radius at exactly its minNumNei-th
            % neighbor -- which is what a first draft of this fix did --
            % would pin nNei==minNumNei by construction, which is <=
            % thresDist+1 whenever minNumNei<=thresDist+1 (true initially,
            % since minNumNei starts at 4 and thresDist+1=5): every point
            % would then fail the acceptance test every time, regardless of
            % how many real neighbors it has. So the per-point radius has
            % to target enough neighbors to actually pass, not just
            % minNumNei.
            targetK       = max(minNumNei, thresDist+2);
            nCur          = numel(distFull);
            idx           = cell(nCur,1);
            closeNeiVecs  = cell(nCur,1);
            for pp = 1:nCur
                dSorted = sort(distFull{pp});
                if numel(dSorted) >= targetK
                    optDistPP = dSorted(targetK);
                else
                    % fewer than targetK neighbors even at maxSearchDist:
                    % use the full search radius and let the
                    % nNei>thresDist+1 test below honestly fail for this
                    % point, rather than masking it behind someone else's
                    % average.
                    optDistPP = maxSearchDist;
                end
                keep = idxFull{pp}(distFull{pp} <= optDistPP);
                idx{pp}          = keep;
                closeNeiVecs{pp} = neighborVecs(keep,:);
            end
            nNei         = cellfun(@numel, idx);
            idCloseEnough = nNei > thresDist+1;
            % BUGFIX #2 -- don't let the "unchanged since last attempt"
            % memoization skip points that were never actually attempted.
            % The previous version compared EVERY currently-untracked
            % point's neighbor vectors against the previous iteration's,
            % and silently excluded it from tracking this round if they
            % looked unchanged -- including points that had been excluded
            % last round too (idCloseEnough false, so
            % trackStackFlowWithHardCandidate was never actually called on
            % them). For a point stuck in a persistently sparse or
            % chronically-failing neighborhood, its neighbor context does
            % not change round to round, so it kept being marked "already
            % tried, skip" despite never having been tried -- it would
            % then sit as NaN for the rest of the 1000 inner iterations,
            % and because OTHER points in the frame kept getting tracked
            % (nTracked>0), nFailed never grew, so the fallback relaxation
            % of minNumNei/minCorLengthJ/enlargeFactor never kicked in to
            % rescue it either. Now we only skip a point when it was
            % actually attempted last time, and we force a real retry
            % every 5 iterations regardless, so a point can never be
            % silently stuck forever.
            if prevAttempt && ~isempty(prevIndices) && mod(k,5)~=0
                nTotal = numel(unTrackedBeads);
                prevLookup = zeros(nTotal,1);
                prevLookup(prevIndices) = 1:numel(prevIndices);
                prevAttemptedMask = false(numel(prevIndices),1);
                prevAttemptedMask(prevAttemptedIdxWithinPrev) = true;
                pp = 0;
                for jj = find(unTrackedBeads')
                    pp = pp + 1;
                    indInPrev = prevLookup(jj);
                    if indInPrev > 0 && prevAttemptedMask(indInPrev) && idCloseEnough(pp)
                        if abs(mean(closeNeiVecs{pp}(:,1)) - mean(prevNeiVecs{indInPrev}(:,1))) < 1e-2 && ...
                           abs(mean(closeNeiVecs{pp}(:,2)) - mean(prevNeiVecs{indInPrev}(:,2))) < 1e-2
                            idCloseEnough(pp) = false;
                        end
                    end
                end
            end
            v = NaN(sum(unTrackedBeads),2);
            if any(idCloseEnough)
                [v(idCloseEnough,:), nTracked] = trackStackFlowWithHardCandidate( ...
                    cat(3,refFrame,currImage), currentBeads(idCloseEnough,:), ...
                    minCorLengthJ, pStep2.minCorLength, 'maxSpd', pStep2.maxFlowSpeed, ...
                    'mode', pStep2.mode, 'hardCandidates', closeNeiVecs(idCloseEnough), ...
                    'magDiffThreshold', p.magDiffThreshold, ...
                    'angDiffThreshold', p.angDiffThreshold, ...
                    'enlargeFactor', enlargeFactor, 'useNeighbors', useNeighbors);
            else
                nTracked = 0;
            end
            dfj.vec(unTrackedBeads,:) = [v(:,1)+residualT(j,2)  v(:,2)+residualT(j,1)];
            prevAttempt = true;
            prevNeiVecs = closeNeiVecs;
            prevIndices = find(unTrackedBeads);
            prevAttemptedIdxWithinPrev = find(idCloseEnough);
            if nTracked == 0
                nFailed      = nFailed + 1;
                useNeighbors = true;
                minNumNei    = 3 + nFailed;
                if minNumNei > 7 && minCorLengthJ > 7, minCorLengthJ = minCorLengthJ-2; end
                if enlargeFactor < 2 && nFailed > 1,   enlargeFactor = enlargeFactor*1.1; end
                if minNumNei > 7, minNumNei = 7; end
                % BUGFIX #3: this used to be followed immediately by
                % "enlargeFactor = 1;", which unconditionally undid the
                % enlargeFactor*1.1 growth on the line just above on every
                % single call -- enlargeFactor could never actually grow
                % past 1, so the intended progressive widening of the
                % candidate search window for chronically-failing points
                % never happened. Removed; enlargeFactor is still reset to
                % 1 once per frame (see "enlargeFactor = 1;" near the top
                % of this j-loop), which is the correct place for it.
            else
                nFailed = 0;
            end
            % --- ETA report (see estimateRemainingIters at bottom of file) ---
            iterTimeHist(k) = toc(iterTic);
            if mod(k, etaReportEvery)==0 || k==1
                [etaIters, hasEstimate] = estimateRemainingIters(kHist(1:k), ratioHist(1:k), k, etaTargetRatio);
                avgIterTime = nanmedian(iterTimeHist(max(1,k-19):k));
                if hasEstimate
                    etaThisFrameSec = min(etaIters, nFillingTries-k) * avgIterTime;
                    frameEtaMsg = sprintf('~%d more passes (~%.1f min) on this frame', ...
                        round(etaIters), etaThisFrameSec/60);
                else
                    % Convergence isn't decaying cleanly (flat/stalled, or
                    % too little history yet) -- can't extrapolate a target,
                    % so report the worst case (remaining iteration budget)
                    % instead of a false precise number.
                    etaThisFrameSec = (nFillingTries-k) * avgIterTime;
                    frameEtaMsg = sprintf('convergence unclear; up to ~%.1f min left on this frame (worst case)', ...
                        etaThisFrameSec/60);
                end
                completedFrameSecs = frameDurations(~isnan(frameDurations));
                if ~isempty(completedFrameSecs)
                    avgFrameSec = mean(completedFrameSecs);
                    totalEtaSec = etaThisFrameSec + avgFrameSec*(nFrames-j);
                    totalMsg = sprintf(' | est. total remaining: ~%.1f min', totalEtaSec/60);
                else
                    % No frame has finished yet (still on frame 1), so we
                    % have no per-frame average to extrapolate from -- just
                    % report this frame's own estimate.
                    totalMsg = '';
                end
                fprintf('   Frame %d/%d, pass %d: %d%% untracked -- %s%s\n', ...
                    j, nFrames, k, round(100*ratioUntracked), frameEtaMsg, totalMsg);
                if feature('ShowFigureWindows')
                    waitbar(j/nFrames, wtBar, sprintf('%s\nFrame %d/%d: %s%s', ...
                        logMsg, j, nFrames, frameEtaMsg, totalMsg));
                end
            end
        end % inner k loop
        frameDurations(j) = toc(frameTic);
        % --- Spatial corroboration check for newly-filled points ---
        % Widening the retracking search/acceptance window above (so a
        % genuinely large, real, locally-anomalous displacement can be
        % found and accepted) also makes it easier for a plain
        % noise-driven correlation peak to be accepted for a point that
        % has no real large motion -- the window is wider, so there's
        % more "room" for a spurious peak to look locally convincing.
        % The feature that actually distinguishes a real large excursion
        % from a noise spike is that the real one shows up together with
        % several NEARBY points doing something similar (a coherent
        % cluster, as seen in this dataset's traction hot spots), while a
        % noise spike is a lone pixel with nothing supporting it. This is
        % a coarse, cheap safety net on top of that idea -- not a
        % replacement for a proper local outlier test -- applied only to
        % points that were originally untracked and just got filled in:
        % if a filled point's magnitude is well beyond the scale of the
        % frame's originally-tracked vectors, it needs company nearby
        % (within one bead-neighborhood radius) or it gets reverted to
        % NaN and left for the outlier-filter / gap-closing steps below
        % instead of being kept as an isolated spike.
        % BUGFIX (spatial corroboration wasn't actually local, and ignored
        % direction): two problems let isolated noise spikes slip past
        % this check.
        % (1) 'localScale' used to be ONE number for the whole frame (the
        %     median magnitude of all originally-tracked points). In a
        %     spatially heterogeneous field -- a quiet region and an
        %     active/traction region in the same frame -- that frame-wide
        %     median gets pulled up by the active region, so a spike in
        %     the quiet region can be huge relative to ITS OWN
        %     surroundings and still sit under 3x the frame-wide number,
        %     meaning it never even got flagged as "suspicious" in the
        %     first place -- the corroboration step below never ran on it
        %     at all. Now the scale each point is judged against comes
        %     from ONLY the originally-tracked points within one
        %     bead-neighborhood radius of THAT point.
        % (2) The corroboration/"support" test only compared magnitude
        %     (filledMag(nei) > 0.5*filledMag(self)), never direction. A
        %     lone noise spike sitting near a genuinely large, real,
        %     coherent feature could trivially "borrow" 2 supporting
        %     neighbors by magnitude alone even though its own direction
        %     had nothing to do with theirs -- and two unrelated noise
        %     spikes that happened to land near each other with
        %     dissimilar directions could likewise "support" each other by
        %     magnitude coincidence. Real physical coherence needs
        %     agreement in BOTH magnitude and direction (the same idea
        %     detectVectorFieldOutliersTFM already uses via a
        %     neighborhood-median vector, not magnitude alone), so a
        %     direction-agreement gate was added to what counts as
        %     "support".
        filledMag = sqrt(sum(dfj.vec.^2,2));
        filledAng = atan2(dfj.vec(:,2), dfj.vec(:,1));
        origVec = displField(j).vec; % still pre-fill at this point (committed below)
        origMag = sqrt(sum(origVec(~unTrackedBeadsOrg,:).^2,2));
        origPos = dfj.pos(~unTrackedBeadsOrg,:);
        validOrig = ~isnan(origMag);
        origMag = origMag(validOrig);
        origPos = origPos(validOrig,:);
        if ~isempty(origMag)
            corroborationRadius = neighborhood_distance(j);
            [localNeiIdx,~] = KDTreeBallQuery(origPos, dfj.pos, corroborationRadius);
            suspicious = false(size(filledMag));
            untrackedIdx = find(unTrackedBeadsOrg)';
            for pi = untrackedIdx
                neiMagsLocal = origMag(localNeiIdx{pi});
                if isempty(neiMagsLocal)
                    % No originally-trusted point nearby at all to judge
                    % local scale against -- rather than falling back to
                    % the (possibly-inflated-elsewhere) frame-wide scale,
                    % treat this point as suspicious by default and let
                    % the direction+magnitude coherence check below
                    % decide: several mutually-consistent filled points
                    % can still corroborate each other with no original
                    % anchor nearby, but a lone spike with nothing
                    % agreeing with it -- original or filled -- cannot.
                    suspicious(pi) = true;
                else
                    localScale = median(neiMagsLocal);
                    if localScale > 0 && filledMag(pi) > 3*localScale
                        suspicious(pi) = true;
                    end
                end
            end
            if any(suspicious)
                [neiIdx,~] = KDTreeBallQuery(dfj.pos, dfj.pos(suspicious,:), corroborationRadius);
                suspiciousInds = find(suspicious);
                revertMask = false(numel(suspiciousInds),1);
                angTol = pi/4; % neighbor must roughly agree in direction, not just magnitude
                for si = 1:numel(suspiciousInds)
                    selfIdx = suspiciousInds(si);
                    neiList = neiIdx{si};
                    neiList(neiList==selfIdx) = [];
                    if isempty(neiList)
                        revertMask(si) = true;
                        continue
                    end
                    magOK = filledMag(neiList) > 0.5*filledMag(selfIdx);
                    angDiff = abs(atan2(sin(filledAng(neiList)-filledAng(selfIdx)), ...
                                         cos(filledAng(neiList)-filledAng(selfIdx))));
                    dirOK = angDiff < angTol;
                    supportCount = sum(magOK & dirOK);
                    if supportCount < 2
                        revertMask(si) = true;
                    end
                end
                revertInds = suspiciousInds(revertMask);
                if ~isempty(revertInds)
                    dfj.vec(revertInds,:) = NaN;
                    fprintf('   Frame %d: reverted %d isolated large-magnitude filled point(s) lacking spatial support.\n', ...
                        j, numel(revertInds));
                end
            end
        end
        displField(j) = dfj;
        disp(['Done for frame ' num2str(j) '/' num2str(nFrames) '.'])
        if feature('ShowFigureWindows')
            tj = toc;
            waitbar(j/nFrames, wtBar, sprintf([logMsg timeMsg(tj*(nFrames-j)/max(j,1))]));
        end
    end
    %Filtering again after fill-in
    if ~useGrid
        for j= 1:nFrames
            unTrackedBeadsOrg = unTrackedBeadsOrgAll{j};  % per-frame original mask
            dispMat = [displField(j).pos displField(j).vec];
            [dispMat,~,~] = unique(dispMat,'rows');
            displField(j).pos = dispMat(:,1:2);
            displField(j).vec = dispMat(:,3:4);
            [outlierIndex,sparselyLocatedIdx] = detectVectorFieldOutliersTFM(dispMat,outlierThreshold*10,1);
            outlierIndex       = outlierIndex(~ismember(outlierIndex',find(unTrackedBeadsOrg)')');
            sparselyLocatedIdx = sparselyLocatedIdx(~ismember(sparselyLocatedIdx',find(unTrackedBeadsOrg)')');
            dispMat(outlierIndex,3:4)       = NaN;
            dispMat(sparselyLocatedIdx,3:4) = NaN;
            displField(j).pos = dispMat(:,1:2);
            displField(j).vec = dispMat(:,3:4);
        end
    end
%     if feature('ShowFigureWindows'), parfor_progress(0); end
end
% Here, if nFrame>1, we do inter- and extrapolation of displacement vectors
% to prevent sudden, wrong force field change.
if nFrames>1 && ~displParams.useGrid
    disp('Performing displacement vector gap closing ...')
    % Depending on stage drift correction, some beads can be missed in certain
    % frames. Now it's time to make the same positions for all frames
    % go through each frame and filter points to the common ones in
    % iMinPointFrame - this needs to be improved by checking intersection
    % of all frames to find truly common beads, once there is error here.
    mostCommonPos = displField(1).pos;
    for ii= 2:nFrames
        commonPos=intersect(displField(ii).pos,mostCommonPos,'rows');
        mostCommonPos = commonPos;
    end
    for ii= 1:nFrames
        [commonPos,ia,~]=intersect(displField(ii).pos,mostCommonPos,'rows');
        displField(ii).pos = commonPos;
        displField(ii).vec = displField(ii).vec(ia,:);
    end
    % going through each point, see if there is NaN at each displacment
    % history and fill the gap
    logMsg = 'Performing displacement vector gap closing ...';
    nPoints = length(displField(1).pos(:,1));
    % FIX 2: Build full displacement matrices once (nPoints x nFrames).
    % Replaces per-point arrayfun(@(x) x.vec(k,1), displField) which
    % iterates over the whole struct array for every point k.
    allVecX = cell2mat(arrayfun(@(f) f.vec(:,1), displField(:)', 'UniformOutput', false)); % nPoints x nFrames
    allVecY = cell2mat(arrayfun(@(f) f.vec(:,2), displField(:)', 'UniformOutput', false));
    t = 1:nFrames;
    for k=1:nPoints
        curVecX = allVecX(k,:);
        curVecY = allVecY(k,:);
        nanMask = isnan(curVecX);
        if any(nanMask) && sum(~nanMask)/nFrames > 0.6
            t_nn = t(~nanMask);
            curVecX2 = interp1(t_nn, curVecX(~nanMask), t, 'linear');
            curVecY2 = interp1(t_nn, curVecY(~nanMask), t, 'linear');
            nanIdx = find(nanMask);
            for ii = nanIdx
                displField(ii).vec(k,:) = [curVecX2(ii) curVecY2(ii)];
            end
            allVecX(k, nanIdx) = curVecX2(nanIdx);
            allVecY(k, nanIdx) = curVecY2(nanIdx);
        end
        if mod(k,100)==1 && feature('ShowFigureWindows')
            tj=toc;
            waitbar(k/nPoints,wtBar,sprintf([logMsg timeMsg(tj*(nPoints-k)/k)]));
        end
    end
else
    if displParams.useGrid
        disp('In previous step, PIV was used, which does not require the current gap closing step. skipping...')
    end
end
% ================================================================
% Final filtering + 3D spatiotemporal filter (when nFrames > 1)
% ================================================================
% After fill-in, some re-tracked vectors may still be inaccurate.
% Run a final round of standard outlier detection first.
if p.fillVectors && ~useGrid
    disp('Final spatial outlier filtering after fill-in...')
    for j = 1:nFrames
        % BUGFIX (stale variable): this used to reference the bare
        % variable 'unTrackedBeadsOrg', which by this point in the script
        % still held whatever value the *previous* "Filtering again after
        % fill-in" loop last left it at -- i.e. frame nFrames' mask,
        % reused unchanged for every j here. For every frame except the
        % last one, the "preserve original beads" logic below was
        % checking the wrong frame's original-tracked/untracked pattern
        % entirely. Use the correct per-frame mask that was saved earlier.
        unTrackedBeadsOrgJ = unTrackedBeadsOrgAll{j};
        dispMat = [displField(j).pos displField(j).vec];
        [dispMat,~,~] = unique(dispMat,'rows');
        displField(j).pos = dispMat(:,1:2);
        displField(j).vec = dispMat(:,3:4);
        % BUGFIX (over-aggressive re-filtering of recovered vectors): this
        % pass re-checks every point -- including ones the retracking
        % step just spent hundreds of iterations recovering -- against the
        % same strict 'outlierThreshold' used on the very first pass, with
        % the same "how far from local neighbor consensus" style test that
        % excluded them as outliers in the first place. A genuinely large
        % but real displacement (e.g. a coherent moving front) is by
        % definition far from its neighbors' consensus, so it would fail
        % this exact same test every single time it's applied, regardless
        % of how many times it gets re-tracked. Use the same relaxed
        % threshold as the interim post-fill-in pass above (outlierThreshold*10)
        % for consistency, so a point that was accepted there isn't
        % immediately re-deleted here by a stricter bar.
        [outlierIndex, sparselyLocatedIdx] = detectVectorFieldOutliersTFM(dispMat, outlierThreshold*10, 1);
        % Preserve well-tracked original beads from being NaN'd
        outlierIndex       = outlierIndex(~ismember(outlierIndex', find(~unTrackedBeadsOrgJ)')');
        sparselyLocatedIdx = sparselyLocatedIdx(~ismember(sparselyLocatedIdx', find(~unTrackedBeadsOrgJ)')');
        dispMat(outlierIndex,    3:4) = NaN;
        dispMat(sparselyLocatedIdx, 3:4) = NaN;
        displField(j).pos = dispMat(:,1:2);
        displField(j).vec = dispMat(:,3:4);
    end
end
% 3D spatiotemporal filtering: uses spatial + temporal neighbors jointly
% for more robust outlier detection and gap-closing across the time-lapse.
% filterDisplacementField3D was written together with this call (2026-05)
% but never committed; skip with a warning until it is restored.
has3D = exist('filterDisplacementField3D','file') == 2;
if nFrames > 1 && ~displParams.useGrid && ~has3D
    warning('correctMovieDisplacementField:no3DFilter', ...
        'filterDisplacementField3D not found on the path: 3D spatiotemporal filter skipped.');
end
if nFrames > 1 && ~displParams.useGrid && has3D
    disp('Running 3D spatiotemporal filter...')
    displField = filterDisplacementField3D(displField, ...
        'spatialRadius',    neighborhood_distance(1), ...
        'temporalWindow',   p.temporalWindow, ...
        'outlierThreshold', p.outlierThreshold3D, ...
        'spatialWeight',    p.spatialWeight3D, ...
        'temporalWeight',   p.temporalWeight3D, ...
        'verbose',          true);
end
% Find rotational registration
if p.doRotReg, displField=perfRotReg(displField); end
%% Displacement map creation - this is shifted version
% Now decided to discard this part to save the hard disk space 20180421 SH
% [dMapIn, dmax, dmin, cropInfo,dMapXin,dMapYin,reg_grid] = generateHeatmapShifted(displField,displField,0);
% Insert displacement map in displField.pos
% disp('Generating displacement maps ...')
% dMap = cell(1,nFrames);
% dMapX = cell(1,nFrames);
% dMapY = cell(1,nFrames);
% outputDir = fullfile(p.OutputDirectory,'displMaps');
% mkClrDir(outputDir);
% fString = ['%0' num2str(floor(log10(nFrames))+1) '.f'];
% numStr = @(frame) num2str(frame,fString);
% outFileDMap=@(frame) [outputDir filesep 'displMap' numStr(frame) '.mat'];
displFieldShifted(nFrames)=struct('pos','','vec','');
[reg_grid,~,~,~]=createRegGridFromDisplField(displField,1.0,0);
for ii=1:nFrames
    % starts with original size of beads
%     cur_dMap = zeros(size(firstMask));
%     cur_dMapX = zeros(size(firstMask));
%     cur_dMapY = zeros(size(firstMask));
%     cur_dMap(cropInfo(2):cropInfo(4),cropInfo(1):cropInfo(3)) = dMapIn{ii};
%     cur_dMapX(cropInfo(2):cropInfo(4),cropInfo(1):cropInfo(3)) = dMapXin{ii};
%     cur_dMapY(cropInfo(2):cropInfo(4),cropInfo(1):cropInfo(3)) = dMapYin{ii};
%     dMap{ii} = cur_dMap;
%     dMapX{ii} = cur_dMapX;
%     dMapY{ii} = cur_dMapY;
%     save(outFileDMap(ii),'cur_dMap','cur_dMapX','cur_dMapY'); % I removed v7.3 option to save the space,'-v7.3');
    % Shifted displField vector field
    [grid_mat,iu_mat, ~,~] = interp_vec2grid(displField(ii).pos, displField(ii).vec,[],reg_grid);

    [displFieldShiftedpos,displFieldShiftedvec, ~, ~] = interp_vec2grid(grid_mat+iu_mat, iu_mat,[],grid_mat); %1:cluster size
    pos = [reshape(displFieldShiftedpos(:,:,1),[],1) reshape(displFieldShiftedpos(:,:,2),[],1)]; %dense
    disp_vec = [reshape(displFieldShiftedvec(:,:,1),[],1) reshape(displFieldShiftedvec(:,:,2),[],1)];
    displFieldShifted(ii).pos = pos;
    displFieldShifted(ii).vec = disp_vec;
end
% clear dMapIn dMapXin dMapYin
disp('Saving ...')
save(outputFile{1},'displField','displFieldShifted','-v7.3');
% Saving the dMap which stores information
% dMap.eachDMapName = 'cur_dMap';
% dMap.outputDir = fullfile(p.OutputDirectory,'dislplMaps');
% dMap.outFileDMap = @(frame) [outputDir filesep 'displMap' numStr(frame) '.mat'];
dMap.displFieldPath = outputFile{1};
dMap.firstMaskSize = size(firstMask);
dMapX=dMap; %dMapX.eachTMapName = 'cur_dMapX';
dMapY=dMap; %dMapY.eachTMapName = 'cur_dMapY';
save(outputFile{2},'dMap','dMapX','dMapY'); % Updated, SH 20180225
% save(outputFile{2},'dMap','dMapX','dMapY','-v7.3'); % need to be updated for faster loading. SH 20141106
displMag=cell2mat(arrayfun(@(x) sqrt(x.vec(:,1).^2+x.vec(:,2).^2), displField,'unif',false)');
dmin = quantile(displMag(:),0.01); dmax = quantile(displMag(:),0.95);
displFieldCorrProc.setTractionMapLimits([dmin dmax])
%% Close waitbar
if feature('ShowFigureWindows'), close(wtBar); end
disp('Finished correcting displacement field!')
end

function [etaIters, hasEstimate] = estimateRemainingIters(kHist, ratioHist, kNow, ratioTarget)
% estimateRemainingIters gives a rough extrapolation of how many more
% inner "wave propagation" passes a frame needs before ratioUntracked
% drops below ratioTarget.
%
% The wave-propagation loop tends to knock out a roughly constant
% *fraction* of the remaining untracked beads each pass while progress is
% healthy (comment in the caller: "geometric convergence"), so
% log(ratioUntracked) decreasing roughly linearly with the pass index k is
% a reasonable rough model -- NOT an exact one. It breaks down once the
% easy points are gone and only hard, sparse, or genuinely bad points
% remain (the fallback relaxation of minNumNei/minCorLengthJ/enlargeFactor
% kicks in and progress slows or plateaus); in that regime this function
% intentionally reports "no estimate" rather than a false precise number,
% and the caller falls back to a worst-case (remaining iteration budget)
% estimate instead.
%
% INPUT
%   kHist       - pass indices recorded so far for this frame (1:k)
%   ratioHist   - ratioUntracked recorded at the start of each of those
%                 passes (same length as kHist)
%   kNow        - current pass index
%   ratioTarget - the ratioUntracked value that ends the frame (0.0001
%                 in the caller, matching its break condition)
%
% OUTPUT
%   etaIters    - estimated additional passes needed (NaN if hasEstimate is false)
%   hasEstimate - true if a decay trend could be fit; false if there is
%                 not enough history yet, or the trend is flat/increasing
%                 (i.e. convergence has stalled and cannot be extrapolated)
hasEstimate = false;
etaIters = NaN;
nHistMax = 15; % only trust recent behavior -- older passes reflect a
                % different (usually easier) regime before minNumNei etc.
                % started relaxing
validMask = ~isnan(ratioHist) & ratioHist>0;
kv = kHist(validMask);
rv = ratioHist(validMask);
if numel(kv) > nHistMax
    kv = kv(end-nHistMax+1:end);
    rv = rv(end-nHistMax+1:end);
end
if numel(kv) < 3
    return % not enough history yet to fit anything meaningful
end
logr = log(rv);
% least-squares fit of logr = a + b*kv
A = [kv(:) ones(numel(kv),1)];
coeffs = A \ logr(:);
b = coeffs(1);
a = coeffs(2);
if b >= -1e-6
    % ratioUntracked is flat or increasing over the recent window --
    % convergence has stalled (or is not yet reliably established) and
    % cannot be honestly extrapolated to a finishing point.
    return
end
kTarget = (log(ratioTarget) - a) / b;
etaIters = max(0, kTarget - kNow);
hasEstimate = true;
end