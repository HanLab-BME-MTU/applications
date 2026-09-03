function [nascentAdhInfo,focalAdhInfo,forceGroupCell] = detectMovieNascentAdhesion(pathForTheMovieDataFile,bandwidth,iAdhChan,plotGraph,indMask,plotGraphTFM,useRefinement)
% detectMovieNascentAdhesion detect objects by fitting isotropic Gaussians
%
% SYNOPSIS adapted from detectMovieSubResFeatures(movieData,paramsIn)
%
% INPUT
%   pathForTheMovieDataFile - path to a MovieData object describing the movie to be processed
%   bandwidth               - bandwidth in micron from the edge to qunatify
%                               nascent adhesions (default: 5 um)
%   iAdhChan                - the channel number for adhesion channel used (default: 1)
%   plotGraph               - true if you want to plot graphs and store
%                             them (default: true)
%   indMask                 - the channel index of a mask to be added to
%                             mask in iAdhChan channel. If you add it, you are analyzing more
%                             features (e.g. CCPs) (default: [])
%   plotGraphTFM            - true if you want to plot graphs about TFM (default: false)
%   useRefinement            - true if you want to break up aggregated NAs (default: false)
%
% OUTPUT
%   adhesionInfo  - stored in Adhesion Quantification folder containing:
%   nascentAdhInfo: locations of nascent adhesions, area of lamellipodial band
%         xCoord,yCoord:       (x,y) of NAs
%         amp:                      intensities
%         numberNA:             the number of detected NAs
%         bandArea:              area of band in um^2
%         NAperArea:            the number of NAs per band area.
%   focalAdhInfo: focal adhesion number, area and length
%         xCoord,yCoord       (x,y) of all FAs
%         area:                     semented area of all FAs
%         length:                   major axis length of all FAs
%         amp:                      mean intensities of all FAs
%         numberFA              the number of FAs
%         meanFAarea           mean area of FAs
%         medianFAarea         median area of FAs
%         meanLength            mean length of FAs;
%         medianLength          median length of FAs;
%
% Example:  [nascentAdhInfo,focalAdhInfo] = detectMovieNascentAdhesion('/some path/Nadia/WT',8)
%
% Sangyoon Han
% Last updated April 2014
% Cleaned up August 2026: fixed default-argument handling, uninitialized
% variables, and duplicated neighborhood-mask code (see notes inline).

%% ----------- Input ----------- %%
if nargin < 1
    error('detectMovieNascentAdhesion:NotEnoughInputs', ...
        'pathForTheMovieDataFile (a path or a MovieData object) is required.');
end
% NOTE: the original implementation defaulted parameters using a cascade
% of "if nargin==1 ... if nargin<3 ... if nargin<4 ..." blocks. Because
% those conditions overlap (nargin==1 also satisfies nargin<3, <4, <5,
% <6), every branch below the first one always re-ran and clobbered the
% earlier assignments with the same defaults. It happened to produce the
% right defaults for the cases that were tested, but it's fragile: with
% nargin==2 (only pathForTheMovieDataFile and bandwidth supplied) the
% original code still fell into every subsequent branch, and with
% nargin==0 (not currently reachable, but easy to introduce with future
% edits) "bandwidth" was never assigned at all. Independent per-argument
% checks below are both correct and much easier to read.
if nargin < 2 || isempty(bandwidth),     bandwidth = 5;          end
if nargin < 3 || isempty(iAdhChan),      iAdhChan = 1;           end %#ok<*NASGU> assumed
if nargin < 4 || isempty(plotGraph),     plotGraph = true;       end
if nargin < 5,                           indMask = [];           end
if nargin < 6 || isempty(plotGraphTFM),  plotGraphTFM = false;   end
if nargin < 7 || isempty(useRefinement), useRefinement = false;  end

% Load the MovieData
if isa(pathForTheMovieDataFile, 'MovieData')
    movieData = pathForTheMovieDataFile;
else
    movieDataPath = fullfile(pathForTheMovieDataFile, 'movieData.mat');
    if ~exist(movieDataPath, 'file')
        error('detectMovieNascentAdhesion:MovieDataNotFound', ...
            'Could not find a movieData.mat file at %s', movieDataPath);
    end
    movieData = MovieData.load(movieDataPath,false);
end

%% --------------- Initialization ---------------%%
% Set up the output directories
outputFilePath = fullfile(movieData.outputDirectory_, 'Adhesion Quantification');
imgPath = fullfile(outputFilePath, 'imgs');
dataPath = fullfile(outputFilePath, 'data');
tifPath = fullfile(imgPath, 'tifs');
figPath = fullfile(imgPath, 'figs');
if ~exist(figPath,'dir')
    mkClrDir(imgPath);
    mkClrDir(dataPath);
    mkClrDir(tifPath);
    mkClrDir(figPath);
end
nChans = numel(movieData.channels_);

% see if there is a TFM package, and if so, which channel it uses
iTFM =  movieData.getPackageIndex('TFMPackage');
if ~isempty(iTFM)
    tfmPack = movieData.getPackage(iTFM);
    forceProc = tfmPack.getProcess(4);
    dispProc = tfmPack.getProcess(2);

    dispFunParam = dispProc.funParams_; % forceProc.checkChannelOutput;
    iChanTFM = dispFunParam.ChannelIndex;
    % iAdhChan can be mistakenly input. It is reasonable to change it to
    % the other channel if it overlaps with iChanTFM
    if iAdhChan==iChanTFM && nChans==2
        iAdhChan = setdiff(1:nChans,iChanTFM);
        disp(['Adhesion channel index is automatically changed to ' num2str(iAdhChan) ' since ' ...
            num2str(iChanTFM) ' overlapped with it.']);
    end
    iAdditionalChan = setdiff(1:nChans,[iChanTFM, iAdhChan]);
    % Read TFM map
    tMap = forceProc.loadChannelOutput('output','tMapUnshifted'); % in Pa per pixel (1pix x 1pix)
    forceFA = cell(1,movieData.nFrames_);
    forceFC = cell(1,movieData.nFrames_);
    forceNA = cell(1,movieData.nFrames_);
    forceBGinCell = cell(1,movieData.nFrames_);
    forceBGoutCell = cell(1,movieData.nFrames_);
    tMax = 2000;
else
    iAdditionalChan = setdiff(1:nChans,iAdhChan);
end
if ~isempty(iAdditionalChan)
    ampTheOtherFA = cell(1,movieData.nFrames_);
    ampTheOtherFC = cell(1,movieData.nFrames_);
    ampTheOtherNA = cell(1,movieData.nFrames_);
end

psfSigma = getGaussianPSFsigma(movieData.numAperture_, 1, movieData.pixelSize_*1e-9, movieData.getChannel(iAdhChan).emissionWavelength_*1e-9);
if isempty(psfSigma)
    movieData.getChannel(iAdhChan).emissionWavelength_ = 568;
    disp('Adhesion channel emission wavelength is set to 568 nm. If this value is incorrect, please set up your fluorophore of the adhesion channel')
    psfSigma = getGaussianPSFsigma(movieData.numAperture_, 1, movieData.pixelSize_*1e-9, movieData.getChannel(iAdhChan).emissionWavelength_*1e-9);
end

%% --------------- Sub-resolution object detection ---------------%%
disp('Starting detecting isotropic Gaussians...')
roiMask = movieData.getROIMask;
nascentAdhInfo(movieData.nFrames_,1) = struct('xCoord',[],'yCoord',[],...
    'amp',[],'area',[],'NAdensity',[],'bandMask',[],'numberNA',[],'bandArea',[]);
focalAdhInfo(movieData.nFrames_,1) = struct('xCoord',[],'yCoord',[],...
    'amp',[],'area',[],'length',[],'meanFAarea',[],'medianFAarea',[]...
    ,'meanLength',[],'medianLength',[],'numberFA',[],'FAdensity',[],'cellArea',[]...
    ,'maskFA',[],'boundFA',[],'ecc',[],'width',[],'labelFA',[],'FAdensityPeri',[],...
    'FAdensityInside',[],'rP',[],'MOC',[],'fractionBlobInside',[],'fractionBlobOutside',[]);
jformat = ['%.' '3' 'd'];

pixSize = movieData.pixelSize_;
convertL = pixSize/1000;
convertArea = (pixSize/1000)^2;
minSize = round((500/pixSize)*(100/pixSize)); %adhesion limit=0.25 um2
minLengthFC = 500/pixSize;
minLengthFA = 2000/pixSize;
maxLengthFA = 30000/pixSize; % filters outliers
psAlpha = 0.01;

disp(['Adhesion channel was assumed to be channel ' num2str(iAdhChan) '.'])
disp('Results will be saved under:')
disp(outputFilePath);

% Structuring element used repeatedly below to stamp a small disk mask
% around each nascent-adhesion point source (see localDiskMask below).
seNA = strel('disk',2);

for j=1:movieData.nFrames_
    I = double(movieData.channels_(iAdhChan).loadImage(j));

    % --- Build the cell mask for this frame -----------------------------
    noMask = false;
    maskProc = []; % keep track of whether we actually have a mask process
    try
        iMaskProc = movieData.getProcessIndex('MaskRefinementProcess','askUser',false);
        maskProc = movieData.getProcess(iMaskProc);
        % if there are masks for more than one channel, combine them
        if sum(maskProc.checkChannelOutput)==1
            iMaskChan = find(maskProc.checkChannelOutput);
            mask = maskProc.loadChannelOutput(iMaskChan,j);
        elseif sum(maskProc.checkChannelOutput)>1 && (~isempty(iTFM) && ~ismember(iChanTFM, find(maskProc.checkChannelOutput)))
            % combine the multiple masks into one
            maskEach = arrayfun(@(x) maskProc.loadChannelOutput(x,j),find(maskProc.checkChannelOutput),'UniformOutput',false);
            maskAll = reshape(cell2mat(maskEach),size(I,1),size(I,2),[]);
            mask = any(maskAll,3);
        else
            % nChans==1, or the TFM channel isn't part of the mask set:
            % fall back to the adhesion channel's own mask.
            mask = maskProc.loadChannelOutput(iAdhChan,j);
        end
    catch
        mask = true(movieData.imSize_);
        noMask = true;
    end
    if ~isempty(indMask)
        % BUGFIX: previously this unconditionally called
        % maskProc.loadChannelOutput even when the try/catch above had
        % failed to find a MaskRefinementProcess (maskProc undefined),
        % which would throw an "undefined variable" error instead of the
        % intended behavior. Now we only combine in the extra mask
        % channel when a real mask process exists.
        if noMask || isempty(maskProc)
            warning('detectMovieNascentAdhesion:NoMaskProcess', ...
                'indMask (%d) was requested for frame %d, but no MaskRefinementProcess was found; skipping.', indMask, j);
        else
            maskComp = maskProc.loadChannelOutput(indMask,j);
            mask = mask | maskComp;
        end
    end

    maskAdhesion = blobSegmentThreshold(I,minSize,0,mask & roiMask(:,:,j));
    maskAdhesionFine = blobSegmentThreshold(I,0,0,mask & roiMask(:,:,j)); % mask for all adhesions without minSize

    % mask for band from edge
    if noMask
        ultimateMask = roiMask(:,:,j) & mask & maskAdhesionFine;
    elseif ~isempty(bandwidth)
        iMask = imcomplement(mask);
        distFromEdge = bwdist(iMask);
        bandwidth_pix = round(bandwidth*1000/pixSize);
        bandMask = distFromEdge <= bandwidth_pix;
        ultimateMask = bandMask & roiMask(:,:,j) & mask;
    else
        ultimateMask = roiMask(:,:,j) & mask;
    end

    [pstruct, maskNAs] = pointSourceDetection(I, psfSigma, ...
        'Alpha',psAlpha,'Mask',ultimateMask);

    % BUGFIX: xNA/yNA used to only be assigned inside "if ~isempty(pstruct)",
    % but were then passed unconditionally into refineAdhesionSegmentation
    % below. If pstruct came back empty and useRefinement was true, this
    % referenced undefined variables and crashed. Initialize them first.
    xNA = [];
    yNA = [];
    if ~isempty(pstruct)
        xNA = pstruct.x;
        yNA = pstruct.y;
    end
    if useRefinement
        maskAdhesion2 = refineAdhesionSegmentation(maskAdhesion,I,xNA,yNA);
    else
        maskAdhesion2 = maskAdhesion;
    end

    Adhs = regionprops(maskAdhesion2,'Centroid','Area','Eccentricity','PixelIdxList','MajorAxisLength','MinorAxisLength');
    FAlengthAll = arrayfun(@(x) x.MajorAxisLength, Adhs);
    adhLengthIdxFC = FAlengthAll>minLengthFC & FAlengthAll<minLengthFA;
    AdhsFCFA = Adhs(adhLengthIdxFC); % focal complexes + focal adhesions combined (used to build labelAdhesion)
    labelAdhesion = zeros(size(maskAdhesion2));
    for kk=1:numel(AdhsFCFA)
        labelAdhesion(AdhsFCFA(kk).PixelIdxList) = kk;
    end
    maskAdhesion2 = logical(labelAdhesion);

    adhLengthIdxFA = FAlengthAll>=minLengthFA & FAlengthAll<maxLengthFA;
    AdhsFA = Adhs(adhLengthIdxFA);
    labelAdhesionFA = zeros(size(maskAdhesion2));
    for kk=1:numel(AdhsFA)
        labelAdhesionFA(AdhsFA(kk).PixelIdxList) = kk;
    end

    AdhsFC = Adhs(adhLengthIdxFC);
    labelAdhesionFC = zeros(size(maskAdhesion2));
    for kk=1:numel(AdhsFC)
        labelAdhesionFC(AdhsFC(kk).PixelIdxList) = kk;
    end

    maskAdhesionFA = logical(labelAdhesionFA);
    maskAdhesionFC = maskAdhesion2 & ~maskAdhesionFA; % (was numeric .* on logicals)
    maskAdhesionAll = maskAdhesionFA | maskAdhesionFC;

    % Point sources too close to FAs are disregarded as "true NAs"
    if ~isempty(pstruct)
        indInside = maskVectors(xNA,yNA,bwmorph(maskAdhesionAll,'dilate',10));
        indTrueNAs = ~indInside;
        idxSigCCP = pstruct.A>0 & indTrueNAs';
        nascentAdhInfo(j).xCoord = [round(pstruct.x(idxSigCCP)'), round(pstruct.x_pstd(idxSigCCP)')];
        nascentAdhInfo(j).yCoord = [round(pstruct.y(idxSigCCP)'), round(pstruct.y_pstd(idxSigCCP)')];
        nascentAdhInfo(j).amp = [pstruct.A(idxSigCCP)', pstruct.A_pstd(idxSigCCP)'];
        if ~isempty(bandwidth)
            nascentAdhInfo(j).bandMask = bandMask;
        end
        nascentAdhInfo(j).numberNA = length(pstruct.x(idxSigCCP));
        nascentAdhInfo(j).bandArea = sum(ultimateMask(:))*convertArea; % in um^2
        nascentAdhInfo(j).NAdensity = nascentAdhInfo(j).numberNA/nascentAdhInfo(j).bandArea; % number per um2
    else
        idxSigCCP = false(0,1);
        nascentAdhInfo(j).xCoord = [];
        nascentAdhInfo(j).yCoord = [];
        nascentAdhInfo(j).amp = [];
        nascentAdhInfo(j).numberNA = 0;
        nascentAdhInfo(j).NAdensity = NaN; % number per um2
    end

    % --- FA / FC info ----------------------------------------------------
    numAdhs = length(Adhs);
    boundFAs = bwboundaries(maskAdhesion2);
    for k=1:numAdhs
        focalAdhInfo(j).xCoord(k,1) = round(Adhs(k).Centroid(1));
        focalAdhInfo(j).yCoord(k,1) = round(Adhs(k).Centroid(2));
        focalAdhInfo(j).area(k,1) = Adhs(k).Area*convertArea; %in um2
        focalAdhInfo(j).length(k,1) = Adhs(k).MajorAxisLength*convertL; %in um
        focalAdhInfo(j).width(k,1) = Adhs(k).MinorAxisLength*convertL;
        focalAdhInfo(j).amp(k,1) = mean(I(Adhs(k).PixelIdxList));
        focalAdhInfo(j).ecc(k,1) = Adhs(k).Eccentricity;
    end
    focalAdhInfo(j).boundFA = boundFAs;
    focalAdhInfo(j).numberFA = numAdhs;
    focalAdhInfo(j).meanFAarea = mean(focalAdhInfo(j).area); %in um2
    focalAdhInfo(j).medianFAarea = median(focalAdhInfo(j).area); %in um2
    focalAdhInfo(j).meanLength = mean(focalAdhInfo(j).length); %in um
    focalAdhInfo(j).medianLength = median(focalAdhInfo(j).length); %in um
    focalAdhInfo(j).cellArea = sum(mask(:))*convertArea; % in um^2
    focalAdhInfo(j).FAdensity = numAdhs/focalAdhInfo(j).cellArea; % number per um2
    focalAdhInfo(j).maskFA = maskAdhesion2;
    focalAdhInfo(j).labelFA = labelAdhesion;

    maskOnlyBand = ultimateMask;
    bandArea = sum(maskOnlyBand(:))*convertArea; % in um^2
    indFAsAtEdge = false(numAdhs,1);
    for k=1:numAdhs
        if maskOnlyBand(round(focalAdhInfo(j).yCoord(k)),round(focalAdhInfo(j).xCoord(k)))
            indFAsAtEdge(k) = true;
        end
    end

    focalAdhInfo(j).FAdensityPeri = sum(indFAsAtEdge)/bandArea; % number per um2
    focalAdhInfo(j).FAdensityInside = (numAdhs-sum(indFAsAtEdge))/(focalAdhInfo(j).cellArea-bandArea); % number per um2
    focalAdhInfo(j).FAareaPeri = arrayfun(@(x) x.Area, Adhs(indFAsAtEdge))*convertArea;
    focalAdhInfo(j).FAlengthPeri = arrayfun(@(x) x.MajorAxisLength, Adhs(indFAsAtEdge))*convertL;

    numFAs = numel(AdhsFA);
    numFCs = numAdhs - numFAs;
    numNAs = nascentAdhInfo(j).numberNA;

    % --- Optional: read force / other-channel intensity per adhesion ----
    if nChans>1 && (~isempty(iTFM) || ~isempty(iAdditionalChan))
        if ~isempty(iTFM)
            curTmap = tMap(:,:,j);
            for ii=1:numFAs
                curAdhMaskDilated = bwmorph(labelAdhesionFA==ii,'dilate',1);
                forceFA{j}(ii) = mean(curTmap(curAdhMaskDilated));
            end
            for ii=1:numFCs
                curAdhMaskDilated = bwmorph(labelAdhesionFC==ii,'dilate',1);
                forceFC{j}(ii) = mean(curTmap(curAdhMaskDilated));
            end
            for ii=1:numNAs
                % Was four duplicated "cutA/B/C/D" blocks scattered
                % through this function; consolidated into
                % localDiskMask() (defined at the bottom of this file) so
                % the boundary-clipping logic exists in exactly one
                % place.
                curAdhMask = localDiskMask(nascentAdhInfo(j).yCoord(ii,1), nascentAdhInfo(j).xCoord(ii,1), seNA, size(labelAdhesionFC));
                curAdhMaskDilated = bwmorph(curAdhMask,'dilate',1);
                forceNA{j}(ii) = mean(curTmap(curAdhMaskDilated));
            end

            % Background force sampling inside the cell
            neighborDistUm = 1; % in um
            curForceBGinCell = [];
            cellMask = roiMask(:,:,j) & mask;
            bgMask = roiMask(:,:,j) & ~mask;
            while isempty(curForceBGinCell) && neighborDistUm > 0
                neighborDistUm = neighborDistUm/2; % in um
                neighborDistPix = round(neighborDistUm/(movieData.pixelSize_*0.001)); % in pixel
                maskAdhesion2dilated = bwmorph(maskAdhesion2,'dilate',neighborDistPix);
                maskNAsDil = bwmorph(maskNAs,'dilate',neighborDistPix);
                curForceBGinCell = curTmap(~maskAdhesion2dilated & ~maskNAsDil & cellMask)';
            end
            areaThres = mean(focalAdhInfo(j).area);
            if areaThres>1
                areaThres = round(areaThres);
                if ~isempty(curForceBGinCell)
                    nBins = floor(length(curForceBGinCell)/areaThres);
                    for ii=1:nBins
                        if ii<nBins
                            forceBGinCell{j}(ii) = mean(curForceBGinCell((ii-1)*areaThres+1:ii*areaThres));
                        else
                            forceBGinCell{j}(ii) = mean(curForceBGinCell((ii-1)*areaThres+1:end));
                        end
                    end
                end
            else
                nDS = round(numel(curForceBGinCell)/600);
                if nDS>1
                    forceBGinCell{j} = curForceBGinCell(:, 1:nDS:end);
                else
                    forceBGinCell{j} = curForceBGinCell;
                end
            end
            curForceBGoutCell = curTmap(~maskAdhesion2dilated & bgMask)';
            if areaThres>1
                nBins = floor(length(curForceBGoutCell)/areaThres);
                for ii=1:nBins
                    if ii<nBins
                        forceBGoutCell{j}(ii) = mean(curForceBGoutCell((ii-1)*areaThres+1:ii*areaThres));
                    else
                        forceBGoutCell{j}(ii) = mean(curForceBGoutCell((ii-1)*areaThres+1:end));
                    end
                end
            else
                nDS = round(numel(curForceBGoutCell)/600);
                if nDS>1
                    forceBGoutCell{j} = curForceBGoutCell(:, 1:nDS:end);
                else
                    forceBGoutCell{j} = curForceBGoutCell;
                end
            end
        end

        if ~isempty(iAdditionalChan)
            chan2 = movieData.getChannel(iAdditionalChan(1));
            curImg2 = chan2.loadImage(j);
            maskAdhesionDilated = bwmorph(maskAdhesion,'dilate',5);
            cellMask = roiMask(:,:,j) & mask;
            M_bg = ~maskAdhesionDilated & cellMask;
            Ibg = mean(curImg2(M_bg));
            for ii=1:numAdhs
                curAdhMaskDilated = bwmorph(labelAdhesion==ii,'dilate',1);
                focalAdhInfo(j).ampTheOther(ii) = mean(curImg2(curAdhMaskDilated)) - Ibg;
            end
            for ii=1:numFAs
                ampTheOtherFA{j}(ii) = mean(curImg2(labelAdhesionFA==ii)) - Ibg;
            end
            for ii=1:numFCs
                ampTheOtherFC{j}(ii) = mean(curImg2(labelAdhesionFC==ii)) - Ibg;
            end
            for ii=1:numNAs
                curAdhMask = localDiskMask(nascentAdhInfo(j).yCoord(ii,1), nascentAdhInfo(j).xCoord(ii,1), seNA, size(labelAdhesionFC));
                ampTheOtherNA{j}(ii) = mean(curImg2(curAdhMask)) - Ibg;
            end
        end

        % --- Colocalization analysis (TFM vs adhesion channel) ----------
        if ~isempty(iTFM)
            curTmap = tMap(:,:,j);
            cellMask2 = bwmorph(cellMask,'dilate',5) & roiMask(:,:,j);
            [~,xBins] = histcounts(I(cellMask2));
            [~,yBins] = histcounts(curTmap(cellMask2));
            rP = corr(I(cellMask2), curTmap(cellMask2));
            products = double(I(cellMask2)).*double(curTmap(cellMask2));
            redsq = double(I(cellMask2)).^2;
            greensq = double(curTmap(cellMask2)).^2;
            MOC = sum(products(:))/sqrt(sum(redsq(:))*sum(greensq(:)));

            if plotGraphTFM
                hHist2D = figure; hold on
                densityplot(I(cellMask2), curTmap(cellMask2), xBins, yBins,'DisplayFunction', @log);
                colormap jet
                hCBar = colorbar;
                hCBar.Label.String = 'Counts (10^x )';
                ylabel('Traction (Pa)')
                xlabel('Adhesion Intensity (A.U.)')
                text(xBins(round(0.09*length(xBins))),yBins(round(0.95*length(yBins))),....
                    ['Pearson''s corr: ' num2str(rP)], 'Color', 'w')
                text(xBins(round(0.09*length(xBins))),yBins(round(0.85*length(yBins))),...
                    ['Mander''s coeff: ' num2str(MOC)], 'Color', 'w')
                hHist2D.Units = 'inch';
                hHist2D.Position(3) = 3; hHist2D.Position(4) = 2.5;
                print(hHist2D, fullfile(figPath,'scatter2Dhist.eps'),'-depsc')
                savefig(hHist2D, fullfile(figPath,'scatter2Dhist'),'-v7.3')
                print(hHist2D, fullfile(figPath,'scatter2Dhist'),'-dtiff')
                close(hHist2D)
            end
            tableCorr = table([rP; MOC],'RowNames',{'rP', 'MOC'});
            writetable(tableCorr, fullfile(dataPath,'corrValues.csv'),'WriteRowNames',true)
            focalAdhInfo(j).rP = rP;
            focalAdhInfo(j).MOC = MOC;

            % Segment the TFM map ("force blobs") and compare to cell mask
            cellMask3 = bwmorph(cellMask,'dilate',100) & bwmorph(roiMask(:,:,j),'erode',15);
            maskForceBlob = blobSegmentThresholdTFM(curTmap,minSize,false,cellMask3);
            blobPixelsAll = sum(maskForceBlob(:));
            blobInside = sum(maskForceBlob(cellMask));
            blobOutside = sum(maskForceBlob(~cellMask));
            fractionBlobInside = blobInside/blobPixelsAll;
            fractionBlobOutside = blobOutside/blobPixelsAll;
            focalAdhInfo(j).fractionBlobInside = fractionBlobInside;
            focalAdhInfo(j).fractionBlobOutside = fractionBlobOutside;

            if plotGraphTFM
                hBarFrac = figure; bar(categorical({'Inside','Outside'}), [fractionBlobInside fractionBlobOutside])
                hBarFrac.Units = 'inch';
                hBarFrac.Position(3) = 3; hBarFrac.Position(4) = 2.5;
                ylim([0 1]); title({'fraction of force blobs'; 'inside the cell or outside'})

                % NOTE: renamed from the original's reused "combI" (which
                % was also used later, for a completely different overlay,
                % under the same name) to forceBlobOverlay for clarity.
                forceBlobOverlay = zeros([size(cellMask) 3]);
                forceBlobOverlay(:,:,1) = 0.4*maskForceBlob.*cellMask + 0.6*cellMask;
                forceBlobOverlay(:,:,2) = 0.7*maskForceBlob.*~cellMask + 0.6*cellMask - 0.5*maskForceBlob.*cellMask;
                forceBlobOverlay(:,:,3) = -0.5*maskForceBlob.*cellMask + 0.6*cellMask;
                hBlob = figure; imshow(forceBlobOverlay,[]); hold on
                print(hBlob, fullfile(figPath,'forceBlobOverlay.eps'),'-depsc')
                savefig(hBlob, fullfile(figPath,'forceBlobOverlay'),'-v7.3')
                print(hBlob, fullfile(figPath,'forceBlobOverlay'),'-dtiff')
                close(hBlob)
                close(hBarFrac)

                hTFMBlob = figure;
                imshow(curTmap, [0 tMax]), colormap jet
                hC = colorbar('east');
                hC.Color = 'w'; hC.Position(3:4) = [0.03 0.8]; hC.Position(2) = 0.1;
                hold on
                [B,~,nBD] = bwboundaries(cellMask,'noholes');
                for kk=1:nBD
                    boundary = B{kk};
                    plot(boundary(:,2), boundary(:,1), 'w', 'LineWidth', 2)
                end
                [forceBlobIndiv,~,nBlobs] = bwboundaries(maskForceBlob,4,'noholes');
                for kk=1:nBlobs
                    boundary = forceBlobIndiv{kk};
                    plot(boundary(:,2), boundary(:,1), 'Color','m', 'LineWidth', 2)
                end
                print(hTFMBlob, fullfile(figPath,'tractionMapWithForceBlobs.eps'),'-depsc')
                savefig(hTFMBlob, fullfile(figPath,'tractionMapWithForceBlobs'),'-v7.3')
                print(hTFMBlob, fullfile(figPath,'tractionMapWithForceBlobs'),'-dtiff')
                close(hTFMBlob)
            end
        end
    end

    % --- Plotting detected adhesions -------------------------------------
    if plotGraph
        h1 = figure;
        maxI = quantile(I(:),0.999); minI = quantile(I(:),0.01);
        dI = (double(I)-minI)/(maxI-minI);
        naFaOverlay = zeros([size(I) 3]);
        naFaOverlay(:,:,1) = ~maskAdhesionFA.*dI+maskAdhesionFA.*(0.4*dI+double(maskAdhesionFA)*.5);
        naFaOverlay(:,:,2) = ~maskAdhesionFA.*~maskAdhesionFC.*dI...
            +maskAdhesionFC.*(0.4*dI+double(maskAdhesionFC)*.6)...
            +maskAdhesionFA.*(0.4*dI);
        naFaOverlay(:,:,3) = ~maskAdhesionFA.*dI+maskAdhesionFA.*(0.4*dI);
        imshow(naFaOverlay,[]); hold on
        boundBand = bwboundaries(maskOnlyBand);
        nBDs = numel(boundBand);
        for kk=1:nBDs
            boundary = boundBand{kk};
            plot(boundary(:,2), boundary(:,1), 'Color','w', 'LineWidth', 1)
        end
        if ~isempty(pstruct)
            plot(pstruct.x(idxSigCCP),pstruct.y(idxSigCCP),'yo','MarkerSize',4)
        end
        fname = fullfile(tifPath, sprintf('imgNAFA%0*s.tif', length(jformat), j));
        ax = get(h1,'CurrentAxes');
        exportgraphics(ax, fname, 'Resolution', 300, 'BackgroundColor','current');
        savefig(h1, fullfile(figPath, ['imgNAFA' num2str(j,jformat)]),'-v7.3')
        hold off

        if ~isempty(iTFM) && plotGraphTFM
            min1 = quantile(curTmap(:),0.01);
            max90 = quantile(curTmap(:),0.99);
            imshow(curTmap, [min1 max90]), colormap jet
            hC = colorbar('east');
            hC.Color = 'w'; hC.Position(3:4) = [0.03 0.8]; hC.Position(2) = 0.1;
            hold on
            [B,~,nBD] = bwboundaries(cellMask,'noholes');
            for kk=1:nBD
                boundary = B{kk};
                plot(boundary(:,2), boundary(:,1), 'w', 'LineWidth', 2)
            end
            [adhBoundFC,~,nFCplot] = bwboundaries(maskAdhesionFC,4,'noholes');
            for kk=1:nFCplot
                boundary = adhBoundFC{kk};
                plot(boundary(:,2), boundary(:,1), 'Color',[255/255 153/255 51/255], 'LineWidth', 0.5)
            end
            [adhBoundFA,~,nFAplot] = bwboundaries(maskAdhesionFA,4,'noholes');
            for k = 1:nFAplot
                adhBoundary = adhBoundFA{k};
                plot(adhBoundary(:,2), adhBoundary(:,1), 'm', 'LineWidth', 0.5)
            end
            if ~isempty(pstruct)
                plot(pstruct.x(idxSigCCP),pstruct.y(idxSigCCP),'yo')
            end
            print(h1, fullfile(figPath,'tractionMapWithAdhesions.eps'),'-depsc')
            savefig(h1, fullfile(figPath,'tractionMapWithAdhesions'),'-v7.3')
            print(h1, fullfile(figPath,'tractionMapWithAdhesions'),'-dtiff')
        end
        close(h1)
    end

    if ~isempty(pstruct)
        disp(['detected ' num2str(numel(pstruct.x)) ' nascent adhesions, '  num2str(numFCs) ' focal complexes and ' num2str(numFAs) ' focal adhesions  for ' num2str(j) 'th frame.'])
    else
        disp(['detected zero nascent adhesion and ' num2str(numAdhs) ' focal adhesions for ' num2str(j) 'th frame.'])
    end
end

%% --------------- Save results ---------------%%
if ~isempty(iTFM)
    forceGroup = {forceFA, forceFC, forceNA, forceBGinCell, forceBGoutCell};
    nameList = {'FA', 'FC', 'NA', 'BG_inside', 'BG_outside'};
    forceGroupCell = cellfun(@(x) cell2mat(x),forceGroup,'unif',false);
    if plotGraphTFM
        h1 = figure;
        boxPlotCellArray(forceGroupCell,nameList,1,false,false);
        ylabel('Force magnitude (Pa)')
        title('Force per adhesion type')
        print(h1, fullfile(figPath,'forcePerAdhesionType.eps'),'-depsc')
        savefig(h1, fullfile(figPath,'forcePerAdhesionType'),'-v7.3')
        print(h1, fullfile(figPath,'forcePerAdhesionType'),'-dtiff')
        close(h1)
    end
    save(fullfile(dataPath,'forcePerAdhesionType.mat'),'forceFA', 'forceFC', 'forceNA', 'forceBGinCell', 'forceBGoutCell');
    tableForcePerAdhesionType = table(forceGroupCell','RowNames',nameList);
    writetable(tableForcePerAdhesionType, fullfile(dataPath,'forcePerAdhesionType.csv'),'WriteRowNames',true)
    tableBlobFrac = table([focalAdhInfo.fractionBlobInside; focalAdhInfo.fractionBlobOutside],'RowNames',{'Inside','Outside'});
    writetable(tableBlobFrac, fullfile(dataPath,'tableBlobFrac.csv'),'WriteRowNames',true)
else
    forceGroupCell = [];
end
if ~isempty(iAdditionalChan)
    ampTheOtherGroup = {ampTheOtherFA, ampTheOtherFC, ampTheOtherNA};
    save(fullfile(dataPath,'ampTheOtherPerAdhesionType.mat'),'ampTheOtherFA', 'ampTheOtherFC', 'ampTheOtherNA', 'ampTheOtherGroup');
end
save(fullfile(dataPath,'AdhInfo.mat'),'nascentAdhInfo','focalAdhInfo','-v7.3');
disp('Finished detecting objects...')

end

%% --------------- Local helper functions ---------------%%
function m = localDiskMask(yCenter, xCenter, se, imgSize)
% localDiskMask stamps the neighborhood of a structuring element (e.g.
% strel('disk',2)) into an otherwise-false mask of size imgSize, centered
% at (xCenter,yCenter), clipping safely at the image boundary.
%
% This replaces four copies of the same hand-rolled "cutA/cutB/cutC/cutD"
% boundary-clipping logic that used to be duplicated inline (once for
% reading force values at NAs, once for reading the other-channel
% intensity at NAs, in each frame of the loop). Keeping the logic in one
% place makes it easier to verify and to reuse.
nbhd = se.Neighborhood;
r = (size(nbhd,1)-1)/2; % radius (2 for strel('disk',2), whose Neighborhood is 5x5)

yLo = max(1, yCenter-r);
yHi = min(imgSize(1), yCenter+r);
xLo = max(1, xCenter-r);
xHi = min(imgSize(2), xCenter+r);

rowOffset = yLo - (yCenter-r); % how much got clipped off the top
colOffset = xLo - (xCenter-r); % how much got clipped off the left

m = false(imgSize);
m(yLo:yHi, xLo:xHi) = nbhd(1+rowOffset : 1+rowOffset+(yHi-yLo), ...
                            1+colOffset : 1+colOffset+(xHi-xLo));
end