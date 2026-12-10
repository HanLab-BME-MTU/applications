%% filopodiaForceBatch
% Batch comparison of FilopodiaForcePackage results across conditions
% (e.g. WT, ArhGAP39KO, 1YA).
%
% Loads FilopodiaStatisticsProcess (P6) output (filoStats.mat) from every
% movie in every condition's MovieList, then compares between conditions:
%   - filopodia count per cell (per-movie scalar)
%   - length, lifetime, protrusion/retraction speed, persistence (per-filopodium pooled)
%   - traction at tip / shaft / base, talin at tip / base (per-filopodium pooled)
%   - tip axial traction, length-normalized shaft profiles (traction/axial/talin)
%
% Mirrors strainEnergyBatch layout: boxPlotCellArray + CSV + EPS/fig/tif.
% Stats output is raw data + boxplots only (no significance test).
% Sangyoon J. Han / 2026

%% open necessary MLs
[pathAnalysisAll, MLNames, groupNames, usedSelectedFoldersMat, specificName] = chooseSelectedFolders;
numConditions = numel(pathAnalysisAll);
for k = 1:numConditions
    MLAll(k) = MovieList.load([pathAnalysisAll{k} filesep MLNames{k}]); %#ok<SAGROW>
end

%% Output
rootAnalysis = pwd;
figPath  = [rootAnalysis '/AnalysisSummary_Filopodia' specificName '/Figs'];  mkdir(figPath)
dataPath = [rootAnalysis '/AnalysisSummary_Filopodia' specificName '/Data'];  mkdir(dataPath)

%% group containers (one cell per condition)
% per-movie scalars
count_Group        = cell(numConditions,1);   % # filopodia per movie

% per-filopodium pooled (cell per condition -> {Nmovies x 1} -> vector per movie)
L_Group            = cell(numConditions,1);    % mean length (nm)
Lmax_Group         = cell(numConditions,1);
lifetime_Group     = cell(numConditions,1);    % s
vProt_Group        = cell(numConditions,1);    % nm/s
vRet_Group         = cell(numConditions,1);    % nm/s (negative)
persistence_Group  = cell(numConditions,1);
netElong_Group     = cell(numConditions,1);

tipForce_Group     = cell(numConditions,1);    % Pa
tipAxial_Group     = cell(numConditions,1);    % Pa
shaftForce_Group   = cell(numConditions,1);    % Pa
baseForce_Group    = cell(numConditions,1);    % Pa
tipTalin_Group     = cell(numConditions,1);
baseTalin_Group    = cell(numConditions,1);
shaftTalin_Group   = cell(numConditions,1);

% length-normalized shaft profiles: per condition, accumulate columns (one per filopodium)
normForce_Group     = cell(numConditions,1);
normAxial_Group     = cell(numConditions,1);
normTalin_Group     = cell(numConditions,1);
sN_ref = [];   % common normalized arc-length grid

% cell-edge traction (per-movie scalars) and tip force kinetics (per-filopodium), from P5
edgeFields = {'magMean','normalMean','tangAbsMean','interiorMagMean','filoZoneMagMean','bgMagMean','bgMag95','snrEdge','snrInterior','cellMag95','snrPeak'};
kinFields  = {'peakForce','amplitude','loadingRate','riseTime_s','holdTime_s','halfWidth_s', ...
              'decayTime_s','decayRate','riseFrac','holdFrac','decayFrac', ...
              'lagForcePeakVsLmax_s','xcorrLag_s','xcorrPeak','xcorr0','talinCentroid','talinTipBaseRatio'};
edgeG = struct(); for q = 1:numel(edgeFields), edgeG.(edgeFields{q}) = cell(numConditions,1); end
kinG  = struct(); for q = 1:numel(kinFields),  kinG.(kinFields{q})  = cell(numConditions,1); end
releaseFrac_Group = cell(numConditions,1);   % per movie: fraction of analyzed filopodia with observed release
riseFrac_Group    = cell(numConditions,1);   % per movie: fraction with observed rise
nKin_Group        = cell(numConditions,1);   % per movie: # filopodia in kinetics analysis
ccf_Group     = cell(numConditions,1);       % nLag x nFilo, talin-force cross-correlation
aligned_Group = cell(numConditions,1);       % nT x nFilo, peak-aligned normalized force
dtRef = [];                                  % common time step (s) for ccf / aligned traces
kinMaxLag = 10; alignHalfWin = 30;           % frames

dtAll = cell(numConditions,1);               % frame interval (s) of every movie
% filopodia states (extending / stalled / retracting), from P5 'states'
stMetrics = {'tipForce','baseForce','localEdgeForce','tipTalinN','baseTalinN','localEdgeTalinN','talinCentroid'};
stFields  = [{'fracExt','fracStall','fracRetr','edgeVelMed','tipTalinN_mean','baseTalinN_mean','basePaPerTalin', ...
    'r_centroid_tipVel','r_tipTalin_tipVel','r_tipForce_tipVel','r_baseForce_edgeVel','r_baseTalin_baseForce'}, ...
    strcat(stMetrics,'_ext'), strcat(stMetrics,'_stall'), strcat(stMetrics,'_retr'), strcat('dExtRetr_',stMetrics)];
stG = struct(); for q = 1:numel(stFields), stG.(stFields{q}) = cell(numConditions,1); end
N = zeros(numConditions,1);

for ii = 1:numConditions
    curML = MLAll(ii);
    curMovies = curML.movies_;
    N(ii) = numel(curMovies);

    curCount = nan(N(ii),1);
    [curL,curLmax,curLife,curVp,curVr,curPers,curNet] = deal(cell(N(ii),1));
    [curTipF,curTipA,curShaftF,curBaseF,curTipI,curBaseI,curShaftI] = deal(cell(N(ii),1));
    curNF = []; curNA = []; curNT = [];
    curEdge = struct(); for q = 1:numel(edgeFields), curEdge.(edgeFields{q}) = nan(N(ii),1); end
    curKin  = struct(); for q = 1:numel(kinFields),  curKin.(kinFields{q})  = cell(N(ii),1); end
    curRel = nan(N(ii),1); curRise = nan(N(ii),1); curNKin = nan(N(ii),1);
    curCCF = []; curAl = [];
    curSt = struct(); for q = 1:numel(stFields), curSt.(stFields{q}) = cell(N(ii),1); end

    for k = 1:N(ii)
        curMovie = curMovies{k};
        dtk = curMovie.timeInterval_; if isempty(dtk), dtk = NaN; end
        dtAll{ii}(k,1) = dtk; %#ok<SAGROW>
        iProc = curMovie.getProcessIndex('FilopodiaStatisticsProcess',1,0);
        if isempty(iProc), warning('Movie %d in cond %d has no FilopodiaStatisticsProcess.',k,ii); continue; end
        proc = curMovie.getProcess(iProc);

        sFile = proc.outFilePaths_{1,1};
        if isempty(sFile)||exist(sFile,'file')~=2
            sFile = fullfile(proc.funParams_.OutputDirectory,'filoStats.mat');
        end
        if exist(sFile,'file')~=2, warning('No filoStats.mat for movie %d cond %d.',k,ii); continue; end
        S = load(sFile,'stats'); st = S.stats;

        curCount(k)   = st.nFilopodia;
        curL{k}       = st.pooled.Lmean_nm(:);
        curLife{k}    = st.pooled.lifetime_s(:);
        curVp{k}      = st.pooled.vProt_nmps(:);
        curVr{k}      = st.pooled.vRet_nmps(:);
        curPers{k}    = st.pooled.persistence(:);
        curNet{k}     = st.pooled.netElong_nm(:);
        curTipF{k}    = st.pooled.tipForceMean(:);
        curTipA{k}    = st.pooled.tipAxialMean(:);
        curTipI{k}    = st.pooled.tipTalinMean(:);

        % per-filopodium fields not in pooled: pull from perFilo
        pf = st.perFilo;
        curLmax{k}   = [pf.Lmax_nm]';
        curShaftF{k} = [pf.shaftForceMean]';
        curBaseF{k}  = [pf.baseForceMean]';
        curBaseI{k}  = [pf.baseTalinMean]';
        curShaftI{k} = [pf.shaftTalinMean]';

        % normalized profiles
        if isfield(st,'normProfile') && st.normProfile.nFilo > 0
            np = st.normProfile;
            if isempty(sN_ref), sN_ref = np.sN(:); end
            curNF = [curNF, np.force];       %#ok<AGROW>
            curNA = [curNA, np.forceAxial];  %#ok<AGROW>
            curNT = [curNT, np.talin];       %#ok<AGROW>
        end

        % ---- P5 extras: cell-edge traction + tip force kinetics ----
        iSmp = curMovie.getProcessIndex('FilopodiaSamplingProcess',1,0);
        if isempty(iSmp), continue; end
        smpProc = curMovie.getProcess(iSmp);
        pFile = smpProc.outFilePaths_{1,1};
        if isempty(pFile)||exist(pFile,'file')~=2
            pFile = fullfile(smpProc.funParams_.OutputDirectory,'filoSamples.mat');
        end
        if exist(pFile,'file')~=2, continue; end
        pv = who('-file', pFile);
        if ismember('edgeTraction',pv)
            Se = load(pFile,'edgeTraction'); et = Se.edgeTraction;
            if isstruct(et) && isfield(et,'summary')
                for q = 1:numel(edgeFields)
                    if isfield(et.summary, edgeFields{q}), curEdge.(edgeFields{q})(k) = et.summary.(edgeFields{q}); end
                end
            end
        else
            warning('filopodiaForceBatch:noEdge','Movie %d cond %d: no edgeTraction in P5 output (re-run P5).',k,ii);
        end
        if ismember('states',pv)
            Ss = load(pFile,'states');
            if isstruct(Ss.states) && isfield(Ss.states,'filo') && ~isempty(Ss.states.filo)
                for q = 1:numel(stFields), curSt.(stFields{q}){k} = [Ss.states.filo.(stFields{q})]'; end
            end
        else
            warning('filopodiaForceBatch:noStates','Movie %d cond %d: no states in P5 output (re-run P5).',k,ii);
        end
        if ismember('kinetics',pv)
            Sk = load(pFile,'kinetics'); kin = Sk.kinetics;
            if isstruct(kin) && ~isempty(kin)
                for q = 1:numel(kinFields), curKin.(kinFields{q}){k} = [kin.(kinFields{q})]'; end
                curRel(k)  = mean([kin.releaseObserved]);
                curRise(k) = mean([kin.riseObserved]);
                curNKin(k) = numel(kin);
                if isempty(dtRef), dtRef = kin(1).dt; end
                lagGrid = (-kinMaxLag:kinMaxLag)'*dtRef;
                alGrid  = (-alignHalfWin:alignHalfWin)'*dtRef;
                for m = 1:numel(kin)
                    cc = kin(m).ccf(:); cl = kin(m).ccfLags_s(:);
                    okc = isfinite(cc);
                    col = nan(numel(lagGrid),1);
                    if nnz(okc) >= 2, col = interp1(cl(okc), cc(okc), lagGrid, 'linear', NaN); end
                    curCCF = [curCCF, col]; %#ok<AGROW>
                    af = kin(m).alignedF(:); at = kin(m).alignedT_s(:);
                    oka = isfinite(af);
                    col = nan(numel(alGrid),1);
                    if nnz(oka) >= 2, col = interp1(at(oka), af(oka), alGrid, 'linear', NaN); end
                    curAl = [curAl, col]; %#ok<AGROW>
                end
            else
                curNKin(k) = 0;
            end
        end
    end

    count_Group{ii}       = curCount;
    L_Group{ii}           = curL;
    Lmax_Group{ii}        = curLmax;
    lifetime_Group{ii}    = curLife;
    vProt_Group{ii}       = curVp;
    vRet_Group{ii}        = curVr;
    persistence_Group{ii} = curPers;
    netElong_Group{ii}    = curNet;
    tipForce_Group{ii}    = curTipF;
    tipAxial_Group{ii}    = curTipA;
    shaftForce_Group{ii}  = curShaftF;
    baseForce_Group{ii}   = curBaseF;
    tipTalin_Group{ii}    = curTipI;
    baseTalin_Group{ii}   = curBaseI;
    shaftTalin_Group{ii}  = curShaftI;
    normForce_Group{ii}   = curNF;
    normAxial_Group{ii}   = curNA;
    normTalin_Group{ii}   = curNT;
    for q = 1:numel(edgeFields), edgeG.(edgeFields{q}){ii} = curEdge.(edgeFields{q}); end
    for q = 1:numel(kinFields),  kinG.(kinFields{q}){ii}  = curKin.(kinFields{q});  end
    for q = 1:numel(stFields), stG.(stFields{q}){ii} = curSt.(stFields{q}); end
    releaseFrac_Group{ii} = curRel; riseFrac_Group{ii} = curRise; nKin_Group{ii} = curNKin;
    ccf_Group{ii} = curCCF; aligned_Group{ii} = curAl;
end
disp('Loading done')

%% group names (same logic as strainEnergyBatch)
if usedSelectedFoldersMat
    groupNames2 = groupNames;
    for ii = 1:numConditions
        [~, finalFolder] = fileparts(pathAnalysisAll{ii});
        groupNames{ii} = finalFolder;
    end
    nameList = groupNames';
    if any(cellfun(@isempty,nameList))
        nameList = MLNames;
        if numel(nameList)>1 && strcmp(nameList{1},nameList{2})
            for ii = 1:numConditions
                curPath = fileparts(pathAnalysisAll{ii});
                [~,nameList{ii}] = fileparts(curPath);
            end
        end
    end
    [uniqueNames, ~, idx] = unique(nameList,'stable'); %#ok<ASGLU>
    counts = accumarray(idx(:),1);
    if any(counts>1), nameList = groupNames2'; end
else
    nameList = groupNames';
end

%% ---- representative-movie segmentation overlay on talin (visual QC) ----
try
    repInfo = filopodiaRepOverlay(MLAll, nameList, figPath, ...
        'ChannelIndex', 1, 'Frame', 'mid', 'Select', 'medianCount'); %#ok<NASGU>
    save([dataPath filesep 'representativeMovies.mat'],'repInfo');
catch ME
    id = ME.identifier; if isempty(id), id = 'filopodiaForceBatch:repOverlayFailed'; end
    warning(id, 'Representative overlay failed: %s', ME.message);
end

%% ---- helper for pooled per-filopodium box plots ----
plotPooled = @(G,ylab,ttl,fname) localBoxPooled(G,nameList,ylab,ttl,figPath,dataPath,fname);

%% counts per cell (per-movie scalar)
count_CellArray = cellfun(@(x) x(:), count_Group, 'unif', false);
h1 = figure; boxPlotCellArray(count_CellArray,nameList,1,false,true);
ylabel('# filopodia per cell'); title('Filopodia count per cell');
saveAll(h1,figPath,'filopodiaCount');
writetable(table(count_CellArray,'RowNames',nameList), [dataPath '/filopodiaCount.csv'],'WriteRowNames',true);

%% geometry / dynamics
plotPooled(L_Group,           'Mean length (nm)',            'Filopodia length',               'length');
plotPooled(Lmax_Group,        'Max length (nm)',             'Filopodia max length',           'lengthMax');
plotPooled(lifetime_Group,    'Lifetime (s)',                'Filopodia lifetime',             'lifetime');
plotPooled(vProt_Group,       'Protrusion speed (nm/s)',     'Protrusion speed',               'vProt');
plotPooled(vRet_Group,        'Retraction speed (nm/s)',     'Retraction speed',               'vRet');
plotPooled(persistence_Group, 'Persistence (net/total)',     'Length-change persistence',      'persistence');
plotPooled(netElong_Group,    'Net elongation (nm)',         'Net elongation',                 'netElong');

%% mechanics: traction
plotPooled(tipForce_Group,   'Tip traction (Pa)',          'Traction at filopodium tip',     'tipForce');
plotPooled(shaftForce_Group, 'Shaft traction (Pa)',        'Traction along filopodium shaft','shaftForce');
plotPooled(baseForce_Group,  'Base traction (Pa)',         'Traction at filopodium base',    'baseForce');
plotPooled(tipAxial_Group,   'Tip axial traction (Pa)',    'Axial traction at tip (+outward)','tipAxial');

%% mechanics: talin
plotPooled(tipTalin_Group,   'Tip talin (a.u.)',           'Talin at filopodium tip',        'tipTalin');
plotPooled(shaftTalin_Group, 'Shaft talin (a.u.)',         'Talin along filopodium shaft',   'shaftTalin');
plotPooled(baseTalin_Group,  'Base talin (a.u.)',          'Talin at filopodium base',       'baseTalin');

%% length-normalized shaft profile comparison (condition means overlaid)
compareNormProfile(sN_ref, normForce_Group, nameList, 'traction (Pa)', ...
    'Normalized shaft traction profile', figPath, dataPath, 'normProfile_traction');
compareNormProfile(sN_ref, normAxial_Group, nameList, 'axial traction (Pa, + outward)', ...
    'Normalized shaft axial-traction profile', figPath, dataPath, 'normProfile_axialTraction');
compareNormProfile(sN_ref, normTalin_Group, nameList, 'talin (a.u.)', ...
    'Normalized shaft talin profile', figPath, dataPath, 'normProfile_talin');

%% frame intervals: lifetime and kinetics are only comparable between movies imaged at the same rate
allDt = cell2mat(dtAll(:)); allDt = allDt(isfinite(allDt));
if ~isempty(allDt) && max(allDt) > 1.25*min(allDt)
    warning('filopodiaForceBatch:mixedFrameIntervals', ...
        'Frame intervals range from %.2f to %.2f s across movies. Lifetime, velocity and kinetics are not directly comparable between them.', ...
        min(allDt), max(allDt));
end
for ii = 1:numConditions
    fprintf('%s frame intervals (s): %s\n', nameList{ii}, mat2str(round(dtAll{ii}(:)',2)));
end

%% ---- helpers for per-cell (per-movie) plots ----
plotPerCell   = @(G,ylab,ttl,fname) localBoxPerCell(G,nameList,ylab,ttl,figPath,dataPath,fname);
plotPerCellMd = @(G,ylab,ttl,fname) localBoxPerCell(localCellMedian(G),nameList,ylab,ttl,figPath,dataPath,fname);

%% cell-level versions of the main filopodium metrics (one value per cell = median over its filopodia)
plotPerCellMd(lifetime_Group,  'Lifetime (s), cell median',          'Filopodia lifetime (per cell)',  'perCell_lifetime');
plotPerCellMd(L_Group,         'Mean length (nm), cell median',      'Filopodia length (per cell)',    'perCell_length');
plotPerCellMd(tipForce_Group,  'Tip traction (Pa), cell median',     'Tip traction (per cell)',        'perCell_tipForce');
plotPerCellMd(baseForce_Group, 'Base traction (Pa), cell median',    'Base traction (per cell)',       'perCell_baseForce');

%% cell-edge (lamellipodial) traction, filopodia + bases excluded  (one value per cell)
plotPerCell(edgeG.magMean,         'Edge traction (Pa)',                  'Cell-edge traction (filopodia excluded)',   'edge_traction');
plotPerCell(edgeG.normalMean,      'Edge normal traction (Pa, + inward)', 'Cell-edge inward (normal) traction',        'edge_normalTraction');
plotPerCell(edgeG.tangAbsMean,     'Edge |tangential| traction (Pa)',     'Cell-edge tangential traction',             'edge_tangTraction');
plotPerCell(edgeG.interiorMagMean, 'Interior traction (Pa)',              'Cell interior traction',                    'edge_interiorTraction');
plotPerCell(edgeG.filoZoneMagMean, 'Filopodia-base zone traction (Pa)',   'Edge traction at filopodia bases',          'edge_filoZoneTraction');
edgeOverInterior = cellfun(@(a,c) a./c, edgeG.magMean, edgeG.interiorMagMean, 'unif', false);
plotPerCell(edgeOverInterior,      'Edge / interior traction',            'Edge-to-interior traction ratio',           'edge_overInterior');

%% tip force kinetics (filopodia with >= MinKineticsLifetime frames): pooled + per cell
kinLab = { ...
    'peakForce',           'Peak tip traction (Pa)',              'Peak tip traction'; ...
    'amplitude',           'Force amplitude (Pa)',                'Tip traction amplitude (peak - baseline)'; ...
    'loadingRate',         'Loading rate (Pa/s)',                 'Force build-up rate (10-90%)'; ...
    'riseTime_s',          'Rise time (s)',                       'Force build-up time (10-90%)'; ...
    'holdTime_s',          'Hold time (s)',                       'Prolonged loading: time above 80% of peak'; ...
    'halfWidth_s',         'Half width (s)',                      'Force event half width'; ...
    'decayTime_s',         'Decay time (s)',                      'Force release time (90-10%)'; ...
    'decayRate',           'Release rate (Pa/s)',                 'Force release rate (90-10%)'; ...
    'holdFrac',            'Hold fraction of lifetime',           'Fraction of lifetime under high load'; ...
    'lagForcePeakVsLmax_s','t(force peak) - t(max length) (s)',   'Force peak relative to maximal length'; ...
    'xcorrLag_s',          'Talin-force lag (s, + talin leads)',  'Talin vs force cross-correlation lag'; ...
    'xcorrPeak',           'Peak cross-correlation',              'Talin vs force peak correlation'; ...
    'xcorr0',              'Zero-lag correlation',                'Talin vs force zero-lag correlation'; ...
    'talinCentroid',       'Talin centroid (0 tip, 1 base)',      'Talin localization along the shaft'; ...
    'talinTipBaseRatio',   'Tip / base talin',                    'Talin tip-to-base ratio'};
for q = 1:size(kinLab,1)
    G = kinG.(kinLab{q,1});
    if all(cellfun(@(x) isempty(poolCond(x)), G)), continue; end
    plotPooled(G,    kinLab{q,2},                   kinLab{q,3},               ['kin_' kinLab{q,1}]);
    plotPerCellMd(G, [kinLab{q,2} ', cell median'], [kinLab{q,3} ' (per cell)'], ['kin_perCell_' kinLab{q,1}]);
end
plotPerCell(releaseFrac_Group, 'Fraction with observed release', 'Filopodia whose force returned to baseline', 'kin_releaseObservedFrac');
plotPerCell(riseFrac_Group,    'Fraction with observed rise',    'Filopodia whose force build-up was captured', 'kin_riseObservedFrac');
plotPerCell(dtAll, 'Frame interval (s)', 'Acquisition frame interval per movie', 'frameInterval');
plotPerCell(nKin_Group,        '# filopodia analyzed per cell',  'Filopodia in kinetics analysis',              'kin_nPerCell');

%% talin-force cross-correlation curve and peak-aligned force trace (condition means)
if ~isempty(dtRef)
    compareNormProfile((-kinMaxLag:kinMaxLag)'*dtRef, ccf_Group, nameList, 'talin-force correlation', ...
        'Talin vs tip traction cross-correlation', figPath, dataPath, 'kin_ccfCurve', 'lag (s), + = talin leads force');
    compareNormProfile((-alignHalfWin:alignHalfWin)'*dtRef, aligned_Group, nameList, 'normalized tip traction', ...
        'Peak-aligned tip traction', figPath, dataPath, 'kin_peakAlignedForce', 'time from force peak (s)');
end

%% traction quality control (one value per cell)
plotPerCell(edgeG.bgMagMean, 'Background traction (Pa)', 'Traction noise floor: far outside the cell', 'qc_backgroundTraction');
plotPerCell(edgeG.bgMag95,   'Background traction, 95th pct (Pa)', 'Traction noise floor (95th percentile)', 'qc_backgroundTraction95');
plotPerCell(edgeG.snrEdge,   'Edge / background traction', 'Traction signal-to-noise at the cell edge', 'qc_snrEdge');
plotPerCell(edgeG.snrPeak,   'Cell 95th pct / background 95th pct', 'Traction signal-to-noise (peak)', 'qc_snrPeak');
fprintf('\n===== Traction QC (peak = cell 95th pct / background 95th pct; < 2 is flagged) =====\n');
for ii = 1:numConditions
    snr = edgeG.snrPeak{ii}; sme = edgeG.snrEdge{ii}; bgv = edgeG.bgMagMean{ii};
    for k = 1:numel(snr)
        flag = ''; if snr(k) < 2, flag = '   <-- LOW'; end
        if isnan(snr(k)), flag = '   (no background nodes or P5 not re-run)'; end
        fprintf('%-10s movie %2d: background mean %6.1f Pa, peak ratio %5.2f, edge-mean ratio %5.2f%s\n', ...
            nameList{ii}, k, bgv(k), snr(k), sme(k), flag);
    end
end

%% traction comparisons restricted to cells that pass the QC, background subtracted
% Only cells with peak ratio (cell 95th pct / background 95th pct) >=
% minTractionSNR are used, and the cell's
% own background traction is subtracted (a first-order correction: the mean
% traction magnitude of pure noise is not zero). Cells without a background
% measurement are excluded. Change minTractionSNR here if needed.
minTractionSNR = 2;
qcSrc = {localCellMedian(tipForce_Group),   'Tip traction';   localCellMedian(shaftForce_Group), 'Shaft traction'; ...
         localCellMedian(baseForce_Group),  'Base traction';  edgeG.magMean,                     'Edge traction (filopodia excluded)'; ...
         edgeG.filoZoneMagMean,             'Filopodia-base zone traction'; edgeG.interiorMagMean, 'Interior traction'};
qcTag = {'tipForce','shaftForce','baseForce','edge','filoZone','interior'};
nPass = zeros(numConditions,1); nTot = zeros(numConditions,1);
for q = 1:size(qcSrc,1)
    G = cell(numConditions,1);
    for ii = 1:numConditions
        v = qcSrc{q,1}{ii}(:); snr = edgeG.snrPeak{ii}(:); bgv = edgeG.bgMagMean{ii}(:);
        nn = min([numel(v) numel(snr) numel(bgv)]);
        ok = snr(1:nn) >= minTractionSNR & isfinite(bgv(1:nn));
        G{ii} = v(ok) - bgv(ok);
        if q == 1, nPass(ii) = nnz(ok); nTot(ii) = nn; end
    end
    plotPerCell(G, [qcSrc{q,2} ' - background (Pa)'], ...
        sprintf('%s, QC-passed cells (peak ratio >= %g)', qcSrc{q,2}, minTractionSNR), ['qcPass_' qcTag{q} '_bgSub']);
end
for ii = 1:numConditions
    fprintf('%-10s: %d of %d cells pass the traction QC (peak ratio >= %g).\n', nameList{ii}, nPass(ii), nTot(ii), minTractionSNR);
end

%% filopodia states: all per cell (median over the cell's filopodia)
stLab = struct('tipForce','Tip traction (Pa)','baseForce','Base traction (Pa)', ...
    'localEdgeForce','Adjacent edge traction (Pa)','tipTalinN','Tip talin (norm. to cell body)', ...
    'baseTalinN','Base talin (norm. to cell body)','localEdgeTalinN','Adjacent edge talin (norm. to cell body)','talinCentroid','Talin centroid (0 tip, 1 base)');
stName = {'ext','extending'; 'stall','stalled'; 'retr','retracting'};
hasSt = @(G) ~all(cellfun(@(x) isempty(poolCond(x)), G));
if hasSt(stG.fracExt)
    plotPerCellMd(stG.fracExt,   'Fraction of time extending',  'Filopodia: time extending (per cell)',  'state_fracExtending');
    plotPerCellMd(stG.fracStall, 'Fraction of time stalled',    'Filopodia: time stalled (per cell)',    'state_fracStalled');
    plotPerCellMd(stG.fracRetr,  'Fraction of time retracting', 'Filopodia: time retracting (per cell)', 'state_fracRetracting');
    plotPerCellMd(stG.edgeVelMed,'Edge velocity at base (nm/s, + protrusion)', 'Adjacent cell-edge velocity (per cell)', 'state_edgeVelocity');
    plotPerCellMd(stG.tipTalinN_mean,  stLab.tipTalinN,  'Normalized tip talin (per cell)',  'state_tipTalinNorm');
    plotPerCellMd(stG.baseTalinN_mean, stLab.baseTalinN, 'Normalized base talin (per cell)', 'state_baseTalinNorm');
    plotPerCellMd(stG.basePaPerTalin,  'Base traction per unit talin (Pa)', 'Base traction per normalized talin (per cell)', 'state_basePaPerTalin');
    for q = 1:numel(stMetrics)
        m = stMetrics{q};
        for s = 1:3
            fn = [m '_' stName{s,1}];
            if ~hasSt(stG.(fn)), continue; end
            plotPerCellMd(stG.(fn), [stLab.(m) ', ' stName{s,2}], [stLab.(m) ' while ' stName{s,2} ' (per cell)'], ['state_' fn]);
        end
        fn = ['dExtRetr_' m];
        if hasSt(stG.(fn))
            plotPerCellMd(stG.(fn), ['\Delta ' stLab.(m) ' (extending - retracting)'], ...
                ['Within-filopodium change, extending vs retracting: ' m], ['state_' fn]);
        end
    end
    % one summary figure: tip / base / adjacent edge x extending / stalled / retracting
    localStateSummary(stG, nameList, figPath, dataPath);
    rLab = {'r_centroid_tipVel','talin centroid vs tip velocity'; 'r_tipTalin_tipVel','tip talin vs tip velocity'; ...
        'r_tipForce_tipVel','tip traction vs tip velocity'; 'r_baseForce_edgeVel','base traction vs edge velocity'; ...
        'r_baseTalin_baseForce','base talin vs base traction'};
    for q = 1:size(rLab,1)
        if ~hasSt(stG.(rLab{q,1})), continue; end
        plotPooled(stG.(rLab{q,1}),    ['r: ' rLab{q,2}], ['Per-filopodium correlation: ' rLab{q,2}], ['state_' rLab{q,1}]);
        plotPerCellMd(stG.(rLab{q,1}), ['r: ' rLab{q,2} ', cell median'], ['Correlation (per cell): ' rLab{q,2}], ['state_perCell_' rLab{q,1}]);
    end
end

%% save workspace
save([dataPath filesep 'allData.mat'])
disp('filopodiaForceBatch done')

% =====================================================================
function localBoxPooled(G, nameList, ylab, ttl, figPath, dataPath, fname)
% G: cell{numCond} -> {Nmovies x 1} cells (or numeric per-movie) of per-filo vectors
CellArray = cellfun(@(x) poolCond(x), G, 'unif', false);
h1 = figure;
try
    boxPlotCellArray(CellArray,nameList,1,false,true);
catch
    boxPlotCellArray(CellArray,nameList',1,false,true);
end
ylabel(ylab); title(ttl);
saveAll(h1,figPath,fname);
writetable(table(CellArray,'RowNames',nameList), [dataPath '/' fname '.csv'],'WriteRowNames',true);
end

function localBoxPerCell(G, nameList, ylab, ttl, figPath, dataPath, fname)
% G: cell{numCond} -> Nmovies x 1 numeric (one value per cell)
CellArray = cellfun(@(x) x(isfinite(x(:))), G, 'unif', false);
CellArray = cellfun(@(x) x(:), CellArray, 'unif', false);
if all(cellfun(@isempty,CellArray)), warning('filopodiaForceBatch:noData','No data for %s; skipped.',fname); return; end
h1 = figure;
try
    boxPlotCellArray(CellArray,nameList,1,false,true);
catch
    boxPlotCellArray(CellArray,nameList',1,false,true);
end
ylabel(ylab); title(ttl);
saveAll(h1,figPath,fname);
nMax = max(cellfun(@numel,CellArray));
M = nan(nMax,numel(CellArray));
for ii = 1:numel(CellArray), M(1:numel(CellArray{ii}),ii) = CellArray{ii}; end
T = array2table(M,'VariableNames',matlab.lang.makeUniqueStrings(matlab.lang.makeValidName(nameList(:)')));
writetable(T, [dataPath '/' fname '.csv']);
end

function localStateSummary(stG, nameList, figPath, dataPath)
% Traction and talin at the tip, base and adjacent cell edge, split by the
% filopodium state. Bars = mean of per-cell medians, error bars = SEM over
% cells, dots = individual cells.
locF = {'tipForce','baseForce','localEdgeForce'}; locT = {'tipTalinN','baseTalinN','localEdgeTalinN'};
stSuf = {'_ext','_stall','_retr'}; locName = {'Tip','Base','Adjacent edge'};
nc = numel(nameList);
h1 = figure('Color','w','Position',[50 50 330*nc 640]);
rows = {locF,'Traction (Pa)'; locT,'Talin (norm. to cell body)'};
Tn = {}; Tv = [];
for r = 1:2
    for ii = 1:nc
        ax = subplot(2,nc,(r-1)*nc+ii); hold(ax,'on');
        M = nan(3,3); E = nan(3,3); C = cell(3,3);
        for a = 1:3
            for s = 1:3
                G = localCellMedian(stG.([rows{r,1}{a} stSuf{s}]));
                v = G{ii}; v = v(isfinite(v));
                C{a,s} = v;
                if ~isempty(v), M(a,s) = mean(v); E(a,s) = std(v)/sqrt(numel(v)); end
                Tn{end+1,1} = sprintf('%s|%s|%s', nameList{ii}, rows{r,1}{a}, stSuf{s}(2:end)); %#ok<AGROW>
                Tv(end+1,:) = [M(a,s) E(a,s) numel(v)]; %#ok<AGROW>
            end
        end
        hb = bar(ax, M);
        for s = 1:3
            xs = hb(s).XEndPoints;
            errorbar(ax, xs, M(:,s), E(:,s), 'k', 'LineStyle','none');
            for a = 1:3
                plot(ax, xs(a)*ones(size(C{a,s})), C{a,s}, 'k.', 'MarkerSize', 8);
            end
        end
        set(ax,'XTick',1:3,'XTickLabel',locName); ylabel(ax, rows{r,2});
        title(ax, nameList{ii}, 'Interpreter','none');
        if r == 1 && ii == 1, legend(hb, {'extending','stalled','retracting'}, 'Location','best'); end
        hold(ax,'off');
    end
end
saveAll(h1, figPath, 'state_summary_tipBaseEdge');
T = table(Tn, Tv(:,1), Tv(:,2), Tv(:,3), 'VariableNames', {'condition_location_state','meanOfCellMedians','sem','nCells'});
writetable(T, [dataPath '/state_summary_tipBaseEdge.csv']);
end

function Gm = localCellMedian(G)
% G: cell{numCond} -> {Nmovies x 1} per-filopodium vectors  ->  cell{numCond} of per-movie medians
Gm = cell(size(G));
for ii = 1:numel(G)
    x = G{ii};
    if ~iscell(x), Gm{ii} = x(:); continue; end
    v = nan(numel(x),1);
    for k = 1:numel(x)
        y = x{k}; y = y(isfinite(y));
        if ~isempty(y), v(k) = median(y); end
    end
    Gm{ii} = v;
end
end

function v = poolCond(x)
% concatenate per-movie vectors of one condition into a single pooled vector
if iscell(x)
    v = [];
    for k = 1:numel(x), v = [v; x{k}(:)]; end %#ok<AGROW>
else
    v = x(:);
end
end

% =====================================================================
function compareNormProfile(sN, Gmat, nameList, ylab, ttl, figPath, dataPath, fname, xlab)
if nargin < 9, xlab = ''; end
% Gmat: cell{numCond} -> nNorm x nFilo matrix of normalized profiles
if isempty(sN), warning('No normalized profiles found; skipping %s.',fname); return; end
nc = numel(Gmat);
cmap = lines(nc);
h1 = figure('Color','w'); hold on;
legendEntries = {};
meanTable = sN(:);  varNames = {'x'};
lineH = gobjects(1,nc);   % store the mean-line handle per condition
for ii = 1:nc
    M = Gmat{ii};
    if isempty(M), continue; end
    mu  = mean(M,2,'omitnan');
    sem = std(M,0,2,'omitnan')./sqrt(max(sum(isfinite(M),2),1));
    % shaded SEM band (excluded from legend via HandleVisibility off)
    xb = [sN(:); flipud(sN(:))];
    yb = [mu-sem; flipud(mu+sem)];
    ok = isfinite(xb)&isfinite(yb);
    if any(ok)
        fill(xb(ok), yb(ok), cmap(ii,:), 'FaceAlpha',0.15, ...
            'EdgeColor','none', 'HandleVisibility','off');
    end
    lineH(ii) = plot(sN, mu, '-', 'Color',cmap(ii,:), 'LineWidth',2.5);
    legendEntries{end+1} = sprintf('%s (n=%d)', nameList{ii}, size(M,2)); %#ok<AGROW>
    meanTable = [meanTable, mu, sem]; %#ok<AGROW>
    varNames = [varNames, {[matlab.lang.makeValidName(nameList{ii}) '_mean'], ...
                           [matlab.lang.makeValidName(nameList{ii}) '_sem']}]; %#ok<AGROW>
end
hold off; box on;
if isempty(xlab)
    xlabel('normalized arc length  (0 = tip \rightarrow 1 = base)'); xlim([0 1]);
else
    xlabel(xlab); xlim([min(sN) max(sN)]);
end
ylabel(ylab); title(ttl);
valid = isgraphics(lineH);
legend(lineH(valid), legendEntries, 'Location','best');
saveAll(h1,figPath,fname);
T = array2table(meanTable,'VariableNames',varNames);
writetable(T, [dataPath '/' fname '.csv']);
end

% =====================================================================
function saveAll(h, figPath, fname)
try
    hgexport(h, [figPath '/' fname], hgexport('factorystyle'), 'Format','eps');
    hgsave(h, [figPath '/' fname], '-v7.3');
catch
end
print(h, [figPath '/' fname '.tif'], '-dtiff');
end
