%% open necessary MLs
MLdirect=false;
%% Read selectedFolders or MLs directly
[pathAnalysisAll, MLNames, groupNames,usedSelectedFoldersMat, specificName] = chooseSelectedFolders;
if isempty(pathAnalysisAll)
    return
end
%% Load movieLists for each condition
numConditions = numel(pathAnalysisAll);
for k=1:numConditions
    MLAll(k) = MovieList.load([pathAnalysisAll{k} filesep MLNames{k}]);
end
%% Output
rootAnalysis = pwd; %pathAnalysisAll{1};
figPath = [rootAnalysis '/AnalysisSummary_TFM' specificName '/Figs'];
mkdir(figPath)
dataPath = [rootAnalysis '/AnalysisSummary_TFM' specificName '/Data'];
mkdir(dataPath)
%% Now Force analysis: total force, strain energy and SE density
N=zeros(numConditions,1);
SE_FB_Group = cell(numConditions,1);
SEDen_FB_Group = cell(numConditions,1);
totalForce_FB_Group = cell(numConditions,1);
SE_Cell_Group = cell(numConditions,1);
SEDen_Cell_Group = cell(numConditions,1);
totalForce_Cell_Group = cell(numConditions,1);
totalDisp_Cell_Group = cell(numConditions,1);
avgDisp_Cell_Group = cell(numConditions,1);
SE_FOV_Group = cell(numConditions,1);
SEDen_FOV_Group = cell(numConditions,1);
totalForce_FOV_Group = cell(numConditions,1);

SE_CellPeri_Group = cell(numConditions,1);
SE_CellInside_Group = cell(numConditions,1);
totalForce_CellPeri_Group = cell(numConditions,1);
totalForce_CellInside_Group = cell(numConditions,1);
totalDisp_CellPeri_Group = cell(numConditions,1);
totalDisp_CellInside_Group = cell(numConditions,1);
avgDisp_CellPeri_Group = cell(numConditions,1);
avgDisp_CellInside_Group = cell(numConditions,1);
spreadArea_Group = cell(numConditions,1);
SEDen_CellPeri_Group = cell(numConditions,1);
SEDen_CellInside_Group = cell(numConditions,1);

avgForce_Cell_Group = cell(numConditions,1);
avgForce_CellPeri_Group = cell(numConditions,1);
avgForce_CellInside_Group = cell(numConditions,1);
avgTraction_CellInside_Group = cell(numConditions,1);        % per-movie time series (Pa)
dAvgTraction_CellInside_Group = cell(numConditions,1);       % per-movie delta (last-first) (Pa)
% ==== TNF addition timing ====
tnfAddFrame = 11;   % TNF? added after 30 min; frame 11 is first frame after addition
preEndFrame = tnfAddFrame - 1; % 10
dAvgTractionPre_CellInside_Group  = cell(numConditions,1); % frame10 - frame1
dAvgTractionPost_CellInside_Group = cell(numConditions,1); % last - frame11
stepAvgTraction_CellInside_Group  = cell(numConditions,1); % frame11 - frame10 (optional)
% ==== OtherChannelSamplingProcess intensity (mask mean) ====
meanInt_Mask_Group = cell(numConditions,1);   % cell array per condition, each entry is {Nmovies x 1}, each contains [nFrames x 1]
dFF0_Mask_Group    = cell(numConditions,1);   % optional if you computed dF/F0, else NaN

isCellSeg = false;

for ii=1:numConditions
    curML=MLAll(ii);
    curMovies = curML.movies_;
    N(ii) = numel(curMovies);
    curSEPerFBGroup = cell(N(ii),1);
    curSEDenPerFBGroup = cell(N(ii),1);
    curTotForceAllFBGroup = cell(N(ii),1);
    curSECellGroup = cell(N(ii),1);
    curSEDenCellGroup = cell(N(ii),1);
    curTotalForceCellGroup = cell(N(ii),1);
    curTotalDispCellGroup = cell(N(ii),1);
    curAvgDispCellGroup = cell(N(ii),1);
    curSEPerFOVGroup = cell(N(ii),1);
    curSEDenPerFOVGroup = cell(N(ii),1);
    curTotForcePerFOVGroup = cell(N(ii),1);
    
    curSECellPeriGroup = cell(N(ii),1);
    curSECellInsideGroup = cell(N(ii),1);
    curTotalForceCellPeriGroup = cell(N(ii),1);
    curTotalForceCellInsideGroup = cell(N(ii),1);
    curTotalDispCellPeriGroup = cell(N(ii),1);
    curTotalDispCellInsideGroup = cell(N(ii),1);
    curAvgDispCellPeriGroup = cell(N(ii),1);
    curAvgDispCellInsideGroup = cell(N(ii),1);
    curSpreadAreaGroup = cell(N(ii),1);
    curSEDenCellPeriGroup = cell(N(ii),1);
    curSEDenCellInsideGroup = cell(N(ii),1);
    
    curAvgForceCellGroup = cell(N(ii),1);
    curAvgForceCellPeriGroup = cell(N(ii),1);
    curAvgForceCellInsideGroup = cell(N(ii),1);
    curdAvgTractionCellInsideGroup = zeros(N(ii),1);
    curdAvgTractionPre_CellInside  = nan(N(ii),1);
    curdAvgTractionPost_CellInside = nan(N(ii),1);
    curStepAvgTraction_CellInside  = nan(N(ii),1); % optional

    % ==== OtherChannelSamplingProcess per movie ====
    curMeanIntMaskGroup = cell(N(ii),1);
    curdFF0MaskGroup    = cell(N(ii),1);
    
    for k=1:N(ii)
        % get the tracksNA
        curMovie=curMovies{k};
        % get the strain energy
        iCurSEProc = curMovie.getProcessIndex('StrainEnergyCalculationProcess');
        curSEProc = curMovie.getProcess(iCurSEProc);
        % There are three types: FOV(1). cell(2). and forceBlobs(3)
        % 3. ForceBlob
        seFBStruct=load(curSEProc.outFilePaths_{3});
        curSEFB_struct = seFBStruct.SE_Blobs;
        curSEFB = curSEFB_struct.SE;
        curSEFBDen = curSEFB_struct.SEDensity;
        forceFBStruct = seFBStruct.totalForceBlobs;
        curTotalForceFB = forceFBStruct.force;
        if isfield(forceFBStruct,'avgTractionCell')
            curForcePerBlobs = forceFBStruct.avgTractionCell;
            curTotForcePerFBGroup{k}=cell2mat(curForcePerBlobs);
        end
        
        curSEPerFBGroup{k}=curSEFB;
        curSEDenPerFBGroup{k}=curSEFBDen;
        curTotForceAllFBGroup{k}=curTotalForceFB;
        
        % 2. Cell - It is possible this is zero (when cell segmentation is
        % not there)
        if exist(curSEProc.outFilePaths_{2},'file')
            seCellStruct=load(curSEProc.outFilePaths_{2});
            curSECell_struct = seCellStruct.SE_Cell;
            curSECellGroup{k} = curSECell_struct.SE; %in femto-Joule=1e15*(N*m)
            curSEDenCellGroup{k} = curSECell_struct.SEDensity; % in J/m2
            curTotalForceCellGroup{k} = seCellStruct.totalForceCell; % in nN
            curTotalDispCellGroup{k} = seCellStruct.totalDispCell; % in um3
            curAvgDispCellGroup{k} = seCellStruct.avgDispCell; %in um
                    
            curSECellPeriGroup{k} = curSECell_struct.SE_peri; %in femto-Joule=1e15*(N*m)
            curSECellInsideGroup{k} = curSECell_struct.SE_inside; %in femto-Joule=1e15*(N*m)
            curSEDenCellPeriGroup{k} = curSECell_struct.SEDensityPeri; % in J/m2
            curSEDenCellInsideGroup{k} = curSECell_struct.SEDensityInside; % in J/m2
            curSpreadAreaGroup{k} = curSECell_struct.area; % in um2
            curTotalForceCellPeriGroup{k} = seCellStruct.totalForceCellPeri; % in nN
            curTotalForceCellInsideGroup{k} = seCellStruct.totalForceCellInside; % in nN
            % Fixed: previously assigned totalForceCellPeri/Inside (nN) by mistake
            if isfield(seCellStruct,'totalDispCellPeri') && isfield(seCellStruct,'totalDispCellInside')
                curTotalDispCellPeriGroup{k} = seCellStruct.totalDispCellPeri; %in um3
                curTotalDispCellInsideGroup{k} = seCellStruct.totalDispCellInside; %in um3
            else
                warning('strainEnergyBatch:missingDispField', ...
                    'totalDispCellPeri/Inside not found in %s. Rerun StrainEnergyCalculationProcess.', ...
                    curSEProc.outFilePaths_{2});
                curTotalDispCellPeriGroup{k} = NaN;
                curTotalDispCellInsideGroup{k} = NaN;
            end
            curAvgDispCellPeriGroup{k} = seCellStruct.avgDispCellPeri; %in um
            curAvgDispCellInsideGroup{k} = seCellStruct.avgDispCellInside; %in um

            curAvgForceCellGroup{k} = seCellStruct.avgTractionCell; % in Pa
            curAvgForceCellPeriGroup{k} = seCellStruct.avgTractionCellPeri; % in Pa
            curAvgForceCellInsideGroup{k} = seCellStruct.avgTractionCellInside; % in Pa
            isCellSeg = true;

            % --- NEW: avg traction time-series (cell interior) and delta (last-first) ---
            v = seCellStruct.avgTractionCellInside;   % [nFrames x 1] (Pa)
        
            % delta = last - first (ignore NaNs)
            v2 = v(isfinite(v));
            if numel(v2) >= 2
                curdAvgTractionCellInsideGroup(k) = v2(end) - v2(1);
            elseif isscalar(v2)
                curdAvgTractionCellInsideGroup(k) = NaN; % not enough frames
            else
                curdAvgTractionCellInsideGroup(k) = NaN;
            end
            nF = numel(v);
            f1 = 1;
            f10 = min(preEndFrame, nF);
            f11 = min(tnfAddFrame, nF);
            fEnd = nF;
        
            % require valid indices and finite values
            if f10 >= 2 && isfinite(v(f1)) && isfinite(v(f10))
                curdAvgTractionPre_CellInside(k) = v(f10) - v(f1);
            end
        
            if fEnd > f11 && isfinite(v(f11)) && isfinite(v(fEnd))
                curdAvgTractionPost_CellInside(k) = v(fEnd) - v(f11);
            end
        
            % optional step change at addition boundary
            if f11 <= nF && f10 <= nF && isfinite(v(f10)) && isfinite(v(f11))
                curStepAvgTraction_CellInside(k) = v(f11) - v(f10);
            end

        end
        % 3. FOV
        seFOVStruct=load(curSEProc.outFilePaths_{1});
        curSEFOV_struct = seFOVStruct.SE_FOV;
        curSEFOV = curSEFOV_struct.SE;
        curSEDenFOV = curSEFOV_struct.SEDensity;
        curTotalForceFOV = seFOVStruct.totalForceFOV;

        curSEPerFOVGroup{k}=curSEFOV;
        curSEDenPerFOVGroup{k}=curSEDenFOV;
        curTotForcePerFOVGroup{k}=curTotalForceFOV;
        % ==== NEW: load mean intensity time series from OtherChannelSamplingProcess ====
        try
            iOCSP = curMovie.getProcessIndex('OtherChannelSamplingProcess', 1, 0);
            if ~isempty(iOCSP)
                ocspProc = curMovie.getProcess(iOCSP);
        
                % Most processes store the main output as outFilePaths_{1}
                if isprop(ocspProc,'outFilePaths_') && ~isempty(ocspProc.outFilePaths_) ...
                        && numel(ocspProc.outFilePaths_) >= 1 ...
                        && exist(ocspProc.outFilePaths_{1}, 'file')
        
                    tmp = load(ocspProc.outFilePaths_{1}, 'S');
                    if isfield(tmp,'S')
                        S_ocsp = tmp.S;
        
                        % mask-based mean intensity per frame
                        if isfield(S_ocsp,'mean')
                            curMeanIntMaskGroup{k} = S_ocsp.mean(:);
                        else
                            curMeanIntMaskGroup{k} = NaN;
                        end
        
                        % optional dF/F0 (whole mask)
                        if isfield(S_ocsp,'dFF0')
                            curdFF0MaskGroup{k} = S_ocsp.dFF0(:);
                        else
                            curdFF0MaskGroup{k} = NaN;
                        end
                    else
                        curMeanIntMaskGroup{k} = NaN;
                        curdFF0MaskGroup{k} = NaN;
                    end
                else
                    curMeanIntMaskGroup{k} = NaN;
                    curdFF0MaskGroup{k} = NaN;
                end
            else
                curMeanIntMaskGroup{k} = NaN;
                curdFF0MaskGroup{k} = NaN;
            end
        catch
            curMeanIntMaskGroup{k} = NaN;
            curdFF0MaskGroup{k} = NaN;
        end        
    end
    SE_FB_Group{ii,1}=curSEPerFBGroup;
    SEDen_FB_Group{ii,1}=curSEDenPerFBGroup;
    totalForce_FB_Group{ii,1}=curTotForceAllFBGroup;
    if isfield(forceFBStruct,'avgTractionCell')
        avgForce_FBindiv_Group{ii,1}=cell2mat(curTotForcePerFBGroup');
        avgForce_FB_Group{ii,1}=cellfun(@(x) nanmean(x),curTotForcePerFBGroup);
        totForce_FBInCell_Group{ii,1}=cellfun(@(x) nansum(x),curTotForcePerFBGroup);
    else
        avgForce_FBindiv_Group{ii,1}=NaN;
    end
    SE_FOV_Group{ii,1}=curSEPerFOVGroup;
    SEDen_FOV_Group{ii,1}=curSEDenPerFOVGroup;
    totalForce_FOV_Group{ii,1}=curTotForcePerFOVGroup;

    meanInt_Mask_Group{ii,1} = curMeanIntMaskGroup;
    dFF0_Mask_Group{ii,1}    = curdFF0MaskGroup;
    
    if isCellSeg
        SE_Cell_Group{ii,1}=curSECellGroup;
        SEDen_Cell_Group{ii,1}=curSEDenCellGroup;
        totalForce_Cell_Group{ii,1}=curTotalForceCellGroup;
        totalDisp_Cell_Group{ii,1}=curTotalDispCellGroup;
        avgDisp_Cell_Group{ii,1}=curAvgDispCellGroup;

        SE_CellPeri_Group{ii,1}=curSECellPeriGroup;
        SE_CellInside_Group{ii,1}=curSECellInsideGroup;
        totalForce_CellPeri_Group{ii,1}=curTotalForceCellPeriGroup;
        totalForce_CellInside_Group{ii,1}=curTotalForceCellInsideGroup;
        totalDisp_CellPeri_Group{ii,1}=curTotalDispCellPeriGroup;
        totalDisp_CellInside_Group{ii,1}=curTotalDispCellInsideGroup;
        avgDisp_CellPeri_Group{ii,1}=curAvgDispCellPeriGroup;
        avgDisp_CellInside_Group{ii,1}=curAvgDispCellInsideGroup;
        spreadArea_Group{ii,1}=curSpreadAreaGroup;
        SEDen_CellPeri_Group{ii,1}=curSEDenCellPeriGroup;
        SEDen_CellInside_Group{ii,1}=curSEDenCellInsideGroup;
        
        avgForce_Cell_Group{ii,1}=curAvgForceCellGroup;
        avgForce_CellPeri_Group{ii,1}=curAvgForceCellPeriGroup;
        avgForce_CellInside_Group{ii,1}=curAvgForceCellInsideGroup; % fixed: was curTotalForceCellInsideGroup (nN)
        dAvgTraction_CellInside_Group{ii,1}  = curdAvgTractionCellInsideGroup;

        dAvgTractionPre_CellInside_Group{ii,1}  = curdAvgTractionPre_CellInside;
        dAvgTractionPost_CellInside_Group{ii,1} = curdAvgTractionPost_CellInside;
        stepAvgTraction_CellInside_Group{ii,1}  = curStepAvgTraction_CellInside; % optional
    end

end
disp('Done')
%% setting up group name
% if exist('analysisFolderSelectionDone','var')
    if usedSelectedFoldersMat
        groupNames2=groupNames;
        for ii=1:numConditions
            [~, finalFolder]=fileparts(pathAnalysisAll{ii});
            groupNames{ii} = finalFolder;
        end
        nameList=groupNames'; 
        if any(cellfun(@isempty,nameList))
            nameList = MLNames;
            if strcmp(nameList{1},nameList{2})
                for ii=1:numConditions
                    curPath=fileparts(pathAnalysisAll{ii});
                    [~,nameList{ii}] = fileparts(curPath);
                end
            end
        end
        % seek if there are multiplicate names:
        [uniqueNames, ~, idx] = unique(nameList,'stable');
        counts = accumarray(idx(:),1);
        if counts>1 %Then swtich nameList with groupNames2
            nameList = groupNames2';
        end
    else
        nameList=groupNames'; 
    end
% else
%     nameList=groupNames'; 
% end
%% Plotting each - SE-ForceBlob
SE_FB_GroupCellArray = cellfun(@(x) cell2mat(x),SE_FB_Group,'unif',false);
h1=figure; 
% barPlotCellArray(SEGroupCell,nameList,1)
try
    boxPlotCellArray(SE_FB_GroupCellArray,nameList,1,false,true)
catch
    nameList = nameList';
    boxPlotCellArray(SE_FB_GroupCellArray,nameList,1,false,true)
end
ylabel('Strain energy (femto-Joule)')
title('Total strain energy in force blobs')
hgexport(h1,strcat(figPath,'/strainEnergyForceBlobs'),hgexport('factorystyle'),'Format','eps')
hgsave(h1,strcat(figPath,'/strainEnergyForceBlobs'),'-v7.3')
print(h1,strcat(figPath,'/strainEnergyForceBlobs.tif'),'-dtiff')

tableSE_FB=table(SE_FB_GroupCellArray,'RowNames',nameList);
writetable(tableSE_FB,strcat(dataPath,'/strainEnergyForceBlobs.csv'),'WriteRowNames',true)
%% Plotting each - SE-Cell
if isCellSeg
    SE_Cell_GroupCellArray = cellfun(@(x) cell2mat(x),SE_Cell_Group,'unif',false);
    h1=figure; 
    % barPlotCellArray(SEGroupCell,nameList,1)
    boxPlotCellArray(SE_Cell_GroupCellArray,nameList,1,false,true)
    ylabel('Strain energy (femto-Joule)')
    title('Total strain energy in a cell')
    hgexport(h1,strcat(figPath,'/strainEnergyCell'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/strainEnergyCell'),'-v7.3')
    print(h1,strcat(figPath,'/strainEnergyCell.tif'),'-dtiff')

    tableSE_Cell=table(SE_Cell_GroupCellArray,'RowNames',nameList);
    writetable(tableSE_Cell,strcat(dataPath,'/strainEnergyCell.csv'),'WriteRowNames',true)
end
%% Plotting each - SE-Cell-Peri
if isCellSeg
    SE_CellPeri_GroupCellArray = cellfun(@(x) cell2mat(x),SE_CellPeri_Group,'unif',false);
    samNum=cellfun(@numel,SE_CellPeri_GroupCellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        SE_CellPeri_GroupCellArray = cellfun(@(x) cellfun(@mean,x),SE_CellPeri_Group,'unif',false);
    end
    h1=figure; 
    % barPlotCellArray(SEGroupCell,nameList,1)
    boxPlotCellArray(SE_CellPeri_GroupCellArray,nameList,1,false,true)
    ylabel('Strain energy (femto-Joule)')
    title('Total strain energy in a cell periphery')
    hgexport(h1,strcat(figPath,'/strainEnergyCellPeri'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/strainEnergyCellPeri'),'-v7.3')
    print(h1,strcat(figPath,'/strainEnergyCellPeri.tif'),'-dtiff')

    tableSE_CellPeri=table(SE_CellPeri_GroupCellArray,'RowNames',nameList);
    writetable(tableSE_CellPeri,strcat(dataPath,'/strainEnergyCellPeri.csv'),'WriteRowNames',true)
end
%% Plotting each - SE-Cell-Inside
if isCellSeg
    SE_CellInside_GroupCellArray = cellfun(@(x) cell2mat(x),SE_CellInside_Group,'unif',false);
    samNum=cellfun(@numel,SE_CellInside_GroupCellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        SE_CellInside_GroupCellArray = cellfun(@(x) cellfun(@mean,x),SE_CellInside_Group,'unif',false);
    end
    h1=figure; 
    % barPlotCellArray(SEGroupCell,nameList,1)
    boxPlotCellArray(SE_CellInside_GroupCellArray,nameList,1,false,true)
    ylabel('Strain energy (femto-Joule)')
    title('Total strain energy in a cell interior')
    hgexport(h1,strcat(figPath,'/strainEnergyCellInside'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/strainEnergyCellInside'))
    print(h1,strcat(figPath,'/strainEnergyCellInside.tif'),'-dtiff')

    tableSE_CellInside=table(SE_CellInside_GroupCellArray,'RowNames',nameList);
    writetable(tableSE_CellInside,strcat(dataPath,'/strainEnergyCellInside.csv'),'WriteRowNames',true)
end
%% Plotting each - SE-FOV
SE_FOV_GroupCellArray = cellfun(@(x) cell2mat(x),SE_FOV_Group,'unif',false);
samNum=cellfun(@numel,SE_FOV_GroupCellArray);
if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
    SE_FOV_GroupCellArray = cellfun(@(x) cellfun(@mean,x),SE_FOV_Group,'unif',false);
end
h1=figure; 
% barPlotCellArray(SEGroupCell,nameList,1)
boxPlotCellArray(SE_FOV_GroupCellArray,nameList,1,false,true)
ylabel('Strain energy (femto-Joule)')
title('Total strain energy in a field of view')
hgexport(h1,strcat(figPath,'/strainEnergyFOV'),hgexport('factorystyle'),'Format','eps')
hgsave(h1,strcat(figPath,'/strainEnergyFOV'),'-v7.3')
print(h1,strcat(figPath,'/strainEnergyFOV.tif'),'-dtiff')

tableSE_FOV=table(SE_FOV_GroupCellArray,'RowNames',nameList);
writetable(tableSE_FOV,strcat(dataPath,'/strainEnergyFOV.csv'),'WriteRowNames',true)
%% Strain energy density - ForceBlob
SEDenGroupFB_CellArray = cellfun(@(x) cell2mat(x),SEDen_FB_Group,'unif',false);
samNum=cellfun(@numel,SEDenGroupFB_CellArray);
if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
    SEDenGroupFB_CellArray = cellfun(@(x) cellfun(@mean,x),SEDen_FB_Group,'unif',false);
end
h1=figure; 
% barPlotCellArray(SEGroupCell,nameList,1)
boxPlotCellArray(SEDenGroupFB_CellArray,nameList,1,false,true)
ylabel('Strain energy density (J/m^2)')
title('Strain energy density in force blobs')
hgexport(h1,strcat(figPath,'/SEDensityFB'),hgexport('factorystyle'),'Format','eps')
hgsave(h1,strcat(figPath,'/SEDensityFB'),'-v7.3')
print(h1,strcat(figPath,'/SEDensityFB.tif'),'-dtiff')

tableSED_FB=table(SEDenGroupFB_CellArray,'RowNames',nameList);
writetable(tableSED_FB,strcat(dataPath,'/strainEnergyDensityForceBlobs.csv'),'WriteRowNames',true)
%% Strain energy density - Cell
if isCellSeg
    SEDenGroupCell_CellArray = cellfun(@(x) cell2mat(x),SEDen_Cell_Group,'unif',false);
    samNum=cellfun(@numel,SEDenGroupCell_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        SEDenGroupCell_CellArray = cellfun(@(x) cellfun(@mean,x),SEDen_Cell_Group,'unif',false);
    end
    h1=figure; 
    % barPlotCellArray(SEGroupCell,nameList,1)
    boxPlotCellArray(SEDenGroupCell_CellArray,nameList,1,false,true)
    ylabel('Strain energy density (J/m^2)')
    title('Strain energy density in a cell')
    hgexport(h1,strcat(figPath,'/SEDensityCell'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/SEDensityCell'),'-v7.3')
    print(h1,strcat(figPath,'/SEDensityCell.tif'),'-dtiff')

    tableSED_Cell=table(SEDenGroupCell_CellArray,'RowNames',nameList);
    writetable(tableSED_Cell,strcat(dataPath,'/strainEnergyDensityCell.csv'),'WriteRowNames',true)
end
%% Strain energy density - CellPeri
if isCellSeg
    SEDenGroupCellPeri_CellArray = cellfun(@(x) cell2mat(x),SEDen_CellPeri_Group,'unif',false);
    samNum=cellfun(@numel,SEDenGroupCellPeri_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        SEDenGroupCellPeri_CellArray = cellfun(@(x) cellfun(@mean,x),SEDen_CellPeri_Group,'unif',false);
    end
    h1=figure; 
    % barPlotCellArray(SEGroupCell,nameList,1)
    boxPlotCellArray(SEDenGroupCellPeri_CellArray,nameList,1,false,true)
    ylabel('Strain energy density (J/m^2)')
    title('Strain energy density in a cell periphery')
    hgexport(h1,strcat(figPath,'/SEDensityCellPeri'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/SEDensityCellPeri'),'-v7.3')
    print(h1,strcat(figPath,'/SEDensityCellPeri.tif'),'-dtiff')

    tableSED_CellPeri=table(SEDenGroupCellPeri_CellArray,'RowNames',nameList);
    writetable(tableSED_CellPeri,strcat(dataPath,'/strainEnergyDensityCellPeri.csv'),'WriteRowNames',true)
end
%% Strain energy density - CellInside
if isCellSeg
    SEDenGroupCellInside_CellArray = cellfun(@(x) cell2mat(x),SEDen_CellInside_Group,'unif',false);
    samNum=cellfun(@numel,SEDenGroupCellInside_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        SEDenGroupCellInside_CellArray = cellfun(@(x) cellfun(@mean,x),SEDen_CellInside_Group,'unif',false);
    end
    h1=figure; 
    % barPlotCellArray(SEGroupCell,nameList,1)
    boxPlotCellArray(SEDenGroupCellInside_CellArray,nameList,1,false,true)
    ylabel('Strain energy density (J/m^2)')
    title('Strain energy density in a cell interior')
    hgexport(h1,strcat(figPath,'/SEDensityCellInside'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/SEDensityCellInside'),'-v7.3')
    print(h1,strcat(figPath,'/SEDensityCellInside.tif'),'-dtiff')

    tableSED_CellInside=table(SEDenGroupCellInside_CellArray,'RowNames',nameList);
    writetable(tableSED_CellInside,strcat(dataPath,'/strainEnergyDensityCellInside.csv'),'WriteRowNames',true)
end
%% Strain energy density - FOV
SEDenGroupFOV_CellArray = cellfun(@(x) cell2mat(x),SEDen_FOV_Group,'unif',false);
    samNum=cellfun(@numel,SEDenGroupFOV_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        SEDenGroupFOV_CellArray = cellfun(@(x) cellfun(@mean,x),SEDen_FOV_Group,'unif',false);
    end
h1=figure; 
% barPlotCellArray(SEGroupCell,nameList,1)
boxPlotCellArray(SEDenGroupFOV_CellArray,nameList,1,false,true)
ylabel('Strain energy density (J/m^2)')
title('Strain energy density in a field of view')
hgexport(h1,strcat(figPath,'/SEDensityFOV'),hgexport('factorystyle'),'Format','eps')
hgsave(h1,strcat(figPath,'/SEDensityFOV'),'-v7.3')
print(h1,strcat(figPath,'/SEDensityFOV.tif'),'-dtiff')

tableSED_FOV=table(SEDenGroupFOV_CellArray,'RowNames',nameList);
writetable(tableSED_FOV,strcat(dataPath,'/strainEnergyDensityFOV.csv'),'WriteRowNames',true)
%% Total force - Force Blobs
totForceFBCellArray = cellfun(@(x) cell2mat(x),totalForce_FB_Group,'unif',false);
    samNum=cellfun(@numel,totForceFBCellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        totForceFBCellArray = cellfun(@(x) cellfun(@mean,x),totalForce_FB_Group,'unif',false);
    end
h1=figure; 
boxPlotCellArray(totForceFBCellArray,nameList,1,false,true)
ylabel('Total force (nN)')
title('Total force in force blobs')
hgexport(h1,strcat(figPath,'/totForceFB'),hgexport('factorystyle'),'Format','eps')
hgsave(h1,strcat(figPath,'/totForceFB'),'-v7.3')
print(h1,strcat(figPath,'/totForceFB.tif'),'-dtiff')

tableTotalForce_FB=table(totForceFBCellArray,'RowNames',nameList);
writetable(tableTotalForce_FB,strcat(dataPath,'/totalForce_ForceBlobs.csv'),'WriteRowNames',true)
%% avg force in all individual force blob in Cell
forceFBCellCellArray = avgForce_FBindiv_Group;%cellfun(@(x) cell2mat(x),avgForce_FBindiv_Group,'unif',false);
h1=figure; 
boxPlotCellArray(forceFBCellCellArray,nameList,1,false,true)
ylabel('Avereage traction (Pa)')
title('Average traction in force blobs in Cells (per force blob)')
hgexport(h1,strcat(figPath,'/avgForceFBinCell'),hgexport('factorystyle'),'Format','eps')
hgsave(h1,strcat(figPath,'/avgForceFBinCell'),'-v7.3')
print(h1,strcat(figPath,'/avgForceFBinCell.tif'),'-dtiff')

tableAvgForceAllFBinCell=table(forceFBCellCellArray,'RowNames',nameList);
writetable(tableAvgForceAllFBinCell,strcat(dataPath,'/forceAllFBs.csv'),'WriteRowNames',true)
%% avg traction of average force blob in Cell
avgforceFBCellArray = avgForce_FB_Group;%cellfun(@(x) cell2mat(x),avgForce_FB_Group,'unif',false);
h1=figure; 
boxPlotCellArray(avgforceFBCellArray,nameList,1,false,true)
ylabel('Avereage traction (Pa)')
title('Average traction of force blobs in cell per cell')
hgexport(h1,strcat(figPath,'/avgForceFBinCell'),hgexport('factorystyle'),'Format','eps')
hgsave(h1,strcat(figPath,'/avgForceFBinCell'),'-v7.3')
print(h1,strcat(figPath,'/avgForceFBinCell.tif'),'-dtiff')

try
    tableAvgForceFBinCell=table(avgforceFBCellArray,'RowNames',nameList);
    writetable(tableAvgForceFBinCell,strcat(dataPath,'/avgForceFBsCell.csv'),'WriteRowNames',true)
catch
    disp('Not all movieList had processed new force blob analysis')
end
%% total force of average force blob in Cell
totforceFBCellArray = totForce_FBInCell_Group;%cellfun(@(x) cell2mat(x),totForce_FBInCell_Group,'unif',false);
h1=figure; 
boxPlotCellArray(totforceFBCellArray,nameList,1,false,true)
ylabel('Total force (nN)')
title('Total force of force blobs in cell (per cell)')
hgexport(h1,strcat(figPath,'/totForceFBinCell'),hgexport('factorystyle'),'Format','eps')
hgsave(h1,strcat(figPath,'/totForceFBinCell'),'-v7.3')
print(h1,strcat(figPath,'/totForceFBinCell.tif'),'-dtiff')

try
    tableTotForceFBinCell=table(totforceFBCellArray,'RowNames',nameList);
    writetable(tableTotForceFBinCell,strcat(dataPath,'/totForceFBsCell.csv'),'WriteRowNames',true)
catch
    disp('Not all movieList had processed new force blob analysis')
end
%% Integrated Displacement - Cell
if isCellSeg
    totalDispCell_CellArray = cellfun(@(x) cell2mat(x),totalDisp_Cell_Group,'unif',false);
    samNum=cellfun(@numel,totalDispCell_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        totalDispCell_CellArray = cellfun(@(x) cellfun(@mean,x),totalDisp_Cell_Group,'unif',false);
    end
    h1=figure; 
    boxPlotCellArray(totalDispCell_CellArray,nameList,1,false,true)
    ylabel('Displacement, integrated (um^3)')
    title('Integrated displacement over cell area')
    hgexport(h1,strcat(figPath,'/totalDispCell'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/totalDispCell'),'-v7.3')
    print(h1,strcat(figPath,'/totalDispCell.tif'),'-dtiff')

    tableTotalDispCell_CellArray=table(totalDispCell_CellArray,'RowNames',nameList);
    writetable(tableTotalDispCell_CellArray,strcat(dataPath,'/totalDispCell.csv'),'WriteRowNames',true)
end
%% Integrated Displacement - CellPeri
if isCellSeg
    try
        totalDispCellPeri_CellArray = cellfun(@(x) cell2mat(x'),totalDisp_CellPeri_Group,'unif',false);
        boxPlotCellArray(totalDispCellPeri_CellArray,nameList,1,false,true)
    catch
        totalDispCellPeri_CellArray = cellfun(@(x) cell2mat(x),totalDisp_CellPeri_Group,'unif',false);
    end
    samNum=cellfun(@numel,totalDispCellPeri_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        totalDispCellPeri_CellArray = cellfun(@(x) cellfun(@mean,x),totalDisp_CellPeri_Group,'unif',false);
    end
    h1=figure; 
    boxPlotCellArray(totalDispCellPeri_CellArray,nameList,1,false,true)
    ylabel('Displacement, integrated (um^3)')
    title('Integrated displacement over cell perimeter')
    hgexport(h1,strcat(figPath,'/totalDispCellPeri'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/totalDispCellPeri'),'-v7.3')
    print(h1,strcat(figPath,'/totalDispCellPeri.tif'),'-dtiff')

    tableTotalDispCellPeri_CellArray=table(totalDispCellPeri_CellArray,'RowNames',nameList);
    writetable(tableTotalDispCellPeri_CellArray,strcat(dataPath,'/totalDispCellPeri.csv'),'WriteRowNames',true)
end
%% Integrated Displacement - CellInside
if isCellSeg
    try
        totalDispCellInside_CellArray = cellfun(@(x) cell2mat(x'),totalDisp_CellInside_Group,'unif',false);
        boxPlotCellArray(totalDispCellInside_CellArray,nameList,1,false,true)
    catch 
        totalDispCellInside_CellArray = cellfun(@(x) cell2mat(x),totalDisp_CellInside_Group,'unif',false);
    end
    samNum=cellfun(@numel,totalDispCellInside_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        totalDispCellInside_CellArray = cellfun(@(x) cellfun(@mean,x),totalDisp_CellInside_Group,'unif',false);
    end
    h1=figure; 
    boxPlotCellArray(totalDispCellInside_CellArray,nameList,1,false,true)
    ylabel('Displacement, integrated (um^3)')
    title('Integrated displacement over cell inside')
    hgexport(h1,strcat(figPath,'/totalDispCellInside'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/totalDispCellInside'),'-v7.3')
    print(h1,strcat(figPath,'/totalDispCellInside.tif'),'-dtiff')

    tableTotalDispCellInside_CellArray=table(totalDispCellInside_CellArray,'RowNames',nameList);
    writetable(tableTotalDispCellInside_CellArray,strcat(dataPath,'/totalDispCellInside.csv'),'WriteRowNames',true)
end
%% Avg Displacement - Cell
if isCellSeg
    avgDispCell_CellArray = cellfun(@(x) cell2mat(x),avgDisp_Cell_Group,'unif',false);
    samNum=cellfun(@numel,avgDispCell_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        avgDispCell_CellArray = cellfun(@(x) cellfun(@mean,x),avgDisp_Cell_Group,'unif',false);
    end
    h1=figure; 
    boxPlotCellArray(avgDispCell_CellArray,nameList,1,false,true)
    ylabel('Displacement, average (um)')
    title('Average displacement over cell')
    hgexport(h1,strcat(figPath,'/avgDispCell'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/avgDispCell'),'-v7.3')
    print(h1,strcat(figPath,'/avgDispCell.tif'),'-dtiff')

    tableAvgDispCell_CellArray=table(avgDispCell_CellArray,'RowNames',nameList);
    writetable(tableAvgDispCell_CellArray,strcat(dataPath,'/avgDispCell.csv'),'WriteRowNames',true)
end
%% Avg Displacement - CellPeri
if isCellSeg
    avgDispCellPeri_CellArray = cellfun(@(x) cell2mat(x),avgDisp_CellPeri_Group,'unif',false);
    samNum=cellfun(@numel,avgDispCellPeri_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        avgDispCellPeri_CellArray = cellfun(@(x) cellfun(@mean,x),avgDisp_CellPeri_Group,'unif',false);
    end
    h1=figure; 
    boxPlotCellArray(avgDispCellPeri_CellArray,nameList,1,false,true)
    ylabel('Displacement, average (um)')
    title('Average displacement over cell perimeter')
    hgexport(h1,strcat(figPath,'/avgDispCellPeri'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/avgDispCellPeri'),'-v7.3')
    print(h1,strcat(figPath,'/avgDispCellPeri.tif'),'-dtiff')

    tableAvgDispCellPeri_CellArray=table(avgDispCellPeri_CellArray,'RowNames',nameList);
    writetable(tableAvgDispCellPeri_CellArray,strcat(dataPath,'/avgDispCellPeri.csv'),'WriteRowNames',true)
end
%% Avg Displacement - CellInside
if isCellSeg
    avgDispCellInside_CellArray = cellfun(@(x) cell2mat(x),avgDisp_CellInside_Group,'unif',false);
    samNum=cellfun(@numel,avgDispCellInside_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        avgDispCellInside_CellArray = cellfun(@(x) cellfun(@mean,x),avgDisp_CellInside_Group,'unif',false);
    end
    h1=figure; 
    boxPlotCellArray(avgDispCellInside_CellArray,nameList,1,false,true)
    ylabel('Displacement, average (um)')
    title('Average displacement over cell inside')
    hgexport(h1,strcat(figPath,'/avgDispCellInside'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/avgDispCellInside'),'-v7.3')
    print(h1,strcat(figPath,'/avgDispCellInside.tif'),'-dtiff')

    tableAvgDispCellInside_CellArray=table(avgDispCellInside_CellArray,'RowNames',nameList);
    writetable(tableAvgDispCellInside_CellArray,strcat(dataPath,'/avgDispCellInside.csv'),'WriteRowNames',true) % fixed: was overwriting avgDispCell.csv
end
%% Total force - Cell
if isCellSeg
    totForceCell_CellArray = cellfun(@(x) cell2mat(x),totalForce_Cell_Group,'unif',false);
    samNum=cellfun(@numel,totForceCell_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        totForceCell_CellArray = cellfun(@(x) cellfun(@mean,x),totalForce_Cell_Group,'unif',false);
    end
    h1=figure; 
    boxPlotCellArray(totForceCell_CellArray,nameList,1,false,true)
    ylabel('Total force (nN)')
    title('Total force in a cell')
    hgexport(h1,strcat(figPath,'/totForceCell'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/totForceCell'),'-v7.3')
    print(h1,strcat(figPath,'/totForceCell.tif'),'-dtiff')

    tableTotalForce_Cell=table(totForceCell_CellArray,'RowNames',nameList);
    writetable(tableTotalForce_Cell,strcat(dataPath,'/totalForce_Cell.csv'),'WriteRowNames',true)
end
%% Total force - CellPeri
if isCellSeg
    try
        totForceCellPeri_CellArray = cellfun(@(x) cell2mat(x'),totalForce_CellPeri_Group,'unif',false);
        boxPlotCellArray(totForceCellPeri_CellArray,nameList,1,false,true)
    catch
        totForceCellPeri_CellArray = cellfun(@(x) cell2mat(x),totalForce_CellPeri_Group,'unif',false);
    end
    samNum=cellfun(@numel,totForceCellPeri_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        totForceCellPeri_CellArray = cellfun(@(x) cellfun(@mean,x),totalForce_CellPeri_Group,'unif',false);
    end
    h1=figure; 
    boxPlotCellArray(totForceCellPeri_CellArray,nameList,1,false,true)
    ylabel('Total force (nN)')
    title('Total force in a cell periphery')
    hgexport(h1,strcat(figPath,'/totForceCellPeri'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/totForceCellPeri'),'-v7.3')
    print(h1,strcat(figPath,'/totForceCellPeri.tif'),'-dtiff')

    tableTotalForce_CellPeri=table(totForceCellPeri_CellArray,'RowNames',nameList);
    writetable(tableTotalForce_CellPeri,strcat(dataPath,'/totalForce_CellPeri.csv'),'WriteRowNames',true)
end
%% Total force - CellInside
if isCellSeg
    try
        totForceCellInside_CellArray = cellfun(@(x) cell2mat(x'),totalForce_CellInside_Group,'unif',false);
        boxPlotCellArray(totForceCellInside_CellArray,nameList,1,false,true)
    catch
        totForceCellInside_CellArray = cellfun(@(x) cell2mat(x),totalForce_CellInside_Group,'unif',false);
    end
    samNum=cellfun(@numel,totForceCellInside_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        totForceCellInside_CellArray = cellfun(@(x) cellfun(@mean,x),totalForce_CellInside_Group,'unif',false);
    end
    h1=figure; 
    boxPlotCellArray(totForceCellInside_CellArray,nameList,1,false,true)
    ylabel('Total force (nN)')
    title('Total force in a cell interior')
    hgexport(h1,strcat(figPath,'/totForceCellInside'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/totForceCellInside'),'-v7.3')
    print(h1,strcat(figPath,'/totForceCellInside.tif'),'-dtiff')

    tableTotalForce_CellInside=table(totForceCellInside_CellArray,'RowNames',nameList);
    writetable(tableTotalForce_CellInside,strcat(dataPath,'/totalForce_CellInside.csv'),'WriteRowNames',true)
end
%% Total force - FOV
totForceFOV_CellArray = cellfun(@(x) cell2mat(x),totalForce_FOV_Group,'unif',false);
    samNum=cellfun(@numel,totForceFOV_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        totForceFOV_CellArray = cellfun(@(x) cellfun(@mean,x),totalForce_FOV_Group,'unif',false);
    end
h1=figure; 
boxPlotCellArray(totForceFOV_CellArray,nameList,1,false,true)
ylabel('Total force (nN)')
title('Total force in a field of view')
hgexport(h1,strcat(figPath,'/totForceFOV'),hgexport('factorystyle'),'Format','eps')
hgsave(h1,strcat(figPath,'/totForceFOV'),'-v7.3')
print(h1,strcat(figPath,'/totForceFOV.tif'),'-dtiff')

tableTotalForce_FOV=table(totForceFOV_CellArray,'RowNames',nameList);
writetable(tableTotalForce_FOV,strcat(dataPath,'/totalForce_FOV.csv'))
%% Avg force - Cell
if isCellSeg
    avgForceCell_CellArray = cellfun(@(x) cell2mat(x),avgForce_Cell_Group,'unif',false);
    samNum=cellfun(@numel,avgForceCell_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        avgForceCell_CellArray = cellfun(@(x) cellfun(@mean,x),avgForce_Cell_Group,'unif',false);
    end
    h1=figure; 
    boxPlotCellArray(avgForceCell_CellArray,nameList,1,false,true)
    ylabel('Average traction (Pa)')
    title('Average traction in a cell')
    hgexport(h1,strcat(figPath,'/avgForceCell'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/avgForceCell'),'-v7.3')
    print(h1,strcat(figPath,'/avgForceCell.tif'),'-dtiff')

    tableAvgForce_Cell=table(avgForceCell_CellArray,'RowNames',nameList);
    writetable(tableAvgForce_Cell,strcat(dataPath,'/avgForce_Cell.csv'),'WriteRowNames',true)
end
%% Avg force - CellPeri
if isCellSeg
    try
        avgForceCellPeri_CellArray = cellfun(@(x) cell2mat(x'),avgForce_CellPeri_Group,'unif',false);
        boxPlotCellArray(avgForceCellPeri_CellArray,nameList,1,false,true)
    catch
        avgForceCellPeri_CellArray = cellfun(@(x) cell2mat(x),avgForce_CellPeri_Group,'unif',false);
    end
    samNum=cellfun(@numel,avgForceCellPeri_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        avgForceCellPeri_CellArray = cellfun(@(x) cellfun(@mean,x),avgForce_CellPeri_Group,'unif',false);
    end
    h1=figure; 
    boxPlotCellArray(avgForceCellPeri_CellArray,nameList,1,false,true)
    ylabel('Avg traction (Pa)')
    title('Average traction in a cell periphery')
    hgexport(h1,strcat(figPath,'/avgForceCellPeri'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/avgForceCellPeri'),'-v7.3')
    print(h1,strcat(figPath,'/avgForceCellPeri.tif'),'-dtiff')

    tableAvgForce_CellPeri=table(avgForceCellPeri_CellArray,'RowNames',nameList);
    writetable(tableAvgForce_CellPeri,strcat(dataPath,'/AvgForce_CellPeri.csv'),'WriteRowNames',true)
end
%% Average force - CellInside
if isCellSeg
    try
        avgForceCellInside_CellArray = cellfun(@(x) cell2mat(x'),avgForce_CellInside_Group,'unif',false);
        boxPlotCellArray(avgForceCellInside_CellArray,nameList,1,false,true)
    catch
        avgForceCellInside_CellArray = cellfun(@(x) cell2mat(x),avgForce_CellInside_Group,'unif',false);
    end
    samNum=cellfun(@numel,avgForceCellInside_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        avgForceCellInside_CellArray = cellfun(@(x) cellfun(@mean,x),avgForce_CellInside_Group,'unif',false);
    end
    h1=figure; 
    boxPlotCellArray(avgForceCellInside_CellArray,nameList,1,false,true)
    ylabel('Average traction (Pa)')
    title('Average traction in a cell interior')
    hgexport(h1,strcat(figPath,'/avgForceCellInside'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/avgForceCellInside'),'-v7.3')
    print(h1,strcat(figPath,'/avgForceCellInside.tif'),'-dtiff')

    tableAvgForce_CellInside=table(avgForceCellInside_CellArray,'RowNames',nameList);
    writetable(tableAvgForce_CellInside,strcat(dataPath,'/avgForce_CellInside.csv'),'WriteRowNames',true)
end
%% Change in mean traction (CellInside): last frame - first frame
if isCellSeg
    dAvgTractionCellInside_CellArray = cellfun(@(x) x(:), dAvgTraction_CellInside_Group, 'unif', false);

    h1 = figure;
    boxPlotCellArray(dAvgTractionCellInside_CellArray, nameList, 1, false, true);
    ylabel('\Delta mean traction (Pa)  (last - first)');
    title('Change in mean traction in a cell interior');

    hgexport(h1, strcat(figPath,'/dAvgTractionCellInside'), hgexport('factorystyle'), 'Format','eps');
    hgsave(h1, strcat(figPath,'/dAvgTractionCellInside'), '-v7.3');
    print(h1, strcat(figPath,'/dAvgTractionCellInside.tif'), '-dtiff');

    table_dAvgTraction_CellInside = table(dAvgTractionCellInside_CellArray, 'RowNames', nameList);
    writetable(table_dAvgTraction_CellInside, strcat(dataPath,'/dAvgTractionCellInside.csv'), 'WriteRowNames', true);
end

    %% Pre (frame10 - frame1): baseline drift/vehicle period
if isCellSeg    
    dPre_CellArray = cellfun(@(x) x(:), dAvgTractionPre_CellInside_Group, 'unif', false);
    h1=figure('Color','w');
    boxPlotCellArray(dPre_CellArray, nameList, 1, false, true);
    ylabel('\Delta mean traction (Pa)  (frame10 - frame1)');
    title('Baseline change in mean traction (0-30 min)');
    hgexport(h1, strcat(figPath,'/dAvgTractionPre_CellInside'), hgexport('factorystyle'), 'Format','eps');
    hgsave(h1, strcat(figPath,'/dAvgTractionPre_CellInside'), '-v7.3');
    print(h1, strcat(figPath,'/dAvgTractionPre_CellInside.tif'), '-dtiff');

    table_dAvgTractionPre_CellInside = table(dPre_CellArray, 'RowNames', nameList);
    writetable(table_dAvgTractionPre_CellInside, strcat(dataPath,'/dAvgTractionPre_CellInside.csv'), 'WriteRowNames', true);
end
%% post (last - frame11): after TNFa addition
if isCellSeg
    dAvgTractionPost_CellInside_CellArray = cellfun(@(x) x(:), dAvgTractionPost_CellInside_Group, 'unif', false);
    h1=figure('Color','w');
    boxPlotCellArray(dAvgTractionPost_CellInside_CellArray, nameList, 1, false, true);
    ylabel('\Delta mean traction (Pa)  (last - frame11)');
    title('Post-TNF\alpha change in mean traction (30 min - end)');
    hgexport(h1, strcat(figPath,'/dAvgTractionPost_CellInside'), hgexport('factorystyle'), 'Format','eps');
    hgsave(h1, strcat(figPath,'/dAvgTractionPost_CellInside'), '-v7.3');
    print(h1, strcat(figPath,'/dAvgTractionPost_CellInside.tif'), '-dtiff');

    table_dAvgTractionPost_CellInside = table(dAvgTractionPost_CellInside_CellArray, 'RowNames', nameList);
    writetable(table_dAvgTractionPost_CellInside, strcat(dataPath,'/dAvgTractionPost_CellInside.csv'), 'WriteRowNames', true);
end    
    %% optional: immediate step at TNF? addition (frame11 - frame10)
if isCellSeg
    dStep_CellArray = cellfun(@(x) x(:), stepAvgTraction_CellInside_Group, 'unif', false);
    h1=figure('Color','w');
    boxPlotCellArray(dStep_CellArray, nameList, 1, false, true);
    ylabel('\Delta mean traction (Pa)  (frame11 - frame10)');
    title('Immediate change at TNF\alpha addition');
    hgexport(h1, strcat(figPath,'/stepAvgTraction_CellInside'), hgexport('factorystyle'), 'Format','eps');
    hgsave(h1, strcat(figPath,'/stepAvgTraction_CellInside'), '-v7.3');
    print(h1, strcat(figPath,'/stepAvgTraction_CellInside.tif'), '-dtiff');

    table_stepAvgTraction_CellInside = table(dStep_CellArray, 'RowNames', nameList);
    writetable(table_stepAvgTraction_CellInside, strcat(dataPath,'/stepAvgTraction_CellInside.csv'), 'WriteRowNames', true);
end

%% Spread Area - all frames
if isCellSeg
    spreadArea_CellArray = cellfun(@(x) cell2mat(x),spreadArea_Group,'unif',false);
    samNum=cellfun(@numel,spreadArea_CellArray);
    if length(samNum)>1 && (samNum(1)>10*samNum(2) || samNum(2)>10*samNum(1))
        spreadArea_CellArray = cellfun(@(x) cellfun(@mean,x),spreadArea_Group,'unif',false);
    end
    h1=figure; 
    boxPlotCellArray(spreadArea_CellArray,nameList,1,false,true)
    ylabel('Spread area (um2)')
    title('Cell spread area')
    hgexport(h1,strcat(figPath,'/spreadAreaBox'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/spreadAreaBox'),'-v7.3')
    print(h1,strcat(figPath,'/spreadAreaBox.tif'),'-dtiff')

    tableSpreadArea=table(spreadArea_CellArray,'RowNames',nameList);
    writetable(tableSpreadArea,strcat(dataPath,'/spreadArea.csv'),'WriteRowNames',true)
end
%% Spread Area - sampling mean per each movie
if isCellSeg
    spreadArea_Mean = cellfun(@(x) cellfun(@mean,x),spreadArea_Group,'unif',false);
    samNumMean=cellfun(@numel,spreadArea_Mean);
    h1=figure; 
    barPlotCellArray(spreadArea_Mean,nameList',1)
    ylabel('Spread area (\mum^2)')
    title('Cell spread area')
    hgexport(h1,strcat(figPath,'/spreadArea'),hgexport('factorystyle'),'Format','eps')
    hgsave(h1,strcat(figPath,'/spreadArea'),'-v7.3')
    print(h1,strcat(figPath,'/spreadArea.tif'),'-dtiff')

    tableSpreadArea=table(spreadArea_CellArray,'RowNames',nameList);
    writetable(tableSpreadArea,strcat(dataPath,'/spreadArea.csv'),'WriteRowNames',true)
end

%% =========================
% OtherChannelSampling: Mask mean intensity (all frames pooled)
% =========================
try
    meanInt_Mask_GroupCellArray = cellfun(@(x) cell2mat(x), meanInt_Mask_Group, 'unif', false);

    h1 = figure;
    boxPlotCellArray(meanInt_Mask_GroupCellArray, nameList, 1, false, true);
    ylabel('Mean intensity (mask)');
    title('OtherChannelSampling: mean intensity in mask (all frames)');

    hgexport(h1, strcat(figPath,'/otherChannel_maskMeanIntensity_allFrames'), hgexport('factorystyle'), 'Format','eps');
    hgsave(h1, strcat(figPath,'/otherChannel_maskMeanIntensity_allFrames'), '-v7.3');
    print(h1, strcat(figPath,'/otherChannel_maskMeanIntensity_allFrames.tif'), '-dtiff');

    tableMeanInt_AllFrames = table(meanInt_Mask_GroupCellArray, 'RowNames', nameList);
    writetable(tableMeanInt_AllFrames, strcat(dataPath,'/otherChannel_maskMeanIntensity_allFrames.csv'), 'WriteRowNames', true);
catch ME
    warning(ME.identifier,'Failed plotting mask mean intensity (all frames): %s', ME.message);
end

%% =========================
% OtherChannelSampling: Mask mean intensity (per-movie mean)
% =========================
try
    meanInt_Mask_PerMovieMean = cellfun(@(condCell) cellfun(@(v) nanmean(v(:)), condCell), ...
        meanInt_Mask_Group, 'unif', false);

    h1 = figure;
    boxPlotCellArray(meanInt_Mask_PerMovieMean, nameList, 1, false, true);
    ylabel('Mean intensity (mask), per-movie mean');
    title('OtherChannelSampling: per-movie mean intensity (mask)');

    hgexport(h1, strcat(figPath,'/otherChannel_maskMeanIntensity_perMovieMean'), hgexport('factorystyle'), 'Format','eps');
    hgsave(h1, strcat(figPath,'/otherChannel_maskMeanIntensity_perMovieMean'), '-v7.3');
    print(h1, strcat(figPath,'/otherChannel_maskMeanIntensity_perMovieMean.tif'), '-dtiff');

    tableMeanInt_PerMovie = table(meanInt_Mask_PerMovieMean, 'RowNames', nameList);
    writetable(tableMeanInt_PerMovie, strcat(dataPath,'/otherChannel_maskMeanIntensity_perMovieMean.csv'), 'WriteRowNames', true);
catch ME
    warning(ME.identifier,'Failed plotting mask mean intensity (per-movie mean): %s', ME.message);
end

%% =========================
% OtherChannelSampling: Mask dF/F0 (all frames pooled)
% =========================
try
    dFF0_Mask_GroupCellArray = cellfun(@(x) cell2mat(x), dFF0_Mask_Group, 'unif', false);

    h1 = figure;
    boxPlotCellArray(dFF0_Mask_GroupCellArray, nameList, 1, false, true);
    ylabel('\DeltaF/F0 (mask)');
    title('OtherChannelSampling: dF/F0 in mask (all frames)');

    hgexport(h1, strcat(figPath,'/otherChannel_mask_dFF0_allFrames'), hgexport('factorystyle'), 'Format','eps');
    hgsave(h1, strcat(figPath,'/otherChannel_mask_dFF0_allFrames'), '-v7.3');
    print(h1, strcat(figPath,'/otherChannel_mask_dFF0_allFrames.tif'), '-dtiff');

    tableDFF0_AllFrames = table(dFF0_Mask_GroupCellArray, 'RowNames', nameList);
    writetable(tableDFF0_AllFrames, strcat(dataPath,'/otherChannel_mask_dFF0_allFrames.csv'), 'WriteRowNames', true);
catch ME
    warning(ME.identifier,'Failed plotting mask dF/F0 (all frames): %s', ME.message);
end

%% =========================
% OtherChannelSampling: Mask dF/F0 (per-movie mean)
% =========================
try
    dFF0_Mask_PerMovieMean = cellfun(@(condCell) cellfun(@(v) nanmean(v(:)), condCell), ...
        dFF0_Mask_Group, 'unif', false);

    h1 = figure;
    boxPlotCellArray(dFF0_Mask_PerMovieMean, nameList, 1, false, true);
    ylabel('\DeltaF/F0 (mask), per-movie mean');
    title('OtherChannelSampling: per-movie mean dF/F0 (mask)');

    hgexport(h1, strcat(figPath,'/otherChannel_mask_dFF0_perMovieMean'), hgexport('factorystyle'), 'Format','eps');
    hgsave(h1, strcat(figPath,'/otherChannel_mask_dFF0_perMovieMean'), '-v7.3');
    print(h1, strcat(figPath,'/otherChannel_mask_dFF0_perMovieMean.tif'), '-dtiff');

    tableDFF0_PerMovie = table(dFF0_Mask_PerMovieMean, 'RowNames', nameList);
    writetable(tableDFF0_PerMovie, strcat(dataPath,'/otherChannel_mask_dFF0_perMovieMean.csv'), 'WriteRowNames', true);
catch ME
    warning(ME.identifier,'Failed plotting mask dF/F0 (per-movie mean): %s', ME.message);
end

%% save entire workspace for later
save([dataPath filesep 'allData.mat'])
