function [outlierIndex, sparseIndex, r,neighborhood_distance] = detectVectorFieldOutliersTFM(data,varargin)
% detectVectorFieldOutliersTFM detect and return the outliers in a vector field
%
% Synopsis:        outlierIdx = detectVectorFieldOutliersTFM(data)
%                  [outlierIdx,r] = detectVectorFieldOutliersTFM(data,2)
%
% This function detects outliers within a vectorial field using an extended
% version of the 'median test' of Westerweel et al. 1994, adapted for PTV.
% After finding neighbors within an average bead distance using KDTree,
% the algorithm calculates the directional fluctuation and norm of vector fluctuation
% with respect to the neighborhood median residual for each vertex.
% A threshold is then applied to this quantity to extract
% the outliers. Directional fluctuation weights more than vector norm
% fluctuation in usual TFM experiment.
%
% Input:
%      data - a vector field, i.e. a matrix of size nx4 where the two first
%      columns give the positions and the two last the displacement
%
%      threshold (optional) - a threshold for the detection criterion.
%      Usually values are between 2-4 depending on the stringency.
%
%      weighted (optional) - a boolean. If true (default), each neighbor's
%      contribution to the local median/residual is normalized by its
%      distance to the center point (see 'd' below) -- this is the
%      TFM-specific extension added in 2015. If false, the classic,
%      un-normalized Westerweel median test is used instead (raw
%      displacement vectors only, no distance weighting). This flag used
%      to be accepted but silently ignored -- see "BUGFIX (dead
%      'weighted' flag)" below -- it is now wired up so it actually
%      switches behavior, which also makes it useful for A/B testing
%      whether the distance weighting is over-flagging real signal in
%      strongly-deformed regions (see note below).
%
% Input check
ip=inputParser;
ip.addRequired('data',@(x) size(x,2)==4);
ip.addOptional('threshold',2,@isscalar);
ip.addOptional('weighted' ,1,@isscalar);
ip.addParamValue('epsilon',.1,@isscalar);
ip.addParamValue('maxDist',20,@isscalar);
ip.parse(data,varargin{:})
threshold=ip.Results.threshold;
weighted=ip.Results.weighted;
epsilon=ip.Results.epsilon;
maxDist=ip.Results.maxDist;
% NOTE (2026): this function's own docstring above says typical
% 'threshold' values run 2-4. If a caller passes something far below
% that (e.g. 0.25, as seen in a recent TFM package run), 'r' -- a
% standardized residual -- will exceed that bar almost everywhere,
% including in regions of genuine large, spatially coherent displacement
% (not just isolated tracking noise), because those regions differ from
% their immediate surroundings by construction. This does not change
% behavior, just surfaces the mismatch so it isn't missed silently.
if threshold < 1
    warning('detectVectorFieldOutliersTFM:LowThreshold', ...
        ['threshold=%.3g is well below the range this function''s own ' ...
         'documentation describes as typical (2-4). At this level, nearly ' ...
         'all local fluctuation -- including genuine large, spatially ' ...
         'coherent displacements, not just noise -- will be flagged as an ' ...
         'outlier. If real signal is being removed, try raising this value.'], ...
        threshold);
end
% Filter out NaN from the initial data (but keep the index for the
% outliers)
ind=find(~isnan(data(:,3)));
dataNoNan=data(ind,:);

% Take out duplicate points (Sangyoon)
[dataU,idata,~] = unique(dataNoNan,'rows'); %data2 = data(idata,:),data = data2(iudata,:)

% calculate maximum closest distance
distance=zeros(length(dataU),1);
% distanceAll=cell(length(data),1); % the second closest distance
distance2=NaN(length(dataU),1); % the second closest distance
neiBeadsWhole = dataU(:,1:2);
% parfor i=1:length(data) % for each vector, we calculate closest distance and neighboring vectors in 5 times bigger distance vicinity, get the second closest distance
%     neiBeads = neiBeadsWhole;
%     % neiBeads(i,:)=[];
%     [~,distance(i)] = KDTreeClosestPoint(neiBeads,data(i,1:2));
%     [~,curDistanceAll] = KDTreeBallQuery(neiBeads,data(i,1:2),5*distance(i));
%     if length(curDistanceAll{1})>1
%         distance2(i) = curDistanceAll{1}(2);
%     else
%         distance2(i) = NaN;
%     end
% end
for scanDist=1:maxDist % Get the distance until each point has at least 2 neighbors
    [~,distance] = KDTreeBallQuery(neiBeadsWhole,dataU(:,1:2),scanDist);
    idxBeadsEnoughNeis = cellfun(@length,distance);
    if quantile(idxBeadsEnoughNeis,0.01)>=3
        break
    end
end
% Get the 2nd closest distance
distance2(idxBeadsEnoughNeis>1)=cellfun(@(x) x(2),distance(idxBeadsEnoughNeis>1));
% Discard vectors that are in sparse location
% This takes too much time, and distance2 is not gaussian-mixture
% opts = statset('maxIter', 200);
% objDist = cell(3,1);
% n = 0;
% lastwarn('');
% [~, msgidlast] = lastwarn;
% warning('off','stats:gmdistribution:FailedToConverge')
% warning('off','stats:gmdistribution:MissingData')
% fitError = false;
% model-like. Coverting to use median
% while ~strcmp(msgidlast,'stats:gmdistribution:FailedToConverge') && n<4 && ~fitError
%     n = n+1;
%     try
%         objDist{n} = gmdistribution.fit(distance2, n, 'Options', opts);
%         [~, msgidlast] = lastwarn;
%     catch
%         fitError=true;
%     end
% end
% if n>1
%     objDist = objDist(1:n-1);
%     [~,idx] = min(cellfun(@(i) i.BIC, objDist));
%     objDist = objDist{idx};
%     [mu,idx] = sort(objDist.mu);
%     svec = squeeze(objDist.Sigma(:,:,idx));
%     if length(mu)>1
%         threshDist= max(mu(1)+4*svec(1),mu(2)+4*svec(2));
%     else
%         threshDist= mu+4*svec;
%     end
% elseif n==1 && fitError
%     threshDist = 2*mean(distance2);
% end
threshDist = nanmean(distance2)+2*nanstd(distance2);
idxCloseVectors = distance2<=threshDist & ~isnan(distance2);
neighborhood_distance = 5*max(distance2(idxCloseVectors));%quantile(distance,0.95);%mean(distance);%size(refFrame,1)*size(refFrame,2)/length(beads);
idAwayVectors = distance2>neighborhood_distance | isnan(distance2);
idxCloseEnoughVectors = distance2<neighborhood_distance & ~isnan(distance2);
dataFiltered = dataU(idxCloseEnoughVectors,:);
idCloseEnoughVectors = find(idxCloseEnoughVectors);
% Find neighbors and distances
% [idx,neiDist] = KDTreeBallQuery(data(:,1:2), data(:,1:2), neighborhood_distance);
[idx,neiDist] = KDTreeBallQuery(dataFiltered(:,1:2), dataFiltered(:,1:2), neighborhood_distance);
% For those who have too few neighbors, increase distance to include more
% neighbors - SH 170308
numNeis = cellfun(@numel,idx);
try
    warning('off','stats:gmdistribution:FailedToConverge')
    opts = statset('maxIter', 20);
    objDist = gmdistribution.fit(numNeis, 3, 'Options', opts);
    thresNumNeis = min(objDist.mu);
catch
    thresNumNeis = quantile(numNeis,0.1);
end
idxTooFewNeis = numNeis<thresNumNeis;
[idx(idxTooFewNeis),neiDist(idxTooFewNeis)] = KDTreeBallQuery(dataFiltered(:,1:2), dataFiltered(idxTooFewNeis,1:2), 2*neighborhood_distance);
% objDist.Sigma
% Get the triangulation edges and calculate all distances
% edges= tri.edges;
% dp=(data(edges(:,2),1:2)-data(edges(:,1),1:2));
% D= cellfun(@(x) sqrt(sum(x.^2)),neiDist);
% if ~weighted
%     D=ones(size(D));
% end
% Convert the edge list into an adjacency list
% nodes = unique([edges(:,1)' edges(:,2)']);
% N=cell(numel(nodes),1);
% E=cell(numel(nodes),1);
% for e=1:size(edges,1);
%     N{edges(e,1)}=[N{edges(e,1)},edges(e,2)];
%     E{edges(e,1)}=[E{edges(e,1)},e];
%     N{edges(e,2)}=[N{edges(e,2)},edges(e,1)];
%     E{edges(e,2)}=[E{edges(e,2)},e];
% end
N = idx;
% Measure weighted local and neighborhood velocities
options = {1:size(dataFiltered,1),'Unif',false};
% d =arrayfun(@(x)D(E{x}),options{:});
d = neiDist;
% BUGFIX (dead 'weighted' flag): the original 2011 version could turn
% distance-weighting off (the commented-out "if ~weighted, D=ones(...)"
% above), but when this was refactored for TFM in 2015 that toggle was
% never reconnected to the new 'd' variable -- 'weighted' was still
% parsed from the input but had no effect anywhere in the active code.
% Every call ran fully distance-weighted regardless of what was passed.
% Restored so 'weighted' actually does something again.
%
% Why this matters for "real large vectors get flagged as outliers":
% with weighting on, both a point's own displacement (localVel below)
% and each of its neighbors' displacements (neighVel below) get divided
% by that neighbor's distance to the center point. In a region under
% strong real local strain/deformation (exactly where a genuinely large,
% real displacement is likely to sit), the local bead spacing itself is
% often locally compressed or stretched, which can inflate or distort
% these distance-normalized residuals on top of the true velocity
% difference -- i.e. the weighting can make a real anomaly look even
% more anomalous than it physically is, independent of the base
% threshold. Setting weighted=false switches to the classic, distance-
% -unweighted median test (matches the threshold~2-4 range this
% function's docstring describes), which is a reasonable one-line A/B
% test if raising 'threshold' alone doesn't fully fix genuine signal
% being removed.
if ~weighted
    d = cellfun(@(x) ones(size(x)), d, 'UniformOutput', false);
end
localVel=arrayfun(@(x)dataFiltered(x,3:4)/(median(d{x})+epsilon),options{:}); % Velocity (or displacement) vector
% of individual points normalized by median distance to the points.
neighVel=arrayfun(@(x)dataFiltered(N{x},3:4)./repmat(d{x}+epsilon,1,2),options{:}); % Velocities (or displacements)
% of all the neighboring vectors
% Get median weighted neighborhood velocity
medianVel=cellfun(@median,neighVel,'Unif',false);
% Calculate normalized fluctuation using neighborhood residuals
medianRes=arrayfun(@(x) median(abs(neighVel{x}-repmat(medianVel{x},size(neighVel{x},1),1))),options{:});
normFluct = arrayfun(@(x) abs(localVel{x}-medianVel{x})./(medianRes{x}+epsilon),options{:});
r=cellfun(@norm, normFluct);
% % Get median weighted magnited and orientation separately -added by SH
% % 170307
% critAng=pi/8;
% rOri = cellfun(@(x,y) acos(x*y'/(norm(x)*norm(y))),medianVel,localVel);
% Filter outliers using threshold
% outlierIndex = ind(idata([idCloseVectors(r.^(1/2).*(rOri/critAng).^1.5>threshold)]));
outlierIndex = ind(idata(idCloseEnoughVectors(r>threshold)));
sparseIndex = ind(idata(idAwayVectors));