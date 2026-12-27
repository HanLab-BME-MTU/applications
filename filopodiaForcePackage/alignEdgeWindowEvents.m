function A = alignEdgeWindowEvents(E, varargin)
%ALIGNEDGEWINDOWEVENTS Align edge traction to protrusion and retraction onsets.
%
%   A = alignEdgeWindowEvents(E)                 E from filopodiaEdgeWindows
%   A = alignEdgeWindowEvents(E, 'Band', 1, 'Measure', 'trac')
%
% Onsets come from the morphodynamics event detector (getProtrusionEvents /
% detectProtrusionEvents, eventAlignment folder), the same one used by
% alignProtrusionEvents.m. Unlike alignProtrusionEvents, which aligns in
% frames, the traces here are resampled onto a common time grid in seconds so
% that movies with different frame intervals (2 to 7 s) can be pooled.
%
% Activity = window traction / far background of the movie (median over frames
% of the median |t| at force nodes > 5 um from the cell; Normalize 'far'), so 1
% means background level. Each event is tagged as a filopodium
% event when a P4 filopodium base sat on that window within +-FiloWin_s of the
% onset.
%
% Output
%   A.tau            1 x nTau time from onset (s)
%   A.PO.act, A.PO.vel   nEvent x nTau, protrusion onsets (activity, nm/s)
%   A.RO.act, A.RO.vel   same for retraction onsets
%   A.PO.info, A.RO.info  table: slice, frame, filo, protDist_um (distance of
%                    that phase, um), dur_s (phase duration), vAvg_nmps (mean
%                    phase speed, unsigned); PO rows describe the protrusion
%                    phase, RO rows the retraction phase of the same cycle
%   A.state          table of activity by edge state (protruding, retracting,
%                    quiescent) x filo / no filo, per movie (medians)
%   A.params
%
% Sangyoon Han lab, 2026-12.

ip = inputParser;
ip.addParameter('Band', 1);
ip.addParameter('Measure', 'trac');          % 'trac' (|t|) or 'tracIn' (inward)
ip.addParameter('Normalize', 'far');         % 'far' (movie far background) or 'none'
ip.addParameter('Tau_s', -60:2:90);
ip.addParameter('dThreshold_um', 0.5);
ip.addParameter('MinFinite', 0.8);
ip.addParameter('FiloWin_s', 10);
ip.addParameter('StateThr_nmps', 20);
ip.addParameter('StateSmooth_s', 10);
ip.parse(varargin{:});
prm = ip.Results;

dt = E.dt; pix = E.pix; tau = prm.Tau_s;
vel = E.vel_pxpf; [nS, nF] = size(vel);
act = E.(prm.Measure)(:, :, prm.Band);
if size(act, 2) < nF, act(:, end+1:nF) = NaN; end
act = act(:, 1:nF);
if strcmp(prm.Normalize, 'far')
    % one background per movie (median of the per-frame far backgrounds > 0);
    % per-frame values are noisy and are 0 in frames without a far region
    fb = E.farMed(E.farMed > 0 & isfinite(E.farMed));
    A0bg = median(fb); if isempty(fb), A0bg = NaN; end
    act = act ./ A0bg;
end
filo = E.filoTag(:, 1:nF);

% usable slices: enough finite velocities; fill short gaps
okS = mean(isfinite(vel), 2) >= prm.MinFinite;
velF = vel;
for s = find(okS)'
    velF(s, :) = fillmissing(vel(s, :), 'linear', 'EndValues', 'nearest');
end
idxS = find(okS);
A = struct('bg', NaN, 'tau', tau, 'params', prm, 'nSlices', nS, 'nUsable', numel(idxS), 'dt', dt, 'fracState', []);
emptyInfo = table(zeros(0,1), zeros(0,1), false(0,1), zeros(0,1), zeros(0,1), zeros(0,1), ...
    'VariableNames', {'slice', 'frame', 'filo', 'protDist_um', 'dur_s', 'vAvg_nmps'});
A.PO = struct('act', zeros(0, numel(tau)), 'vel', zeros(0, numel(tau)), 'info', emptyInfo);
A.RO = A.PO;
if exist('A0bg','var'), A.bg = A0bg; end
if numel(idxS) < 2, A.state = table(); return; end

dThr = prm.dThreshold_um*1000/pix;
try
    pE = getProtrusionEvents(velF(idxS, :), dThr);
catch ME
    warning('getProtrusionEvents failed: %s', ME.message); A.state = table(); return
end
w = round(prm.FiloWin_s/dt); tFr = (1:nF);
for q = 1:numel(idxS)
    s = idxS(q); ev = pE.events{q};
    for k = 1:ev.nCycle
        c = ev.cycle{k};
        A.PO = addEvent(A.PO, c.protrusionOnset, s, c, 'protrusion');
        A.RO = addEvent(A.RO, c.retractionOnset, s, c, 'retraction');
    end
end

    function X = addEvent(X, r, s, c, ph)
        if isempty(r) || ~isfinite(r), return; end
        ttE = (tFr - r)*dt;
        aE = interp1(ttE, act(s, :), tau, 'linear', NaN);
        vE = interp1(ttE, E.vel_nmps(s, 1:nF), tau, 'linear', NaN);
        frE = max(1, r-w):min(nF, r+w);
        dE = getf(c, [ph 'Distance'])*pix/1000;         % px -> um
        duE = getf(c, [ph 'Time'])*dt;                    % frames -> s
        vaE = abs(getf(c, ['avg' upper(ph(1)) ph(2:end) 'Velocity']))*pix/dt;   % px/frame -> nm/s
        X.act(end+1, :) = aE; X.vel(end+1, :) = vE;
        X.info(end+1, :) = {s, r, any(filo(s, frE)), dE, duE, vaE};
    end

% activity by edge state, filo vs not (per-window-frame medians)
k = max(1, round(prm.StateSmooth_s/dt));
vs = movmean(E.vel_nmps(idxS, 1:nF), k, 2, 'omitnan');
a = act(idxS, :); f = filo(idxS, :);
st = zeros(size(vs)); st(vs > prm.StateThr_nmps) = 1; st(vs < -prm.StateThr_nmps) = -1;
names = {'retracting', 'quiescent', 'protruding'};
rows = {};
for sv = -1:1
    for ff = [false true]
        m = st == sv & f == ff & isfinite(a);
        rows(end+1, :) = {names{sv+2}, ff, nnz(m), median(a(m))}; %#ok<AGROW>
    end
end
A.state = cell2table(rows, 'VariableNames', {'state', 'filo', 'n', 'medianAct'});
A.fracState = [mean(st(:) == -1), mean(st(:) == 0), mean(st(:) == 1)];
end

function v = getf(c, f)
v = NaN;
if isfield(c, f) && ~isempty(c.(f)) && isnumeric(c.(f)), v = double(c.(f)(1)); end
end
