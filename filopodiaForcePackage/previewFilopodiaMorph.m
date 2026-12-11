function [filo, dbg] = previewFilopodiaMorph(MD, fr, varargin)
%PREVIEWFILOPODIAMORPH  Run the morphology-based filopodia detection
%(detectFilopodiaMorph) on one frame of a movie and show the result. For
%testing the method before it is wired into the package; nothing is saved.
%
%   previewFilopodiaMorph(MD)                      % middle frame, defaults
%   previewFilopodiaMorph(MD, 30)
%   previewFilopodiaMorph(MD, 30, 'NullPct',99.5, 'MaxGap',15, 'BumpRadius',15)
%   [filo, dbg] = previewFilopodiaMorph('/path/to/movieData.mat', 30);
%
% Uses the P1 channel and body mask (P1 must have been run for the frame) and
% the bleed-through-corrected image. Any detectFilopodiaMorph parameter can be
% given as a name/value pair.
% Display: cyan = cell body, colored lines = filopodia (base -> tip), filled
% dot = tip, small circle = base, grey + = seeds that did not give a filopodium.
% Sangyoon J. Han / 2026

if ischar(MD) || isstring(MD), MD = MovieData.load(char(MD)); end
if nargin < 2 || isempty(fr), fr = max(1, round(MD.nFrames_/2)); end
p = struct();
for k = 1:2:numel(varargin), p.(varargin{k}) = varargin{k+1}; end

ip = MD.getProcessIndex('FilopodiaSegmentationProcess',1,0);
assert(~isempty(ip), 'Run P1 (segmentation) first.');
pr = MD.processes_{ip};
iChan = pr.funParams_.ChannelIndex(1);
fn = fullfile(pr.funParams_.OutputDirectory, sprintf('filoSeg_frame_%04d.mat', fr));
assert(exist(fn,'file') == 2, 'P1 output for frame %d not found.', fr);
S = load(fn,'bodyMask');
[img, info] = loadFilopodiaImage(MD, iChan, fr);

tic; [filo, dbg] = detectFilopodiaMorph(img, S.bodyMask, p); tEl = toc;

figure('Color','w'); ax = axes;
lo = prctile(img(:),1); hi = prctile(img(:),99.7);
imshow(img, [lo hi], 'Parent', ax); hold(ax,'on');
B = bwboundaries(S.bodyMask);
for b = 1:numel(B), plot(ax, B{b}(:,2), B{b}(:,1), 'c-', 'LineWidth', 1); end
if ~isempty(dbg.seeds), plot(ax, dbg.seeds(:,1), dbg.seeds(:,2), '+', 'Color', [0.6 0.6 0.6], 'MarkerSize', 5); end
cm = lines(7);
for k = 1:numel(filo)
    c = cm(mod(k-1,7)+1,:);
    plot(ax, filo(k).path(:,1), filo(k).path(:,2), '-', 'Color', c, 'LineWidth', 1.5);
    plot(ax, filo(k).tipPos(1), filo(k).tipPos(2), '.', 'Color', c, 'MarkerSize', 14);
    plot(ax, filo(k).basePos(1), filo(k).basePos(2), 'o', 'Color', c, 'MarkerSize', 4);
end
hold(ax,'off');
nB = nnz(strcmp({filo.seedType},'bump'));
title(ax, sprintf('frame %d: %d filopodia (%d from bumps, %d from edge scan), %d seeds, %.1f s', ...
    fr, numel(filo), nB, numel(filo)-nB, size(dbg.seeds,1), tEl), 'Interpreter','none');
fprintf('thrHi = %.2f, thrLo = %.2f (null n = %d); bleed-through corrected = %d (alpha %.3f)\n', ...
    dbg.thrHi, dbg.thrLo, dbg.nullN, info.corrected, info.alpha);
if ~isempty(filo)
    fprintf('length (px): median %.1f, max %.1f; score median %.2f\n', median([filo.L]), max([filo.L]), median([filo.score]));
end
end
