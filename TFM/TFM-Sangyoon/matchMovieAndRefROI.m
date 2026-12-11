function [mdNew, info] = matchMovieAndRefROI(input, varargin)
%matchMovieAndRefROI crops TFMprep movies and their reference bead images
%to the field of view they share, for the case where the camera ROI used
%for the reference (after trypsin) differed from the ROI used for the movie.
%
% The bead image of the reference is located inside the movie bead frame by
% normalized cross-correlation (normxcorr2). Both are then cropped to the
% overlapping region (integer pixels). Remaining subpixel drift is corrected
% later by Step 1 (Efficient Subpixel Registration) as usual.
%
% Originals are not modified. For each MovieData, a new folder
%   <seriesDir>/ROImatched/
%       ch01, ch02, ...      cropped frames (frame_####.tif, same class)
%       reference/           cropped reference bead image
%       movieData.mat        new MovieData (metadata copied from original)
%       ROImatchInfo.mat     offsets, crop ranges, correlation peak
%       ROImatchQC.png       overlay of ref (magenta) and movie (green)
% is created, plus a new MovieList next to the original one
% (<MovieList folder>_ROImatched/movieList.mat).
%
% usage:
%   matchMovieAndRefROI('/path/to/MovieList/movieList.mat')   % TFMprep output
%   matchMovieAndRefROI(MD, 'refPath', '/path/to/ref.tif')    % single movie
%   matchMovieAndRefROI(ML, 'refPath', {ref1, ref2, ...})      % Bio-Formats movies
%   matchMovieAndRefROI(ML, 'beadChan', 2, 'movieFrame', 1)
%
% input:
%   input       MovieList / MovieData object, or path to movieList.mat or
%               movieData.mat
% parameters:
%   beadChan    bead channel index in the movie (default 2, same as TFMprep)
%   refPath     reference image path (char), or a cell array with one path per
%               MovieData (same order as the MovieList). If empty,
%               <seriesDir>/reference/*.tif written by TFMprep is used.
%   movieFrame  movie frame used for matching (default 1)
%   minOverlap  minimum overlap fraction (of the smaller image) allowed for
%               the match (default 0.5)
%   minPeak     warn if the correlation peak is lower than this (default 0.3)
%   outName     name of the output subfolder (default 'ROImatched')
%   useParfor   write frames with parfor if a pool is open (default true)
%
% output:
%   mdNew       array of new MovieData
%   info        struct array with dy, dx (ref row r = movie row r+dy),
%               movie/ref crop ranges, correlation peak, file paths
%
% Sangyoon Han, Dec 2026

%% ---------- input ----------
ip = inputParser;
ip.addRequired('input');
ip.addParameter('beadChan', 2, @(x) isnumeric(x) && isscalar(x) && x>=1);
ip.addParameter('refPath', '', @(x) ischar(x) || isstring(x) || iscellstr(x));
ip.addParameter('movieFrame', 1, @(x) isnumeric(x) && isscalar(x) && x>=1);
ip.addParameter('minOverlap', 0.5, @(x) isnumeric(x) && isscalar(x) && x>0 && x<=1);
ip.addParameter('minPeak', 0.3, @(x) isnumeric(x) && isscalar(x));
ip.addParameter('outName', 'ROImatched', @(x) ischar(x) || isstring(x));
ip.addParameter('useParfor', true, @islogical);
ip.parse(input, varargin{:});
p = ip.Results;
if isstring(p.refPath), p.refPath = cellstr(p.refPath); end
if ischar(p.refPath) && ~isempty(p.refPath), p.refPath = {p.refPath}; end
p.outName = char(p.outName);

ML = [];
if ischar(input) || isstring(input)
    w = whos('-file', char(input));
    vars = {w.name};
    if ismember('ML', vars),     ML = MovieList.load(char(input), false);
    elseif ismember('MD', vars), MDs = MovieData.load(char(input), false);
    else, error('matchMovieAndRefROI:input','%s is neither movieList.mat nor movieData.mat', input);
    end
elseif isa(input,'MovieList')
    ML = input;
elseif isa(input,'MovieData')
    MDs = input;
else
    error('matchMovieAndRefROI:input','input must be a MovieList, MovieData or a path to one.');
end
if ~isempty(ML)
    MDs = ML.getMovies();
    MDs = [MDs{:}];
end
nMD = numel(MDs);
assert(isempty(p.refPath) || numel(p.refPath)==nMD, ...
    'refPath must have one path per MovieData (%d given, %d movies).', numel(p.refPath), nMD);

% workers for frame writing (0 = run serially)
nWorkers = 0;
if p.useParfor
    pool = gcp('nocreate');
    if ~isempty(pool), nWorkers = pool.NumWorkers; end
end

mdNew = MovieData.empty;
info = struct('mdPath',{},'refPath',{},'dy',{},'dx',{},'movieRows',{},'movieCols',{}, ...
    'refRows',{},'refCols',{},'peak',{},'newMDPath',{},'newRefPath',{});

%% ---------- per movie ----------
for k = 1:nMD
    MD = MDs(k);
    seriesDir = MD.movieDataPath_;
    fprintf('\n[ROImatch] (%d/%d) %s\n', k, nMD, seriesDir);

    % reference path
    if ~isempty(p.refPath)
        refPath = p.refPath{k};
    else
        refList = dir(fullfile(seriesDir,'reference','*.tif'));
        assert(~isempty(refList), ['No reference tif in %s. ' ...
            'Give the ref with ''refPath'' (e.g. for Bio-Formats movies).'], fullfile(seriesDir,'reference'));
        if numel(refList) > 1
            warning('matchMovieAndRefROI:multiRef','Multiple refs in %s. Using %s', ...
                fullfile(seriesDir,'reference'), refList(1).name);
        end
        refPath = fullfile(refList(1).folder, refList(1).name);
    end
    refRaw = imread(refPath);
    assert(p.beadChan <= numel(MD.channels_), 'beadChan=%d exceeds channel count (%d).', ...
        p.beadChan, numel(MD.channels_));
    movBead = double(MD.channels_(p.beadChan).loadImage(p.movieFrame));

    [Hm, Wm] = size(movBead);
    [Hr, Wr] = size(refRaw);
    fprintf('[ROImatch] movie %d x %d | ref %d x %d\n', Hm, Wm, Hr, Wr);

    % ---- locate ref in movie ----
    [dy, dx, peak] = locateRefInMovie(double(refRaw), movBead, p.minOverlap);
    fprintf('[ROImatch] offset dy=%d, dx=%d (ref row r = movie row r+dy), peak=%.3f\n', dy, dx, peak);
    if peak < p.minPeak
        warning('matchMovieAndRefROI:lowPeak', ...
            'Low correlation peak (%.3f) for %s. Check ROImatchQC.png before analysis.', peak, seriesDir);
    end

    % ---- overlap ----
    mR = max(1, 1+dy) : min(Hm, Hr+dy);
    mC = max(1, 1+dx) : min(Wm, Wr+dx);
    rR = mR - dy;
    rC = mC - dx;
    assert(~isempty(mR) && ~isempty(mC), 'No overlap between movie and ref for %s', seriesDir);
    fprintf('[ROImatch] common FOV: %d x %d (movie rows %d-%d, cols %d-%d)\n', ...
        numel(mR), numel(mC), mR(1), mR(end), mC(1), mC(end));

    % ---- output folders ----
    outDir = fullfile(seriesDir, p.outName);
    if ~exist(outDir,'dir'), mkdir(outDir); end
    refOutDir = fullfile(outDir, 'reference');
    if ~exist(refOutDir,'dir'), mkdir(refOutDir); end

    % cropped reference
    [~, refName, refExt] = fileparts(refPath);
    newRefPath = fullfile(refOutDir, [refName '_' p.outName refExt]);
    imwrite(refRaw(rR, rC), newRefPath);

    % cropped movie channels, written as TIFF series (chNN/frame_####.tif).
    % Frames are read through the MovieData reader, so this works for both
    % TIFF-series and Bio-Formats (e.g. .ome.tif, .nd2) movies.
    nChan = numel(MD.channels_);
    nT = MD.nFrames_;
    newChannels = Channel.empty(0, nChan);
    for c = 1:nChan
        newChDir = fullfile(outDir, sprintf('ch%02d', c));
        if exist(newChDir,'dir'), rmdir(newChDir,'s'); end
        mkdir(newChDir);
        % Bio-Formats readers (Java) cannot be sent to parfor workers, so
        % read serially and only parallelize the writing.
        stack = cell(nT,1);
        for t = 1:nT
            I = MD.channels_(c).loadImage(t);
            if isfloat(I), I = uint16(I); end   % imwrite clips floats to [0,1]
            stack{t} = I(mR, mC);
        end
        parfor (t = 1:nT, nWorkers)
            imwrite(stack{t}, fullfile(newChDir, sprintf('frame_%04d.tif', t)));
        end
        clear stack
        newChannels(c) = Channel(newChDir);
        copyProps(MD.channels_(c), newChannels(c), ...
            {'name_','emissionWavelength_','excitationWavelength_','exposureTime_', ...
             'imageType_','fluorophore_'});
    end

    % ---- new MovieData ----
    mdK = MovieData(newChannels, outDir, 'movieDataPath_', outDir, ...
        'movieDataFileName_', 'movieData.mat');
    copyProps(MD, mdK, {'pixelSize_','timeInterval_','numAperture_','camBitdepth_'});
    try
        mdK.notes_ = sprintf('ROI-matched from %s (dy=%d, dx=%d). Use ref: %s', ...
            seriesDir, dy, dx, newRefPath);
    catch
    end
    mdK.sanityCheck();
    mdK.save();

    % ---- info + QC ----
    infoK = struct('mdPath', fullfile(seriesDir, MD.movieDataFileName_), 'refPath', refPath, ...
        'dy', dy, 'dx', dx, 'movieRows', [mR(1) mR(end)], 'movieCols', [mC(1) mC(end)], ...
        'refRows', [rR(1) rR(end)], 'refCols', [rC(1) rC(end)], 'peak', peak, ...
        'newMDPath', fullfile(outDir,'movieData.mat'), 'newRefPath', newRefPath);
    ROImatchInfo = infoK; %#ok<NASGU>
    save(fullfile(outDir,'ROImatchInfo.mat'), 'ROImatchInfo');
    saveQC(double(refRaw(rR, rC)), movBead(mR, mC), fullfile(outDir,'ROImatchQC.png'), dy, dx, peak);

    fprintf('[ROImatch] saved %s\n[ROImatch] reference for Step 1: %s\n', infoK.newMDPath, newRefPath);
    mdNew(end+1) = mdK; %#ok<AGROW>
    info(end+1)  = infoK; %#ok<AGROW>
end

%% ---------- new MovieList ----------
if ~isempty(ML) && ~isempty(mdNew)
    mlDir = [ML.movieListPath_ '_' p.outName];
    if ~exist(mlDir,'dir'), mkdir(mlDir); end
    MLnew = MovieList(mdNew, mlDir);
    MLnew.setFilename('movieList.mat');
    MLnew.sanityCheck();
    MLnew.save();
    fprintf('\n[ROImatch] saved MovieList: %s\n', fullfile(mlDir,'movieList.mat'));
end

% summary table
if ~isempty(info)
    T = struct2table(rmfield(info, {'mdPath','refPath','movieRows','movieCols', ...
        'refRows','refCols','newRefPath'}), 'AsArray', true);
    disp(T);
end
end

%% =====================================================================
function [dy, dx, peak] = locateRefInMovie(ref, mov, minOverlap)
% Finds integer offset (dy,dx) so that ref(r,c) corresponds to mov(r+dy,c+dx).
% A centered template from ref (no bigger than the movie) is matched with
% normxcorr2, and peaks with small overlap are excluded (edge artifacts of
% normxcorr2 with partial overlap).
[Hm, Wm] = size(mov);
[Hr, Wr] = size(ref);
Ht = min(Hr, Hm);  Wt = min(Wr, Wm);
ty = floor((Hr - Ht)/2);  tx = floor((Wr - Wt)/2);   % template offset in ref
T  = ref(ty+(1:Ht), tx+(1:Wt));

C = normxcorr2(T, mov);          % size (Hm+Ht-1) x (Wm+Wt-1)

% overlap fraction of the template for each lag (separable)
iR = (1:Hm+Ht-1)';  iC = 1:Wm+Wt-1;
ovR = (min(iR, Hm) - max(iR-Ht+1, 1) + 1) / Ht;
ovC = (min(iC, Wm) - max(iC-Wt+1, 1) + 1) / Wt;
C(ovR*ovC < minOverlap) = -Inf;

[peak, idx] = max(C(:));
[py, px] = ind2sub(size(C), idx);
% template top-left in movie = (py-Ht+1, px-Wt+1); ref row r = template row r-ty
dy = py - Ht - ty;
dx = px - Wt - tx;
end

%% =====================================================================
function copyProps(src, dst, props)
% copies non-empty properties that exist in both objects
for i = 1:numel(props)
    pr = props{i};
    try
        if isprop(src, pr) && isprop(dst, pr) && ~isempty(src.(pr))
            dst.(pr) = src.(pr);
        end
    catch
    end
end
end

%% =====================================================================
function saveQC(refC, movC, qcPath, dy, dx, peak)
n = @(I) normalizeImg(I);
rgb = cat(3, n(refC), n(movC), n(refC));   % ref magenta, movie green, overlap white
h = figure('Visible','off');
imshow(rgb, 'Border','tight');
title(sprintf('ref (magenta) vs movie (green) | dy=%d, dx=%d, peak=%.3f', dy, dx, peak), ...
    'Interpreter','none');
try
    exportgraphics(h, qcPath, 'Resolution', 150);
catch
    print(h, qcPath, '-dpng', '-r150');
end
close(h);
end

function J = normalizeImg(I)
% 1-99.5 percentile contrast stretch without Statistics Toolbox
v = sort(I(:));
lo = v(max(1, round(0.01*numel(v))));
hi = v(max(1, round(0.995*numel(v))));
J = mat2gray(I, [lo max(hi, lo+eps)]);
end
