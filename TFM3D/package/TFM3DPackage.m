classdef TFM3DPackage < Package
    % Main class of the TFM3D package: 2.5D traction force microscopy.
    % Flat gel, 3D bead stacks, 3 components of displacement and traction.
    %
    % Same framework as TFMPackage (MovieData / Process / Package of "common"):
    %   1 StageDriftCorrection3DProcess        3D rigid registration
    %   2 DisplacementFieldCalculation3DProcess 3D bead tracking
    %   3 DisplacementFieldCorrection3DProcess  outliers, re-tracking [optional]
    %   4 ForceFieldCalculation3DProcess        FTTC or FastBEM, 3 components
    %   5 StrainEnergyCalculation3DProcess      forces and energy [optional]
    %   6 Viewer3DProcess                       HTML 3D viewer, ParaView [optional]
    % All numerical work is done by the functions in TFM3D/core.
    methods
        function obj = TFM3DPackage(owner,varargin)
            if nargin == 0
                super_args = {};
            else
                ip = inputParser;
                ip.addRequired('owner',@(x) isa(x,'MovieObject'));
                ip.addOptional('outputDir',owner.outputDirectory_,@ischar);
                ip.parse(owner,varargin{:});
                super_args{1} = owner;
                super_args{2} = [ip.Results.outputDir filesep 'TFM3DPackage'];
            end
            obj = obj@Package(super_args{:});
        end
        function [status, processExceptions] = sanityCheck(obj,varargin)
            MD = obj.owner_;
            if isempty(MD.pixelSize_) || isempty(MD.pixelSizeZ_)
                error('TFM3D needs the pixel size and the z step (pixelSizeZ_), both in nm. Please edit the movie.');
            end
            if isempty(MD.zSize_) || MD.zSize_ < 5
                error(['TFM3D needs z-stacks (one multi-page TIFF per time point). ' ...
                    'Note: a folder with a single TIFF is read by MovieData as a 2D time series.']);
            end
            [status, processExceptions] = sanityCheck@Package(obj,varargin{:});
        end
    end
    methods (Static)
        function name = getName()
            name = 'Traction Force Microscopy 3D';
        end
        function m = getDependencyMatrix(i,j)
            %    1 2 3 4 5 6
            m = [0 0 0 0 0 0;   % 1 registration
                 1 0 0 0 0 0;   % 2 tracking
                 0 1 0 0 0 0;   % 3 correction [optional]
                 0 1 2 0 0 0;   % 4 force
                 0 0 0 1 0 0;   % 5 energy
                 0 0 0 1 0 0];  % 6 viewer
            if nargin<2, j=1:size(m,2); end
            if nargin<1, i=1:size(m,1); end
            m=m(i,j);
        end
        function varargout = GUI(varargin)
            if nargin>0 && isa(varargin{1},'MovieList')
                varargout{1} = packageGUI('TFM3DPackage',[varargin{1}.getMovies{:}],varargin{2:end},'ML',varargin{1});
            else
                varargout{1} = packageGUI('TFM3DPackage',varargin{:});
            end
        end
        function procConstr = getDefaultProcessConstructors(index)
            c = {@StageDriftCorrection3DProcess,@DisplacementFieldCalculation3DProcess, ...
                @DisplacementFieldCorrection3DProcess,@ForceFieldCalculation3DProcess, ...
                @StrainEnergyCalculation3DProcess,@Viewer3DProcess};
            if nargin==0, index=1:numel(c); end
            procConstr=c(index);
        end
        function classes = getProcessClassNames(index)
            c = {'StageDriftCorrection3DProcess','DisplacementFieldCalculation3DProcess', ...
                'DisplacementFieldCorrection3DProcess','ForceFieldCalculation3DProcess', ...
                'StrainEnergyCalculation3DProcess','Viewer3DProcess'};
            if nargin==0, index=1:numel(c); end
            classes=c(index);
        end
    end
end
