classdef TFM3DProcess < ImageAnalysisProcess
    % Common parent of the TFM3D steps: one result file per movie.
    methods (Access = public)
        function obj = TFM3DProcess(varargin)
            if nargin == 0
                super_args = {};
            else
                super_args = varargin;
            end
            obj = obj@ImageAnalysisProcess(super_args{:});
            obj.is3Dcompatible_ = true;
        end
        function status = checkChannelOutput(obj,varargin)
            f = obj.outFilePaths_;
            status = ~isempty(f) && ~isempty(f{1}) && exist(f{1},'file')==2;
        end
        function h = resultDisplay(obj)
            % "Result" button of the package GUI: maps in 2D plus arrows. The full 3D
            % view is step 6.
            h = tfm3dShowResult(obj);
        end
        function v = loadOutput(obj,names,varargin)
            % shared by loadChannelOutput of the subclasses
            out = names{1};
            for i=1:numel(varargin)-1
                if ischar(varargin{i}) && strcmpi(varargin{i},'output'), out = varargin{i+1}; end
            end
            if iscell(out), out = out{1}; end
            assert(any(strcmp(out,names)),'Unknown output %s',out);
            s = load(obj.outFilePaths_{1},out); v = s.(out);
            if ~isempty(varargin) && isnumeric(varargin{1}) && any(strcmp(out,{'displField','forceField','summary'}))
                v = v(varargin{1});
            end
        end
    end
end
