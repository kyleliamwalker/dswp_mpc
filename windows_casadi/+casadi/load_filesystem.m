function varargout = load_filesystem(varargin)
    %LOAD_FILESYSTEM Explicitly load a plugin dynamically.
    %
    %  LOAD_FILESYSTEM(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/filesystem.hpp#L96
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/filesystem.cpp#L96-L98
    %
    %
  [varargout{1:nargout}] = casadiMEX(1248, varargin{:});
end
