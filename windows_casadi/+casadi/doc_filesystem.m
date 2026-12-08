function varargout = doc_filesystem(varargin)
    %DOC_FILESYSTEM Get the documentation string for a plugin.
    %
    %  char = DOC_FILESYSTEM(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/filesystem.hpp#L100
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/filesystem.cpp#L100-L102
    %
    %
  [varargout{1:nargout}] = casadiMEX(1249, varargin{:});
end
