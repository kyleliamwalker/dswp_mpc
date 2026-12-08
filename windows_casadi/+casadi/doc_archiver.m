function varargout = doc_archiver(varargin)
    %DOC_ARCHIVER Get the documentation string for a plugin.
    %
    %  char = DOC_ARCHIVER(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/archiver.hpp#L46
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/archiver.cpp#L46-L48
    %
    %
  [varargout{1:nargout}] = casadiMEX(1246, varargin{:});
end
