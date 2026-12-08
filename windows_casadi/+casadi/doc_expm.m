function varargout = doc_expm(varargin)
    %DOC_EXPM Get the documentation string for a plugin.
    %
    %  char = DOC_EXPM(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/expm.hpp#L40
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/expm.cpp#L40-L42 
    %
  [varargout{1:nargout}] = casadiMEX(970, varargin{:});
end
