function varargout = doc_dple(varargin)
    %DOC_DPLE Get the documentation string for a plugin.
    %
    %  char = DOC_DPLE(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dple.hpp#L39
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dple.cpp#L39-L41 
    %
  [varargout{1:nargout}] = casadiMEX(964, varargin{:});
end
