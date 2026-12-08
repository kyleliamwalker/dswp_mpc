function varargout = doc_interpolant(varargin)
    %DOC_INTERPOLANT Get the documentation string for a plugin.
    %
    %  char = DOC_INTERPOLANT(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/interpolant.hpp#L42
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/interpolant.cpp#L42-L44
    %
    %
  [varargout{1:nargout}] = casadiMEX(974, varargin{:});
end
