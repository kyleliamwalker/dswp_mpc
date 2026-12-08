function varargout = load_interpolant(varargin)
    %LOAD_INTERPOLANT Explicitly load a plugin dynamically.
    %
    %  LOAD_INTERPOLANT(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/interpolant.hpp#L38
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/interpolant.cpp#L38-L40
    %
    %
  [varargout{1:nargout}] = casadiMEX(973, varargin{:});
end
