function varargout = load_expm(varargin)
    %LOAD_EXPM Explicitly load a plugin dynamically.
    %
    %  LOAD_EXPM(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/expm.hpp#L36
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/expm.cpp#L36-L38 
    %
  [varargout{1:nargout}] = casadiMEX(969, varargin{:});
end
