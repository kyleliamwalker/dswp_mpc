function varargout = has_expm(varargin)
    %HAS_EXPM Check if a particular plugin is available.
    %
    %  bool = HAS_EXPM(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/expm.hpp#L32
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/expm.cpp#L32-L34 
    %
  [varargout{1:nargout}] = casadiMEX(968, varargin{:});
end
