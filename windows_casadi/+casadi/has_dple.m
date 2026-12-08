function varargout = has_dple(varargin)
    %HAS_DPLE Check if a particular plugin is available.
    %
    %  bool = HAS_DPLE(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dple.hpp#L31
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dple.cpp#L31-L33 
    %
  [varargout{1:nargout}] = casadiMEX(962, varargin{:});
end
