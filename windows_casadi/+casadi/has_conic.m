function varargout = has_conic(varargin)
    %HAS_CONIC Check if a QP solver plugin is available.
    %
    %  bool = HAS_CONIC(char name)
    %
    %
    %Tries to load the plugin ``name`` if it is not loaded yet; false when it is
    %not found.
    %
    %::
    %
    %  >> has_conic('qrqp'), has_conic('no_such_plugin')
    %  1
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2od
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L32
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L32-L34 
    %
  [varargout{1:nargout}] = casadiMEX(888, varargin{:});
end
