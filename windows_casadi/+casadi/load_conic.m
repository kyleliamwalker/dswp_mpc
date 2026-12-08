function varargout = load_conic(varargin)
    %LOAD_CONIC Explicitly load a QP solver plugin.
    %
    %  LOAD_CONIC(char name)
    %
    %
    %Normally plugins are loaded on first use; this raises an error when the
    %plugin cannot be found.
    %
    %::
    %
    %  >> try, load_conic('no_such_plugin'); catch e, msg = e.message; end
    %  >> contains(msg, 'no_such_plugin')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2oe
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L36
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L36-L38 
    %
  [varargout{1:nargout}] = casadiMEX(889, varargin{:});
end
