function varargout = load_nlpsol(varargin)
    %LOAD_NLPSOL Explicitly load an NLP solver plugin.
    %
    %  LOAD_NLPSOL(char name)
    %
    %
    %Normally plugins are loaded on first use; this raises an error when the
    %plugin cannot be found.
    %
    %::
    %
    %  >> try, load_nlpsol('no_such_plugin'); catch e, msg = e.message; end
    %  >> contains(msg, 'no_such_plugin')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L40
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L40-L42 
    %
  [varargout{1:nargout}] = casadiMEX(902, varargin{:});
end
