function varargout = load_linsol(varargin)
    %LOAD_LINSOL Explicitly load a linear solver plugin.
    %
    %  LOAD_LINSOL(char name)
    %
    %
    %Normally plugins are loaded on first use; this raises an error when the
    %plugin cannot be found.
    %
    %::
    %
    %  >> try, load_linsol('no_such_plugin'); catch e, msg = e.message; end
    %  >> contains(msg, 'no_such_plugin')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pn
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L236
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L236-L238
    %
    %
  [varargout{1:nargout}] = casadiMEX(955, varargin{:});
end
