function varargout = load_integrator(varargin)
    %LOAD_INTEGRATOR Explicitly load an integrator plugin.
    %
    %  LOAD_INTEGRATOR(char name)
    %
    %
    %Normally plugins are loaded on first use; this raises an error when the
    %plugin cannot be found.
    %
    %::
    %
    %  >> try, load_integrator('no_such_plugin'); catch e, msg = e.message; end
    %  >> contains(msg, 'no_such_plugin')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2oj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L126
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L126-L128
    %
    %
  [varargout{1:nargout}] = casadiMEX(867, varargin{:});
end
