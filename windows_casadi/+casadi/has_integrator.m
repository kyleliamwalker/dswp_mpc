function varargout = has_integrator(varargin)
    %HAS_INTEGRATOR Check if an integrator plugin is available.
    %
    %  bool = HAS_INTEGRATOR(char name)
    %
    %
    %Tries to load the plugin ``name`` if it is not loaded yet; false when it is
    %not found.
    %
    %::
    %
    %  >> has_integrator('rk'), has_integrator('no_such_plugin')
    %  1
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2oi
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L122
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L122-L124
    %
    %
  [varargout{1:nargout}] = casadiMEX(866, varargin{:});
end
