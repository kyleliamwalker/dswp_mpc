function varargout = doc_integrator(varargin)
    %DOC_INTEGRATOR Get the documentation string of an integrator plugin.
    %
    %  char = DOC_INTEGRATOR(char name)
    %
    %
    %The text includes the plugin-specific option table.
    %
    %::
    %
    %  >> contains(doc_integrator('rk'), 'Runge-Kutta')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ok
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L130
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L130-L132
    %
    %
  [varargout{1:nargout}] = casadiMEX(868, varargin{:});
end
