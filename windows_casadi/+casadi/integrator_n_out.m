function varargout = integrator_n_out(varargin)
    %INTEGRATOR_N_OUT Get the number of integrator outputs.
    %
    %  int = INTEGRATOR_N_OUT()
    %
    %
    %::
    %
    %  >> integrator_n_out()
    %  7
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7g
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L228
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L228-L230
    %
    %
  [varargout{1:nargout}] = casadiMEX(872, varargin{:});
end
