function varargout = integrator_n_in(varargin)
    %INTEGRATOR_N_IN Get the number of integrator inputs.
    %
    %  int = INTEGRATOR_N_IN()
    %
    %
    %::
    %
    %  >> integrator_n_in()
    %  7
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7f
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L224
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L224-L226
    %
    %
  [varargout{1:nargout}] = casadiMEX(871, varargin{:});
end
