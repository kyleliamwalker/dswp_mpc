function varargout = dyn_n_in(varargin)
    %DYN_N_IN Get the number of inputs of a DAE function.
    %
    %  int = DYN_N_IN()
    %
    %
    %::
    %
    %  >> dyn_n_in()
    %  5
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_25t
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L248
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L248-L250
    %
    %
  [varargout{1:nargout}] = casadiMEX(875, varargin{:});
end
