function varargout = integrator_in(varargin)
    %INTEGRATOR_IN Get the name of an integrator input by index.
    %
    %  {char} = INTEGRATOR_IN()
    %  char = INTEGRATOR_IN(int ind)
    %
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. integrator_n_in() -1; any other value gives an empty string
    %
    %::
    %
    %  >> integrator_in(0), integrator_in(6), isempty(integrator_in(7))
    %  x0
    %  adj_qf
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7d
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L196
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L196-L208
    %
    %
    %.......
    %
    %::
    %
    %  INTEGRATOR_IN()
    %
    %
    %
    %Get the input scheme of integrators.
    %
    %Returns the names of the 7 inputs of a Function created by integrator, in
    %order: x0, z0, p, u, adj_xf, adj_zf, adj_qf.
    %
    %::
    %
    %  >> integrator_in()
    %  x0
    %  z0
    %  p
    %  u
    %  adj_xf
    %  adj_zf
    %  adj_qf
    %  
    %
    %See also: integrator_out, integrator_n_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7b
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L184
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L184-L188
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  INTEGRATOR_IN(int ind)
    %
    %
    %
    %Get the name of an integrator input by index.
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. integrator_n_in() -1; any other value gives an empty string
    %
    %::
    %
    %  >> integrator_in(0), integrator_in(6), isempty(integrator_in(7))
    %  x0
    %  adj_qf
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7d
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L196
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L196-L208
    %
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(869, varargin{:});
end
