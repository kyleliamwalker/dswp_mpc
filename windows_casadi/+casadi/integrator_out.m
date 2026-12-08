function varargout = integrator_out(varargin)
    %INTEGRATOR_OUT Get the name of an integrator output by index.
    %
    %  {char} = INTEGRATOR_OUT()
    %  char = INTEGRATOR_OUT(int ind)
    %
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. integrator_n_out() -1; any other value gives an empty string
    %
    %::
    %
    %  >> integrator_out(0), integrator_out(6), isempty(integrator_out(7))
    %  xf
    %  adj_u
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7e
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L210
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L210-L222
    %
    %
    %.......
    %
    %::
    %
    %  INTEGRATOR_OUT()
    %
    %
    %
    %Get the output scheme of integrators.
    %
    %Returns the names of the 7 outputs of a Function created by integrator, in
    %order: xf, zf, qf, adj_x0, adj_z0, adj_p, adj_u.
    %
    %::
    %
    %  >> integrator_out()
    %  xf
    %  zf
    %  qf
    %  adj_x0
    %  adj_z0
    %  adj_p
    %  adj_u
    %  
    %
    %See also: integrator_in, integrator_n_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7c
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L190
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L190-L194
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  INTEGRATOR_OUT(int ind)
    %
    %
    %
    %Get the name of an integrator output by index.
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. integrator_n_out() -1; any other value gives an empty string
    %
    %::
    %
    %  >> integrator_out(0), integrator_out(6), isempty(integrator_out(7))
    %  xf
    %  adj_u
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7e
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L210
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L210-L222
    %
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(870, varargin{:});
end
