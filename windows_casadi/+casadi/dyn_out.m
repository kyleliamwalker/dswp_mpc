function varargout = dyn_out(varargin)
    %DYN_OUT Get the name of a DAE function output by index.
    %
    %  {char} = DYN_OUT()
    %  char = DYN_OUT(int ind)
    %
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. dyn_n_out() -1; any other value gives an empty string
    %
    %::
    %
    %  >> dyn_out(0), isempty(dyn_out(4))
    %  ode
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_25s
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L244
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L244-L246
    %
    %
    %.......
    %
    %::
    %
    %  DYN_OUT()
    %
    %
    %
    %Get the output scheme of a DAE function.
    %
    %Returns the names of the 4 outputs of a DAE Function as expected by
    %integrator, in order: ode, alg, quad, zero.
    %
    %::
    %
    %  >> dyn_out()
    %  ode
    %  alg
    %  quad
    %  zero
    %  >> x = SX.sym('x'); t = SX.sym('t'); e = SX(0, 1);
    %  >> dae = Function('dae', {t, x, e, e, e}, {-x, e, x, e}, dyn_in(), dyn_out());
    %  >> F = integrator('F', 'rk', dae); r = F('x0', 1); r.xf
    %  0.3679
    %  
    %
    %See also: dyn_in, integrator
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_25q
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L236
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L236-L238
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DYN_OUT(int ind)
    %
    %
    %
    %Get the name of a DAE function output by index.
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. dyn_n_out() -1; any other value gives an empty string
    %
    %::
    %
    %  >> dyn_out(0), isempty(dyn_out(4))
    %  ode
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_25s
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L244
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L244-L246
    %
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(874, varargin{:});
end
