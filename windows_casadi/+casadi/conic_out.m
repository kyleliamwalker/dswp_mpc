function varargout = conic_out(varargin)
    %CONIC_OUT Get the name of a QP solver output by index.
    %
    %  {char} = CONIC_OUT()
    %  char = CONIC_OUT(int ind)
    %
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. conic_n_out() -1; any other value gives an empty string
    %
    %::
    %
    %  >> conic_out(1), isempty(conic_out(4))
    %  cost
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1eh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L91
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L91-L100 
    %
    %.......
    %
    %::
    %
    %  CONIC_OUT()
    %
    %
    %
    %Get the output scheme of QP solvers.
    %
    %Returns the names of the 4 outputs of a Function created by conic, in order:
    %x, cost, lam_a, lam_x.
    %
    %::
    %
    %  >> conic_out()
    %  x
    %  cost
    %  lam_a
    %  lam_x
    %  
    %
    %See also: conic_in, conic_n_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ef
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L66
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L66-L70 
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  CONIC_OUT(int ind)
    %
    %
    %
    %Get the name of a QP solver output by index.
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. conic_n_out() -1; any other value gives an empty string
    %
    %::
    %
    %  >> conic_out(1), isempty(conic_out(4))
    %  cost
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1eh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L91
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L91-L100 
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(882, varargin{:});
end
