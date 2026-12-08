function varargout = conic_in(varargin)
    %CONIC_IN Get the name of a QP solver input by index.
    %
    %  {char} = CONIC_IN()
    %  char = CONIC_IN(int ind)
    %
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. conic_n_in() -1; any other value gives an empty string
    %
    %::
    %
    %  >> conic_in(0), conic_in(11), isempty(conic_in(12))
    %  h
    %  p
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1eg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L72
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L72-L89 
    %
    %.......
    %
    %::
    %
    %  CONIC_IN()
    %
    %
    %
    %Get the input scheme of QP solvers.
    %
    %Returns the names of the 12 inputs of a Function created by conic, in order:
    %h, g, a, lba, uba, lbx, ubx, x0, lam_x0, lam_a0, q, p. A Function created by
    %qpsol uses the nlpsol scheme instead.
    %
    %::
    %
    %  >> conic_in()
    %  h
    %  g
    %  a
    %  lba
    %  uba
    %  lbx
    %  ubx
    %  x0
    %  lam_x0
    %  lam_a0
    %  q
    %  p
    %  
    %
    %See also: conic_out, conic_n_in, nlpsol_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ee
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L60
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L60-L64 
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  CONIC_IN(int ind)
    %
    %
    %
    %Get the name of a QP solver input by index.
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. conic_n_in() -1; any other value gives an empty string
    %
    %::
    %
    %  >> conic_in(0), conic_in(11), isempty(conic_in(12))
    %  h
    %  p
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1eg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L72
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L72-L89 
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(881, varargin{:});
end
