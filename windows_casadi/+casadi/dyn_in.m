function varargout = dyn_in(varargin)
    %DYN_IN Get the name of a DAE function input by index.
    %
    %  {char} = DYN_IN()
    %  char = DYN_IN(int ind)
    %
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. dyn_n_in() -1; any other value gives an empty string
    %
    %::
    %
    %  >> dyn_in(1), isempty(dyn_in(5))
    %  x
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_25r
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L240
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L240-L242
    %
    %
    %.......
    %
    %::
    %
    %  DYN_IN()
    %
    %
    %
    %Get the input scheme of a DAE function.
    %
    %Returns the names of the 5 inputs of a DAE Function as expected by
    %integrator, in order: t, x, z, p, u. These are also the dictionary keys
    %accepted by integrator.
    %
    %::
    %
    %  >> dyn_in()
    %  t
    %  x
    %  z
    %  p
    %  u
    %  
    %
    %See also: dyn_out, integrator
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_25p
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L232
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L232-L234
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DYN_IN(int ind)
    %
    %
    %
    %Get the name of a DAE function input by index.
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. dyn_n_in() -1; any other value gives an empty string
    %
    %::
    %
    %  >> dyn_in(1), isempty(dyn_in(5))
    %  x
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_25r
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L240
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L240-L242
    %
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(873, varargin{:});
end
