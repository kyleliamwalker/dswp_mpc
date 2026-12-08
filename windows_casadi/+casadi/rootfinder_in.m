function varargout = rootfinder_in(varargin)
    %ROOTFINDER_IN Get the name of a rootfinder input by index.
    %
    %  {char} = ROOTFINDER_IN()
    %  char = ROOTFINDER_IN(int ind)
    %
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. rootfinder_n_in() -1; any other value gives an empty string
    %
    %::
    %
    %  >> rootfinder_in(0), rootfinder_in(1), isempty(rootfinder_in(2))
    %  x0
    %  p
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1u0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.hpp#L47
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.cpp#L47-L54
    %
    %
    %.......
    %
    %::
    %
    %  ROOTFINDER_IN()
    %
    %
    %
    %Get the rootfinder input scheme.
    %
    %Returns the names of the 2 inputs of a Function created by rootfinder from a
    %dictionary, in order: x0, p. A Function created from a general Function
    %keeps that Function's input names, with "0" appended to the unknown.
    %
    %::
    %
    %  >> rootfinder_in()
    %  x0
    %  p
    %  
    %
    %See also: rootfinder_out, rootfinder_n_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ty
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.hpp#L35
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.cpp#L35-L39
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  ROOTFINDER_IN(int ind)
    %
    %
    %
    %Get the name of a rootfinder input by index.
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. rootfinder_n_in() -1; any other value gives an empty string
    %
    %::
    %
    %  >> rootfinder_in(0), rootfinder_in(1), isempty(rootfinder_in(2))
    %  x0
    %  p
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1u0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.hpp#L47
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.cpp#L47-L54
    %
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(929, varargin{:});
end
