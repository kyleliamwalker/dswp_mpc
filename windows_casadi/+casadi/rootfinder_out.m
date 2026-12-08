function varargout = rootfinder_out(varargin)
    %ROOTFINDER_OUT Get the name of a rootfinder output by index.
    %
    %  {char} = ROOTFINDER_OUT()
    %  char = ROOTFINDER_OUT(int ind)
    %
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. rootfinder_n_out() -1; any other value gives an empty string
    %
    %::
    %
    %  >> rootfinder_out(0), isempty(rootfinder_out(1))
    %  x
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1u1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.hpp#L56
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.cpp#L56-L62
    %
    %
    %.......
    %
    %::
    %
    %  ROOTFINDER_OUT()
    %
    %
    %
    %Get the rootfinder output scheme.
    %
    %Returns the name of the single output of a Function created by rootfinder
    %from a dictionary: x.
    %
    %::
    %
    %  >> rootfinder_out()
    %  x
    %  
    %
    %See also: rootfinder_in, rootfinder_n_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1tz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.hpp#L41
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.cpp#L41-L45
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  ROOTFINDER_OUT(int ind)
    %
    %
    %
    %Get the name of a rootfinder output by index.
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. rootfinder_n_out() -1; any other value gives an empty string
    %
    %::
    %
    %  >> rootfinder_out(0), isempty(rootfinder_out(1))
    %  x
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1u1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.hpp#L56
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.cpp#L56-L62
    %
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(930, varargin{:});
end
