function varargout = lookupvector(varargin)
    %LOOKUPVECTOR 
    %
    %  [int] = LOOKUPVECTOR([int] v)
    %  [int] = LOOKUPVECTOR([int] v, int size)
    %
    %
    %.......
    %
    %::
    %
    %  LOOKUPVECTOR([int] v)
    %
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  LOOKUPVECTOR([int] v, int size)
    %
    %
    %
    %Returns a vector for quickly looking up entries of supplied list.
    %
    %lookupvector[i]!=-1 <=> v contains i v[lookupvector[i]] == i <=> v contains
    %i
    %
    %Duplicates are treated by looking up last occurrence
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1lg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_misc.hpp#L166
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_misc.cpp#L166-L175
    %
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(39, varargin{:});
end
