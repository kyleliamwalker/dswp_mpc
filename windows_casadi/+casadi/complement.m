function varargout = complement(varargin)
    %COMPLEMENT Returns the list of all i in [0, size[ not found in supplied list.
    %
    %  [int] = COMPLEMENT([int] v, int size)
    %
    %
    %The supplied vector may contain duplicates and may be non-monotonous The
    %supplied vector will be checked for bounds The result vector is guaranteed
    %to be monotonously increasing
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1lf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_misc.hpp#L148
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_misc.cpp#L148-L164
    %
    %
  [varargout{1:nargout}] = casadiMEX(38, varargin{:});
end
