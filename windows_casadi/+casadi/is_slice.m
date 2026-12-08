function varargout = is_slice(varargin)
    %IS_SLICE Check if an index vector can be represented more efficiently as a slice.
    %
    %  bool = IS_SLICE([int] v, bool ind1)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/slice.hpp#L170
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/slice.cpp#L170-L200
    %
    %
  [varargout{1:nargout}] = casadiMEX(220, varargin{:});
end
