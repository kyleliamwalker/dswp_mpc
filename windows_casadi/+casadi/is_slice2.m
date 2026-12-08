function varargout = is_slice2(varargin)
    %IS_SLICE2 Check if an index vector can be represented more efficiently as two nested
    %
    %  bool = IS_SLICE2([int] v)
    %
    %slices.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/slice.hpp#L202
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/slice.cpp#L202-L252
    %
    %
  [varargout{1:nargout}] = casadiMEX(221, varargin{:});
end
