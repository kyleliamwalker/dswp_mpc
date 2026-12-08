function varargout = hash_sparsity(varargin)
    %HASH_SPARSITY 
    %
    %  std::size_t = HASH_SPARSITY(int nrow, int ncol, casadi_int const * colind, casadi_int const * row)
    %  std::size_t = HASH_SPARSITY(int nrow, int ncol, [int] colind, [int] row)
    %
    %
    %.......
    %
    %::
    %
    %  HASH_SPARSITY(int nrow, int ncol, casadi_int const * colind, casadi_int const * row)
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
    %  HASH_SPARSITY(int nrow, int ncol, [int] colind, [int] row)
    %
    %
    %
    %Hash a sparsity pattern.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ds
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1025
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1025-L1028
    %
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(196, varargin{:});
end
