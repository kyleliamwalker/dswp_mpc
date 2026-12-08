function varargout = dple_n_in(varargin)
    %DPLE_N_IN Get the number of QP solver inputs.
    %
    %  int = DPLE_N_IN()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ng
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dple.hpp#L131
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dple.cpp#L131-L133 
    %
  [varargout{1:nargout}] = casadiMEX(960, varargin{:});
end
