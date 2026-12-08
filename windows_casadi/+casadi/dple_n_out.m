function varargout = dple_n_out(varargin)
    %DPLE_N_OUT Get the number of QP solver outputs.
    %
    %  int = DPLE_N_OUT()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1nh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dple.hpp#L135
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dple.cpp#L135-L137 
    %
  [varargout{1:nargout}] = casadiMEX(961, varargin{:});
end
