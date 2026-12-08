function varargout = expm_n_out(varargin)
    %EXPM_N_OUT Get the number of expm solver outputs.
    %
    %  int = EXPM_N_OUT()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_rt
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/expm.hpp#L53
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/expm.cpp#L53-L55 
    %
  [varargout{1:nargout}] = casadiMEX(967, varargin{:});
end
