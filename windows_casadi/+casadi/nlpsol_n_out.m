function varargout = nlpsol_n_out(varargin)
    %NLPSOL_N_OUT Number of NLP solver outputs.
    %
    %  int = NLPSOL_N_OUT()
    %
    %
    %::
    %
    %  >> fprintf('%d %d\\n', nlpsol_n_out(), numel(cellstr(nlpsol_out())))
    %  6 6
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1t3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L347
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L347-L349
    %
    %
  [varargout{1:nargout}] = casadiMEX(896, varargin{:});
end
