function varargout = nlpsol_n_in(varargin)
    %NLPSOL_N_IN Number of NLP solver inputs.
    %
    %  int = NLPSOL_N_IN()
    %
    %
    %::
    %
    %  >> fprintf('%d %d\\n', nlpsol_n_in(), numel(cellstr(nlpsol_in())))
    %  8 8
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1t2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L343
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L343-L345
    %
    %
  [varargout{1:nargout}] = casadiMEX(895, varargin{:});
end
