function varargout = nlpsol_default_in(varargin)
    %NLPSOL_DEFAULT_IN 
    %
    %  [double] = NLPSOL_DEFAULT_IN()
    %  double = NLPSOL_DEFAULT_IN(int ind)
    %
    %
    %.......
    %
    %::
    %
    %  NLPSOL_DEFAULT_IN()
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
    %  NLPSOL_DEFAULT_IN(int ind)
    %
    %
    %
    %Default value of an NLP solver input.
    %
    %The value used for an input that is not passed when calling an NLP solver
    %Function: -inf for lbx and lbg, +inf for ubx and ubg, 0 for x0, p, lam_x0
    %and lam_g0.
    %
    %
    %
    %Parameters:
    %    ind: Input index as in nlpsol_in; without argument, the list of all 8 defaults
    %
    %::
    %
    %  >> nlpsol_default_in()
    %  0 0 -Inf Inf -Inf Inf 0 0
    %  >> nlpsol_default_in(3)
    %  Inf
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1t4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L296
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L296-L307
    %
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(897, varargin{:});
end
