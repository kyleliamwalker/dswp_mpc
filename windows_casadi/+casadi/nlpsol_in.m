function varargout = nlpsol_in(varargin)
    %NLPSOL_IN Get the name of an NLP solver input by index.
    %
    %  {char} = NLPSOL_IN()
    %  char = NLPSOL_IN(int ind)
    %
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. nlpsol_n_in() -1; any other value gives an empty string
    %
    %>Input scheme: casadi::NlpsolInput (NLPSOL_NUM_IN = 8)
    %
    %+---------------+--------+-------------------------------------------------+
    %|   Full name   | Short  |                   Description                   |
    %+===============+========+=================================================+
    %| NLPSOL_X0     | x0     | Decision variables, initial guess (nx x 1),     |
    %|               |        | default 0.                                      |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_P      | p      | Value of fixed parameters (np x 1), default 0.  |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_LBX    | lbx    | Decision variables lower bound (nx x 1),        |
    %|               |        | default -inf.                                   |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_UBX    | ubx    | Decision variables upper bound (nx x 1),        |
    %|               |        | default +inf.                                   |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_LBG    | lbg    | Constraints lower bound (ng x 1), default -inf. |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_UBG    | ubg    | Constraints upper bound (ng x 1), default +inf. |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_LAM_X0 | lam_x0 | Lagrange multipliers for bounds on X, initial   |
    %|               |        | guess (nx x 1), default 0.                      |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_LAM_G0 | lam_g0 | Lagrange multipliers for bounds on G, initial   |
    %|               |        | guess (ng x 1), default 0.                      |
    %+---------------+--------+-------------------------------------------------+
    %
    %::
    %
    %    >> nlpsol_in(0), nlpsol_in(7), isempty(nlpsol_in(8))
    %    x0
    %    lam_g0
    %    1
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1t0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L315
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L315-L328
    %
    %
    %.......
    %
    %::
    %
    %  NLPSOL_IN()
    %
    %
    %
    %Get the input scheme of NLP solvers.
    %
    %Returns the names of the 8 inputs of a Function created by nlpsol, in order:
    %x0, p, lbx, ubx, lbg, ubg, lam_x0, lam_g0.
    %
    %>Input scheme: casadi::NlpsolInput (NLPSOL_NUM_IN = 8)
    %
    %+---------------+--------+-------------------------------------------------+
    %|   Full name   | Short  |                   Description                   |
    %+===============+========+=================================================+
    %| NLPSOL_X0     | x0     | Decision variables, initial guess (nx x 1),     |
    %|               |        | default 0.                                      |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_P      | p      | Value of fixed parameters (np x 1), default 0.  |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_LBX    | lbx    | Decision variables lower bound (nx x 1),        |
    %|               |        | default -inf.                                   |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_UBX    | ubx    | Decision variables upper bound (nx x 1),        |
    %|               |        | default +inf.                                   |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_LBG    | lbg    | Constraints lower bound (ng x 1), default -inf. |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_UBG    | ubg    | Constraints upper bound (ng x 1), default +inf. |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_LAM_X0 | lam_x0 | Lagrange multipliers for bounds on X, initial   |
    %|               |        | guess (nx x 1), default 0.                      |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_LAM_G0 | lam_g0 | Lagrange multipliers for bounds on G, initial   |
    %|               |        | guess (ng x 1), default 0.                      |
    %+---------------+--------+-------------------------------------------------+
    %
    %::
    %
    %    >> nlpsol_in()
    %    x0
    %    p
    %    lbx
    %    ubx
    %    lbg
    %    ubg
    %    lam_x0
    %    lam_g0
    %
    %See also: nlpsol_out, nlpsol_n_in, nlpsol_default_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1sy
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L284
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L284-L288
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  NLPSOL_IN(int ind)
    %
    %
    %
    %Get the name of an NLP solver input by index.
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. nlpsol_n_in() -1; any other value gives an empty string
    %
    %>Input scheme: casadi::NlpsolInput (NLPSOL_NUM_IN = 8)
    %
    %+---------------+--------+-------------------------------------------------+
    %|   Full name   | Short  |                   Description                   |
    %+===============+========+=================================================+
    %| NLPSOL_X0     | x0     | Decision variables, initial guess (nx x 1),     |
    %|               |        | default 0.                                      |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_P      | p      | Value of fixed parameters (np x 1), default 0.  |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_LBX    | lbx    | Decision variables lower bound (nx x 1),        |
    %|               |        | default -inf.                                   |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_UBX    | ubx    | Decision variables upper bound (nx x 1),        |
    %|               |        | default +inf.                                   |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_LBG    | lbg    | Constraints lower bound (ng x 1), default -inf. |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_UBG    | ubg    | Constraints upper bound (ng x 1), default +inf. |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_LAM_X0 | lam_x0 | Lagrange multipliers for bounds on X, initial   |
    %|               |        | guess (nx x 1), default 0.                      |
    %+---------------+--------+-------------------------------------------------+
    %| NLPSOL_LAM_G0 | lam_g0 | Lagrange multipliers for bounds on G, initial   |
    %|               |        | guess (ng x 1), default 0.                      |
    %+---------------+--------+-------------------------------------------------+
    %
    %::
    %
    %    >> nlpsol_in(0), nlpsol_in(7), isempty(nlpsol_in(8))
    %    x0
    %    lam_g0
    %    1
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1t0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L315
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L315-L328
    %
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(893, varargin{:});
end
