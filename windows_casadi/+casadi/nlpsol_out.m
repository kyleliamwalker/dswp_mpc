function varargout = nlpsol_out(varargin)
    %NLPSOL_OUT Get the name of an NLP solver output by index.
    %
    %  {char} = NLPSOL_OUT()
    %  char = NLPSOL_OUT(int ind)
    %
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. nlpsol_n_out() -1; any other value gives an empty string
    %
    %>Output scheme: casadi::NlpsolOutput (NLPSOL_NUM_OUT = 6)
    %
    %+--------------+-------+---------------------------------------------------+
    %|  Full name   | Short |                    Description                    |
    %+==============+=======+===================================================+
    %| NLPSOL_X     | x     | Decision variables at the optimal solution (nx x  |
    %|              |       | 1)                                                |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_F     | f     | Cost function value at the optimal solution (1 x  |
    %|              |       | 1)                                                |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_G     | g     | Constraints function at the optimal solution (ng  |
    %|              |       | x 1)                                              |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_LAM_X | lam_x | Lagrange multipliers for bounds on X at the       |
    %|              |       | solution (nx x 1); negative for an active lower   |
    %|              |       | bound, positive for an active upper bound         |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_LAM_G | lam_g | Lagrange multipliers for bounds on G at the       |
    %|              |       | solution (ng x 1); same sign convention.          |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_LAM_P | lam_p | Lagrange multipliers for p == P at the solution   |
    %|              |       | (np x 1): minus the gradient of the optimal cost  |
    %|              |       | with respect to p                                 |
    %+--------------+-------+---------------------------------------------------+
    %
    %::
    %
    %    >> nlpsol_out(0), nlpsol_out(5), isempty(nlpsol_out(6))
    %    x
    %    lam_p
    %    1
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1t1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L330
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L330-L341
    %
    %
    %.......
    %
    %::
    %
    %  NLPSOL_OUT()
    %
    %
    %
    %Get the output scheme of NLP solvers.
    %
    %Returns the names of the 6 outputs of a Function created by nlpsol, in
    %order: x, f, g, lam_x, lam_g, lam_p.
    %
    %>Output scheme: casadi::NlpsolOutput (NLPSOL_NUM_OUT = 6)
    %
    %+--------------+-------+---------------------------------------------------+
    %|  Full name   | Short |                    Description                    |
    %+==============+=======+===================================================+
    %| NLPSOL_X     | x     | Decision variables at the optimal solution (nx x  |
    %|              |       | 1)                                                |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_F     | f     | Cost function value at the optimal solution (1 x  |
    %|              |       | 1)                                                |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_G     | g     | Constraints function at the optimal solution (ng  |
    %|              |       | x 1)                                              |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_LAM_X | lam_x | Lagrange multipliers for bounds on X at the       |
    %|              |       | solution (nx x 1); negative for an active lower   |
    %|              |       | bound, positive for an active upper bound         |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_LAM_G | lam_g | Lagrange multipliers for bounds on G at the       |
    %|              |       | solution (ng x 1); same sign convention.          |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_LAM_P | lam_p | Lagrange multipliers for p == P at the solution   |
    %|              |       | (np x 1): minus the gradient of the optimal cost  |
    %|              |       | with respect to p                                 |
    %+--------------+-------+---------------------------------------------------+
    %
    %::
    %
    %    >> nlpsol_out()
    %    x
    %    f
    %    g
    %    lam_x
    %    lam_g
    %    lam_p
    %
    %See also: nlpsol_in, nlpsol_n_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1sz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L290
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L290-L294
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  NLPSOL_OUT(int ind)
    %
    %
    %
    %Get the name of an NLP solver output by index.
    %
    %
    %
    %Parameters:
    %    ind: Index in 0.. nlpsol_n_out() -1; any other value gives an empty string
    %
    %>Output scheme: casadi::NlpsolOutput (NLPSOL_NUM_OUT = 6)
    %
    %+--------------+-------+---------------------------------------------------+
    %|  Full name   | Short |                    Description                    |
    %+==============+=======+===================================================+
    %| NLPSOL_X     | x     | Decision variables at the optimal solution (nx x  |
    %|              |       | 1)                                                |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_F     | f     | Cost function value at the optimal solution (1 x  |
    %|              |       | 1)                                                |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_G     | g     | Constraints function at the optimal solution (ng  |
    %|              |       | x 1)                                              |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_LAM_X | lam_x | Lagrange multipliers for bounds on X at the       |
    %|              |       | solution (nx x 1); negative for an active lower   |
    %|              |       | bound, positive for an active upper bound         |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_LAM_G | lam_g | Lagrange multipliers for bounds on G at the       |
    %|              |       | solution (ng x 1); same sign convention.          |
    %+--------------+-------+---------------------------------------------------+
    %| NLPSOL_LAM_P | lam_p | Lagrange multipliers for p == P at the solution   |
    %|              |       | (np x 1): minus the gradient of the optimal cost  |
    %|              |       | with respect to p                                 |
    %+--------------+-------+---------------------------------------------------+
    %
    %::
    %
    %    >> nlpsol_out(0), nlpsol_out(5), isempty(nlpsol_out(6))
    %    x
    %    lam_p
    %    1
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1t1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L330
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L330-L341
    %
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(894, varargin{:});
end
