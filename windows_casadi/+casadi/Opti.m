classdef  Opti < casadi.PrintableCommon & casadi.SharedObject & SwigRef
    %OPTI A simplified interface for NLP modeling/solving.
    %
    %
    %
    %Opti collects decision variables, parameters, an objective and constraints
    %written in natural syntax, builds an nlpsol (or qpsol) instance from them
    %and gives numerical access to the solution. The bookkeeping of flattening
    %variables into one vector and constraints into bounds is hidden.
    %
    %Workflow:
    %
    %- Declare symbols with variable() and parameter(); they are plain MX symbols.
    %- State the problem with minimize() and subject_to().
    %- Pick a numerical back-end with solver().
    %- Give parameters a value with set_value(), optionally a guess with set_initial().
    %- Call solve(); it returns an OptiSol snapshot whose value() evaluates expressions.
    %
    %
    %
    %Opti is stateful: every call above mutates the instance, and the problem is
    %rebuilt lazily at the next solve(). An OptiSol is a copy taken at the time
    %of solve(), so later changes to the Opti do not affect it. Only symbols
    %created by this instance may appear in its expressions; raw MX.sym symbols
    %or symbols of another Opti raise an error.
    %
    %The constructor argument selects the problem class: "nlp" (default, solved
    %with nlpsol) or "conic" (quadratic programs and SOCPs, solved with qpsol).
    %
    %An iteration callback can be registered with opti.callback(fh); fh is called
    %with the iteration number after every solver iteration, and
    %opti.debug.value() inside it returns the current iterate. Calling
    %opti.callback() without argument removes it.
    %
    %::
    %
    %  >> opti = Opti();
    %  >> x = opti.variable(); y = opti.variable();
    %  >> opti.minimize((y-x^2)^2);
    %  >> opti.subject_to(x^2+y^2==1);
    %  >> opti.subject_to(x+y>=1);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve();
    %  >> sol.value(x), sol.value(y)
    %  0.7862
    %  0.6180
    %  >> sol.value(opti.f)
    %  0
    %  
    %
    %Parametric problems are re-solved by changing parameter values:
    %
    %::
    %
    %  >> opti = Opti();
    %  >> x = opti.variable(2); p = opti.parameter();
    %  >> opti.minimize(sumsqr(x-p));
    %  >> opti.subject_to(1 <= sum1(x) <= 2);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> opti.set_value(p, 3); sol = opti.solve();
    %  >> sol.value(sum1(x))
    %  2
    %  >> opti.set_value(p, 0); sol = opti.solve();
    %  >> sol.value(sum1(x))
    %  1
    %  
    %
    %An iteration callback:
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.minimize((x-1)^2);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> opti.callback(@(i) fprintf('%d %.3f\\n', i, opti.debug.value(x)));
    %  >> sol = opti.solve();
    %  0 0.000
    %  1 1.000
    %  >> opti.callback();
    %  >> sol = opti.solve();
    %  
    %
    %See also: OptiSol, OptiAdvanced, nlpsol, qpsol
    %
    %
    %
    %Authors: Joris Gillis, Erik Lambrechts, Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_16
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function varargout = internal_variable(self,varargin)
    %INTERNAL_VARIABLE Register an existing MX symbol as a decision variable of this instance.
    %
    %  MX = INTERNAL_VARIABLE(self, int n, int m, char attribute)
    %  MX = INTERNAL_VARIABLE(self, Sparsity sp, char attribute)
    %  MX = INTERNAL_VARIABLE(self, MX symbol, char attribute)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L393
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L67-L73
    %
    %
    %.......
    %
    %::
    %
    %  INTERNAL_VARIABLE(self, int n, int m, char attribute)
    %
    %
    %
    %Create a decision variable (symbol)
    %
    %Returns an MX symbol of the requested shape, registered with this Opti
    %instance. Variables are stacked into the solver's x vector in order of
    %creation, so the order of variable() calls determines the layout of x and of
    %lam_x. A variable that does not appear in the objective or the constraints
    %is simply left out of the problem, but asking for its value after solve()
    %raises an error.
    %
    %With attribute "symmetric" (square shapes only) the returned expression is
    %a symmetric matrix built from n*(n+1)/2 underlying scalars.
    %
    %The default initial guess is 0; change it with set_initial().
    %
    %
    %
    %Parameters:
    %    n: Number of rows (default 1)
    %    m: Number of columns (default 1)
    %    attribute: "full" (default) or "symmetric"; anything else raises an error
    %
    %
    %
    %Returns:
    %    A dense MX symbol of shape n-by-m
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); X = opti.variable(3, 2);
    %  >> size(x), size(X), X.is_symbolic()
    %  1 1
    %  3 2
    %  1
    %  >> S = opti.variable(2, 2, 'symmetric'); disp(size(S)), disp(S.is_symbolic())
    %  2 2
    %  0
    %  >> opti.minimize(sumsqr(X) + x^2 + sumsqr(S)); disp(opti.nx)
    %  10
    %  >> try, opti.variable(2, 3, 'symmetric'); catch e, disp(contains(e.message, 'not even')); end
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L389
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L51-L57
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  INTERNAL_VARIABLE(self, Sparsity sp, char attribute)
    %
    %
    %
    %Create a decision variable with a given sparsity pattern; only "full" is
    %supported.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L391
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L59-L65
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  INTERNAL_VARIABLE(self, MX symbol, char attribute)
    %
    %
    %
    %Register an existing MX symbol as a decision variable of this instance.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L393
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L67-L73
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1331, self, varargin{:});
    end
    function varargout = internal_parameter(self,varargin)
    %INTERNAL_PARAMETER Register an existing MX symbol as a parameter of this instance.
    %
    %  MX = INTERNAL_PARAMETER(self, int n, int m, char attribute)
    %  MX = INTERNAL_PARAMETER(self, Sparsity sp, char attribute)
    %  MX = INTERNAL_PARAMETER(self, MX symbol, char attribute)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L462
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L106-L112
    %
    %
    %.......
    %
    %::
    %
    %  INTERNAL_PARAMETER(self, int n, int m, char attribute)
    %
    %
    %
    %Create a parameter (symbol); fixed during optimization.
    %
    %Returns an MX symbol that is held constant by the solver. Each parameter
    %that appears in the problem must be given a numerical value with set_value()
    %before solve(), otherwise solve() raises an error naming the parameter. The
    %order of creation does not matter for the result.
    %
    %
    %
    %Parameters:
    %    n: Number of rows (default 1)
    %    m: Number of columns (default 1)
    %    attribute: "full" (default) or "symmetric"
    %
    %
    %
    %Returns:
    %    A dense MX symbol of shape n-by-m
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter(2);
    %  >> opti.minimize(sumsqr(x-p));
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> try, opti.solve(); catch e, disp(contains(e.message, 'forgotten to assign a value')); end
    %  1
    %  >> opti.set_value(p, [1; 3]); sol = opti.solve(); disp(sol.value(x))
    %  2
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L458
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L90-L96
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  INTERNAL_PARAMETER(self, Sparsity sp, char attribute)
    %
    %
    %
    %Create a parameter with a given sparsity pattern.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L460
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L98-L104
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  INTERNAL_PARAMETER(self, MX symbol, char attribute)
    %
    %
    %
    %Register an existing MX symbol as a parameter of this instance.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L462
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L106-L112
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1332, self, varargin{:});
    end
    function varargout = minimize(self,varargin)
    %MINIMIZE Set the objective.
    %
    %  MINIMIZE(self, MX f, double linear_scale)
    %
    %
    %The objective must be a scalar expression in the variables and parameters of
    %this instance; a non-scalar raises an error. The default objective is 0.
    %Each call replaces the previous objective. Dual variables (opti.dual,
    %opti.lam_g) may not appear in it.
    %
    %
    %
    %Parameters:
    %    f: Scalar MX expression to minimize
    %    linear_scale: The solver sees f divided by this factor (default 1)
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(2);
    %  >> opti.minimize(sumsqr(x)); opti.minimize(x(1)^2, 2);
    %  >> opti.f, opti.f_linear_scale
    %  sq(opti..._x_1[0])
    %  2
    %  >> try, opti.minimize(x); catch e, disp(contains(e.message, 'Objective must be scalar')); end
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1a
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L519
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L114-L120
    %
    %
      [varargout{1:nargout}] = casadiMEX(1333, self, varargin{:});
    end
    function varargout = internal_subject_to(self,varargin)
    %INTERNAL_SUBJECT_TO Clear all constraints.
    %
    %  INTERNAL_SUBJECT_TO(self)
    %  INTERNAL_SUBJECT_TO(self, MX g, struct options)
    %  INTERNAL_SUBJECT_TO(self, {MX} g, struct options)
    %  INTERNAL_SUBJECT_TO(self, MX g, DM linear_scale, struct options)
    %  INTERNAL_SUBJECT_TO(self, {MX} g, DM linear_scale, struct options)
    %
    %
    %Removes every constraint added so far, including their dual variables, so
    %the problem can be restated (typical when the constraint set changes between
    %solves). The objective, variables, parameters, values and initial guesses
    %are kept.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); con = x >= 1;
    %  >> opti.subject_to(con); opti.minimize(x^2); disp(opti.ng)
    %  1
    %  >> opti.subject_to(); disp(opti.ng)
    %  0
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve();
    %  >> try, sol.value(opti.dual(con)); catch e, disp(contains(e.message, 'not given')); end
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ms
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L775
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L146-L152
    %
    %
    %.......
    %
    %::
    %
    %  INTERNAL_SUBJECT_TO(self)
    %
    %
    %
    %Clear all constraints.
    %
    %Removes every constraint added so far, including their dual variables, so
    %the problem can be restated (typical when the constraint set changes between
    %solves). The objective, variables, parameters, values and initial guesses
    %are kept.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); con = x >= 1;
    %  >> opti.subject_to(con); opti.minimize(x^2); disp(opti.ng)
    %  1
    %  >> opti.subject_to(); disp(opti.ng)
    %  0
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve();
    %  >> try, sol.value(opti.dual(con)); catch e, disp(contains(e.message, 'not given')); end
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ms
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L775
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L146-L152
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  INTERNAL_SUBJECT_TO(self, MX g, struct options)
    %
    %
    %
    %Add constraints.
    %
    %``g`` is a comparison expression built with ==, <=, >= (< and > behave as <=
    %and >=). Vector expressions give one constraint per element; both sides may
    %be vectors of the same shape or a scalar that is broadcast. Each call
    %appends to the constraint set.
    %
    %Recognized forms and how they reach the solver:
    %
    %- g(x,p) <= b(p), b(p) <= g(x,p), g(x,p) == b(p): one side free of decision variables becomes the bound (lbg/ubg) and the other side the constraint expression g.
    %- lb(p) <= (g(x,p) <= ub(p)): a chained inequality whose outer sides are free of decision variables becomes a double-bounded constraint lb <= g <= ub (one row). Both bounds may be vectors. In Python the inner comparison must be parenthesized, because the plain chain 0 <= x <= 1 asks for the truth value of an MX and raises an error; bounded() builds the same expression.
    %- g1(x,p) <= g2(x,p), g1(x,p) == g2(x,p): both sides depend on variables, giving g1-g2 <= 0 or g1-g2 == 0. A double-bounded constraint on a pure decision variable, such as -1 <= (x <= 1), is still passed as a constraint row; set the nlpsol option "detect_simple_bounds" in solver() to have it moved to the variable bounds lbx/ubx.
    %
    %
    %
    %Errors: a constant comparison, an empty or fully sparse expression, a symbol
    %not declared by this instance, and dual variables all raise an error
    %immediately. A square matrix comparison A >= B is interpreted as a
    %semidefinite constraint, which "nlp" does not support: vectorize the
    %matrix with vec(A) for an elementwise constraint. An expression without
    %comparison operator is accepted but rejected at solve().
    %
    %
    %
    %Parameters:
    %    g: Constraint expression, or a list of them (each added in turn)
    %    linear_scale: Scalar or same-shape matrix; the solver sees g divided by it
    %    options: Dict with optional entries "meta" (dict stored in the user_dict of the constraint) and "stacktrace"; any other key raises an error
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(3); y = opti.variable(); p = opti.parameter();
    %  >> opti.subject_to(x >= 0);
    %  >> opti.subject_to(x(1) + x(2) == p);
    %  >> opti.subject_to(-1 <= y <= 1);
    %  >> opti.subject_to({y >= x(3), y*x(1) >= 1});
    %  >> opti.ng
    %  7
    %  >> opti.lbg, opti.ubg
    %  vertcat(zeros(3x1), opti..._p_1, -1, -inf, 1)
    %  vertcat(inf(3x1), opti..._p_1, 1, 0, inf)
    %  >> try, opti.subject_to(MX(2) <= 3); catch e, disp(contains(e.message, 'a constant')); end
    %  1
    %  >> w = MX.sym('w');
    %  >> try, opti.subject_to(w <= 3); catch e, disp(contains(e.message, 'outside of Opti')); end
    %  1
    %  
    %
    %Elementwise constraints on matrices need vec(); options attach metadata:
    %
    %::
    %
    %  >> opti = Opti(); A = opti.variable(2, 2);
    %  >> opti.subject_to(A >= 0); opti.minimize(sumsqr(A));
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> try, opti.solve(); catch e, disp(contains(e.message, 'Psd constraints')); end
    %  1
    %  >> opti.subject_to(); con = vec(A) >= 0;
    %  >> opti.subject_to(con, struct('meta', struct('label', 'nonneg')));
    %  >> d = opti.user_dict(con); fprintf('%d %s\\n', opti.ng, d.label)
    %  4 nonneg
    %  
    %
    %See also: bounded, subject_to(), dual, lbg, ubg, g
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1b
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L702
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L122-L128
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  INTERNAL_SUBJECT_TO(self, {MX} g, struct options)
    %  INTERNAL_SUBJECT_TO(self, MX g, DM linear_scale, struct options)
    %  INTERNAL_SUBJECT_TO(self, {MX} g, DM linear_scale, struct options)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1334, self, varargin{:});
    end
    function varargout = solver(self,varargin)
    %SOLVER Select the numerical solver and its options.
    %
    %  SOLVER(self, char solver, struct plugin_options, struct solver_options)
    %
    %
    %Must be called before solve(). The solver is (re)constructed lazily at the
    %next solve() when this method or the problem structure changed.
    %
    %
    %
    %Parameters:
    %    solver: Name of an nlpsol plugin ("ipopt", "sqpmethod", "bonmin",...) or, for a "conic" Opti, of a qpsol plugin ("qrqp", "qpoases", "osqp",...)
    %    plugin_options: Dict passed as-is to nlpsol/qpsol: CasADi-level options such as "print_time", "expand", "detect_simple_bounds", "error_on_fail", "iteration_callback", and plugin options that are registered as CasADi options (e.g. "qpsol" and "print_iteration" of sqpmethod, "print_iter" of qrqp)
    %    solver_options: Dict of the back-end's native options; it is nested under the key ``solver``, so {"max_iter": 50} here equals {"ipopt": {"max_iter": 50}} in ``plugin_options``. Opti also sets the nlpsol options "equality" and "discrete" unless given explicitly.
    %
    %No stability is guaranteed for option names; they belong to the plugins.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.minimize((x-2)^2);
    %  >> try, opti.solve(); catch e, disp(contains(e.message, 'You must call ''solver''')); end
    %  1
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve(); disp(sol.value(x))
    %  2
    %  >> qp = struct('print_iter', false, 'print_header', false, 'print_info', false);
    %  >> opts = struct('print_time', false, 'print_header', false, 'print_iteration', false);
    %  >> opts.print_status = false; opts.qpsol = 'qrqp'; opts.qpsol_options = qp;
    %  >> opti.solver('sqpmethod', opts); sol = opti.solve(); disp(sol.value(x))
    %  2
    %  
    %
    %See also: nlpsol, qpsol, solve
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1c
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L859
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L155-L163
    %
    %
      [varargout{1:nargout}] = casadiMEX(1335, self, varargin{:});
    end
    function varargout = set_initial(self,varargin)
    %SET_INITIAL 
    %
    %  SET_INITIAL(self, {MX} assignments)
    %  SET_INITIAL(self, MX x, DM v)
    %
    %
    %.......
    %
    %::
    %
    %  SET_INITIAL(self, {MX} assignments)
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
    %  SET_INITIAL(self, MX x, DM v)
    %
    %
    %
    %Set the initial guess of decision variables or dual variables.
    %
    %The guess is used as x0 (and lam_g0 for opti.lam_g or opti.dual(con)) at the
    %next solve(); the default is 0. ``x`` may be a variable, a slice of one, or
    %a linear mapping of variables such as 10*x[0]; a nonlinear expression raises
    %an error. Parameters are refused with a hint to use set_value(). The list
    %form takes assignment expressions var==value, as returned by
    %value_variables() or initial(), which makes warm starting a one-liner.
    %Calling this method invalidates value() until the next solve().
    %
    %
    %
    %Parameters:
    %    x: Variable (or linear mapping of variables) to initialize
    %    v: Numerical value; scalars are broadcast to the shape of ``x``
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(2); p = opti.parameter();
    %  >> opti.set_initial(x, 1); opti.set_initial(10*x(1), 2);
    %  >> ini = opti.initial(); disp(ini{1})
    %  ([0.2, 1]==opti..._x_1)
    %  >> try, opti.set_initial(p, 1); catch e, disp(contains(e.message, 'mean ''set_value''')); end
    %  1
    %  >> try, opti.set_initial(x(1)*x(2), 1); catch e, disp(contains(e.message, 'simple')); end
    %  1
    %  
    %
    %Warm start from a previous solution:
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); y = opti.variable();
    %  >> opti.minimize((y-x^2)^2); opti.subject_to(x^2+y^2==1); opti.subject_to(x+y>=1);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve();
    %  >> opti.set_initial(sol.value_variables());
    %  >> opti.set_initial(opti.lam_g, sol.value(opti.lam_g));
    %  >> sol2 = opti.solve(); s1 = sol.stats(); s2 = sol2.stats();
    %  >> s2.iter_count < s1.iter_count
    %  1
    %  
    %
    %See also: set_value, initial, value_variables
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mt
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L990
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L165-L171
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1336, self, varargin{:});
    end
    function varargout = set_value(self,varargin)
    %SET_VALUE 
    %
    %  SET_VALUE(self, {MX} assignments)
    %  SET_VALUE(self, MX x, DM v)
    %
    %
    %.......
    %
    %::
    %
    %  SET_VALUE(self, {MX} assignments)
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
    %  SET_VALUE(self, MX x, DM v)
    %
    %
    %
    %Set the value of a parameter.
    %
    %Every parameter that appears in the problem must have a value before
    %solve(); the value stays until changed, so re-solving with new data only
    %needs set_value() and solve(). ``x`` may be a parameter, a slice, or a
    %linear mapping of parameters. Decision variables are refused with a hint to
    %use set_initial(). The list form accepts assignment expressions par==value,
    %as returned by value_parameters(). Calling this method invalidates value()
    %of variables until the next solve().
    %
    %
    %
    %Parameters:
    %    x: Parameter (or linear mapping of parameters)
    %    v: Numerical value; scalars are broadcast
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter(2);
    %  >> opti.set_value(p, [1; 2]); opti.set_value(p(2), 5); disp(opti.value(p)')
    %  1 5
    %  >> try, opti.set_value(x, 1); catch e, disp(contains(e.message, 'mean ''set_initial''')); end
    %  1
    %  >> opti.set_value({p==7}); disp(opti.value(p)')
    %  7 7
    %  
    %
    %See also: set_initial, value_parameters
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1d
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1067
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L181-L187
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1337, self, varargin{:});
    end
    function varargout = set_domain(self,varargin)
    %SET_DOMAIN Set the domain of a decision variable.
    %
    %  SET_DOMAIN(self, MX x, char domain)
    %
    %
    %Marks all scalars of ``x`` as integer or real (default). The information is
    %passed to the solver as the nlpsol/qpsol option "discrete"; a solver
    %without integer support raises an error at solve().
    %
    %
    %
    %Parameters:
    %    x: A decision variable (pure symbol, not an expression)
    %    domain: "real" or "integer"; anything else raises an error
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.set_domain(x, 'integer');
    %  >> opti.minimize((x-1.4)^2);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> try, opti.solve(); catch e, disp(contains(e.message, 'solver with integer support')); end
    %  1
    %  >> try, opti.set_domain(x, 'binary'); catch e, disp(contains(e.message, 'Unknown')); end
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_27t
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1137
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L189-L195
    %
    %
      [varargout{1:nargout}] = casadiMEX(1338, self, varargin{:});
    end
    function varargout = set_linear_scale(self,varargin)
    %SET_LINEAR_SCALE Set the linear scaling of a decision variable.
    %
    %  SET_LINEAR_SCALE(self, MX x, DM scale, DM offset)
    %
    %
    %The solver works with (x-offset)/scale instead of x; all user-facing values
    %(value(), initial guesses, duals) stay in the original units. Useful when
    %variables differ by orders of magnitude.
    %
    %
    %
    %Parameters:
    %    x: Decision variable or linear mapping of variables
    %    scale: Scalar or matrix of the shape of ``x`` (default 1)
    %    offset: Scalar or matrix of the shape of ``x`` (default 0)
    %
    %::
    %
    %  >> opti = Opti(); T = opti.variable();
    %  >> opti.set_linear_scale(T, 20, 273.15); opti.minimize((T-300)^2);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve();
    %  >> sol.value(T), opti.x_linear_scale, opti.x_linear_scale_offset
    %  300
    %  20
    %  273.15
    %  >> a = opti.debug.arg(); disp(a.x0)
    %  -13.6575
    %  
    %
    %See also: x_linear_scale, x_linear_scale_offset, scale_helper
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2bs
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1198
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L197-L203
    %
    %
      [varargout{1:nargout}] = casadiMEX(1339, self, varargin{:});
    end
    function varargout = solve(self,varargin)
    %SOLVE Solve the problem.
    %
    %  OptiSol = SOLVE(self)
    %
    %
    %Builds (or reuses) the solver, evaluates the bounds for the current
    %parameter values, runs the solver from the current initial guess and returns
    %an OptiSol snapshot. Raises an error when the solver does not report success
    %(including iteration or time limits, see solve_limited()); the latest
    %iterate then remains available through opti.debug.value() and opti.value().
    %Calling solve() again without changing anything repeats the same solve from
    %the same initial guess.
    %
    %
    %
    %Returns:
    %    OptiSol copy of the problem and its solution
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.minimize((x-1)^6);
    %  >> ipopt = struct('print_level', 0, 'max_iter', 2, 'sb', 'yes');
    %  >> opti.solver('ipopt', struct('print_time', false), ipopt);
    %  >> try, opti.solve(); catch e, disp(contains(e.message, 'Maximum_Iterations_Exceeded')); end
    %  1
    %  >> opti.debug.value(x), opti.return_status()
    %  0.36
    %  Maximum_Iterations_Exceeded
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve(); s = sol.stats(); disp(sol.value(x)), disp(s.success)
    %  1.0
    %  1
    %  
    %
    %See also: solve_limited, OptiSol, stats, return_status
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mu
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1277
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L213-L219
    %
    %
      [varargout{1:nargout}] = casadiMEX(1340, self, varargin{:});
    end
    function varargout = solve_limited(self,varargin)
    %SOLVE_LIMITED Solve the problem, accepting a limit as outcome.
    %
    %  OptiSol = SOLVE_LIMITED(self)
    %
    %
    %Same as solve(), but does not raise when the solver stopped because of an
    %iteration or time limit (unified_return_status "SOLVER_RET_LIMITED");
    %other failures such as infeasibility still raise.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.minimize((x-1)^6);
    %  >> ipopt = struct('print_level', 0, 'max_iter', 2, 'sb', 'yes');
    %  >> opti.solver('ipopt', struct('print_time', false), ipopt);
    %  >> sol = opti.solve_limited(); s = sol.stats();
    %  >> s.unified_return_status, sol.value(x)
    %  SOLVER_RET_LIMITED
    %  0.36
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1e
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1324
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L221-L227
    %
    %
      [varargout{1:nargout}] = casadiMEX(1341, self, varargin{:});
    end
    function varargout = value(self,varargin)
    %VALUE 
    %
    %  double = VALUE(self, DM x, {MX} values)
    %  double = VALUE(self, SX x, {MX} values)
    %  double = VALUE(self, MX x, {MX} values)
    %
    %
    %.......
    %
    %::
    %
    %  VALUE(self, DM x, {MX} values)
    %  VALUE(self, SX x, {MX} values)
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
    %  VALUE(self, MX x, {MX} values)
    %
    %
    %
    %Evaluate an expression at the current values.
    %
    %Variables take the latest solver result, parameters their set_value(), dual
    %variables the latest multipliers. Before the first solve(), or after
    %set_initial()/set_value() changed the state, an expression involving
    %variables raises an error unless every variable in it is overruled through
    %``values``; parameter-only expressions always work. After a failed solve()
    %the latest iterate is returned (the same holds for opti.debug.value()). A
    %variable that does not appear in the problem raises an error.
    %
    %
    %
    %Parameters:
    %    x: Expression in the symbols of this instance (an MX). A DM is returned as is. SX expressions are not supported: a NaN matrix of the same sparsity is returned.
    %    values: Optional list of assignments var==value (e.g. opti.initial()) that overrule the stored values for this evaluation only
    %
    %
    %
    %Returns:
    %    The numerical value
    %
    %The value is a double matrix, sparse when the expression is sparse.
    %
    %
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter();
    %  >> opti.minimize((x-p)^2); opti.set_value(p, 3);
    %  >> opti.value(2*p)
    %  6
    %  >> try, opti.value(x); catch e, disp(contains(e.message, 'not solved the Opti stack')); end
    %  1
    %  >> opti.value(x+p, {x==1}), opti.value(x^2, opti.initial())
    %  4
    %  0
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve();
    %  >> opti.value(x), sol.value(x), sol.value(x+p, {p==10})
    %  3
    %  3
    %  13
    %  >> v = sol.value(vertcat(x, p)); disp(class(v)), disp(size(v)), disp(sol.value(DM([1; 2]))')
    %  double
    %  2 1
    %  1 2
    %  
    %
    %See also: initial, value_variables, OptiSol::value
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1430
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L229-L235
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1342, self, varargin{:});
    end
    function varargout = stats(self,varargin)
    %STATS Get the statistics of the last solve.
    %
    %  struct = STATS(self)
    %
    %
    %The dict returned by the nlpsol/qpsol plugin, passed as-is: always
    %"success", "return_status" and "unified_return_status", plus plugin-
    %specific entries such as "iter_count". Raises an error before the first
    %solve(). No stability is guaranteed for the plugin-specific entries.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.minimize((x-1)^2);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve(); s = sol.stats();
    %  >> s.success, s.return_status, s.unified_return_status, s.iter_count
    %  1
    %  Solve_Succeeded
    %  SOLVER_RET_SUCCESS
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1f
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1483
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L262-L268
    %
    %
      [varargout{1:nargout}] = casadiMEX(1343, self, varargin{:});
    end
    function varargout = return_status(self,varargin)
    %RETURN_STATUS Get the return status of the last solve.
    %
    %  char = RETURN_STATUS(self)
    %
    %
    %The plugin's "return_status" string (e.g. "Solve_Succeeded" or
    %"Infeasible_Problem_Detected" for Ipopt), or "unknown" when no solve has
    %happened. No stability is guaranteed for the strings.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.minimize(x^2);
    %  >> opti.return_status()
    %  unknown
    %  >> opti.subject_to(x >= 1); opti.subject_to(x <= -1);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> try, opti.solve(); catch e, disp(opti.return_status()); end
    %  Infeasible_Problem_Detected
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1g
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1542
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L270-L276
    %
    %
      [varargout{1:nargout}] = casadiMEX(1344, self, varargin{:});
    end
    function varargout = initial(self,varargin)
    %INITIAL Get assignment expressions for the initial guesses.
    %
    %  {MX} = INITIAL(self)
    %
    %
    %One expression value==var per variable and dual variable, holding the
    %current initial guess. Pass the list to value() to evaluate an expression at
    %the initial guess, or to set_initial() of another Opti instance with the
    %same symbols.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.set_initial(x, 2); opti.minimize(x^2);
    %  >> ini = opti.initial(); disp(ini{1})
    %  (2==opti..._x_1)
    %  >> opti.value(x^2+1, opti.initial())
    %  5
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_266
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1587
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L278-L284
    %
    %
      [varargout{1:nargout}] = casadiMEX(1345, self, varargin{:});
    end
    function varargout = value_variables(self,varargin)
    %VALUE_VARIABLES Get assignment expressions for the latest values.
    %
    %  {MX} = VALUE_VARIABLES(self)
    %
    %
    %value_variables() gives value==var for every variable with its latest solver
    %result; value_parameters() gives value==par for every parameter with its set
    %value. Both feed set_initial()/set_value() to transfer a solution to the
    %next solve or to another Opti.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter();
    %  >> opti.minimize((x-p)^2); opti.set_value(p, 2);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve();
    %  >> vv = opti.value_variables(); vp = opti.value_parameters(); disp(vv{1}), disp(vp{1})
    %  (2==opti..._x_1)
    %  (2==opti..._p_1)
    %  >> opti.set_initial(sol.value_variables()); disp(opti.value(x, opti.initial()))
    %  2
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_267
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1645
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L286-L292
    %
    %
      [varargout{1:nargout}] = casadiMEX(1346, self, varargin{:});
    end
    function varargout = value_parameters(self,varargin)
    %VALUE_PARAMETERS 
    %
    %  {MX} = VALUE_PARAMETERS(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1347, self, varargin{:});
    end
    function varargout = scale_helper(self,varargin)
    %SCALE_HELPER Scale a helper function constructed via opti.x, opti.g, ...
    %
    %  Function = SCALE_HELPER(self, Function h)
    %
    %
    %Wraps a user-written derivative function so that it operates in the scaled
    %space the solver sees (set_linear_scale(), minimize()/subject_to() scales).
    %``h`` must be named "nlp_jac_g" (inputs x, p; outputs g, jac_g_x) or
    %"nlp_hess_l" (inputs x, p, lam_f, lam_g; output the Lagrangian Hessian);
    %other names raise an error. The result can be handed to a solver that
    %accepts custom derivative functions.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter();
    %  >> opti.set_linear_scale(x, 2, 1); opti.minimize((x-p)^2); opti.subject_to(x >= 0);
    %  >> J = jacobian(opti.g, opti.x);
    %  >> h = Function('nlp_jac_g', {opti.x, opti.p}, {opti.g, J}, {'x', 'p'}, {'g', 'jac_g_x'});
    %  >> hs = opti.scale_helper(h); r = hs('x', 3, 'p', 0); disp(r.g), disp(r.jac_g_x)
    %  7
    %  2
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ci
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1704
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L254-L260
    %
    %
      [varargout{1:nargout}] = casadiMEX(1348, self, varargin{:});
    end
    function varargout = dual(self,varargin)
    %DUAL Get the dual variable (Lagrange multiplier) of a constraint.
    %
    %  MX = DUAL(self, MX m)
    %
    %
    %``m`` must be the exact expression object that was passed to subject_to().
    %The result is symbolic; evaluate it with value(). For inequality constraints
    %the dual is nonnegative (the sign of lam_g is removed); for equality
    %constraints it equals the corresponding entries of lam_g. Keep a reference
    %to the constraint expression when you need its dual later.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.minimize((x-3)^2);
    %  >> con = x <= 1; opti.subject_to(con);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve();
    %  >> sol.value(opti.dual(con)), sol.value(opti.lam_g)
    %  4
    %  4
    %  >> opti.subject_to(); con = x >= 4; opti.subject_to(con); sol = opti.solve();
    %  >> sol.value(opti.dual(con)), sol.value(opti.lam_g)
    %  2
    %  -2
    %  >> try, opti.dual(x >= 4); catch e, disp(contains(e.message, 'Constraint not present')); end
    %  1
    %  
    %
    %See also: lam_g
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1h
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1791
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L302-L308
    %
    %
      [varargout{1:nargout}] = casadiMEX(1349, self, varargin{:});
    end
    function varargout = nx(self,varargin)
    %NX Number of (scalarised) decision variables.
    %
    %  int = NX(self)
    %
    %
    %Counts the nonzeros of all variables that appear in the objective or
    %constraints. In Python this is a read-only property.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(3); y = opti.variable();
    %  >> opti.minimize(sumsqr(x)); disp(opti.nx)
    %  3
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_268
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1829
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L310-L316
    %
    %
      [varargout{1:nargout}] = casadiMEX(1350, self, varargin{:});
    end
    function varargout = np(self,varargin)
    %NP Number of (scalarised) parameters.
    %
    %  int = NP(self)
    %
    %
    %Counts the nonzeros of all parameters that appear in the problem. In Python
    %this is a read-only property.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter(2, 2);
    %  >> opti.minimize(x*sum1(vec(p))); disp(opti.np)
    %  4
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_269
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1867
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L318-L324
    %
    %
      [varargout{1:nargout}] = casadiMEX(1351, self, varargin{:});
    end
    function varargout = ng(self,varargin)
    %NG Number of (scalarised) constraints.
    %
    %  int = NG(self)
    %
    %
    %Total number of constraint rows; a double-bounded constraint counts once. In
    %Python this is a read-only property.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(2);
    %  >> opti.subject_to(0 <= x <= 1); opti.subject_to(x(1) == x(2)); disp(opti.ng)
    %  3
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_26a
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1905
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L326-L332
    %
    %
      [varargout{1:nargout}] = casadiMEX(1352, self, varargin{:});
    end
    function varargout = x(self,varargin)
    %X Get all (scalarised) decision variables as a symbolic column vector.
    %
    %  MX = X(self)
    %
    %
    %The vector the solver optimizes over, in order of variable() creation,
    %restricted to the variables that appear in the problem. Use it with
    %jacobian(), hessian() or to_function(). In Python this is a read-only
    %property.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(2); y = opti.variable();
    %  >> opti.minimize(sumsqr(x) + y^2); disp(size(opti.x))
    %  3 1
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve(); disp(sol.value(jacobian(opti.f, opti.x)))
    %  0 0 0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_26b
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1959
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L334-L340
    %
    %
      [varargout{1:nargout}] = casadiMEX(1353, self, varargin{:});
    end
    function varargout = p(self,varargin)
    %P Get all (scalarised) parameters as a symbolic column vector.
    %
    %  MX = P(self)
    %
    %
    %Restricted to the parameters that appear in the problem. In Python this is a
    %read-only property.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter(2);
    %  >> opti.minimize(x*p(1)); disp(size(opti.p))
    %  2 1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_26c
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L1997
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L342-L348
    %
    %
      [varargout{1:nargout}] = casadiMEX(1354, self, varargin{:});
    end
    function varargout = g(self,varargin)
    %G Get all (scalarised) constraint expressions as a column vector.
    %
    %  MX = G(self)
    %
    %
    %The expression g passed to the solver, with lbg <= g <= ubg. In Python this
    %is a read-only property.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable();
    %  >> opti.subject_to(x >= 1); opti.subject_to(x^2 == 4); opti.minimize(x);
    %  >> opti.g
    %  vertcat(opti..._x_1, sq(opti..._x_1))
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_26d
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2038
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L350-L356
    %
    %
      [varargout{1:nargout}] = casadiMEX(1355, self, varargin{:});
    end
    function varargout = f(self,varargin)
    %F Get the objective expression.
    %
    %  MX = F(self)
    %
    %
    %In Python this is a read-only property.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); disp(opti.f)
    %  0
    %  >> opti.minimize(x^2); disp(opti.f)
    %  sq(opti..._x_1)
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_26e
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2078
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L358-L364
    %
    %
      [varargout{1:nargout}] = casadiMEX(1356, self, varargin{:});
    end
    function varargout = lbg(self,varargin)
    %LBG Get all (scalarised) bounds on constraints as a column vector.
    %
    %  MX = LBG(self)
    %
    %
    %lbg() and ubg() are the lower and upper bounds matching g(); they are
    %expressions in the parameters (constants otherwise), with -inf/inf for one-
    %sided constraints. In Python these are read-only properties.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter();
    %  >> opti.subject_to(x >= 1); opti.subject_to(x <= p); opti.subject_to(x^2 == 4);
    %  >> opti.minimize(x); disp(opti.lbg), disp(opti.ubg)
    %  vertcat(1, -inf, 4)
    %  vertcat(inf, opti..._p_1, 4)
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_26f
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2125
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L366-L372
    %
    %
      [varargout{1:nargout}] = casadiMEX(1357, self, varargin{:});
    end
    function varargout = ubg(self,varargin)
    %UBG 
    %
    %  MX = UBG(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1358, self, varargin{:});
    end
    function varargout = x_linear_scale(self,varargin)
    %X_LINEAR_SCALE Per-entry scale of x (see set_linear_scale); a Python property.
    %
    %  DM = X_LINEAR_SCALE(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2129
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L391-L397
    %
    %
      [varargout{1:nargout}] = casadiMEX(1359, self, varargin{:});
    end
    function varargout = x_linear_scale_offset(self,varargin)
    %X_LINEAR_SCALE_OFFSET Per-entry offset of x (see set_linear_scale); a Python property.
    %
    %  DM = X_LINEAR_SCALE_OFFSET(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2131
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L399-L405
    %
    %
      [varargout{1:nargout}] = casadiMEX(1360, self, varargin{:});
    end
    function varargout = g_linear_scale(self,varargin)
    %G_LINEAR_SCALE Per-row scale of g (see subject_to); a Python property.
    %
    %  DM = G_LINEAR_SCALE(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2133
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L407-L413
    %
    %
      [varargout{1:nargout}] = casadiMEX(1361, self, varargin{:});
    end
    function varargout = f_linear_scale(self,varargin)
    %F_LINEAR_SCALE Scale of the objective (see minimize); a Python property.
    %
    %  double = F_LINEAR_SCALE(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2135
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L415-L421
    %
    %
      [varargout{1:nargout}] = casadiMEX(1362, self, varargin{:});
    end
    function varargout = lam_g(self,varargin)
    %LAM_G Get all (scalarised) dual variables as a symbolic column vector.
    %
    %  MX = LAM_G(self)
    %
    %
    %One multiplier per row of g(), as the solver reports them: with Lagrangian f
    %+ lam_g'*g, an entry is positive when the upper bound is active and negative
    %when the lower bound is active, and -lam_g is the sensitivity of the optimal
    %objective to the active bound. Useful for the Lagrangian Hessian, warm
    %starting (set_initial) and as input or output of to_function(). In Python
    %this is a read-only property.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter();
    %  >> opti.minimize(x^2); opti.subject_to(x >= p); opti.set_value(p, 1);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve(); disp(sol.value(opti.lam_g))
    %  -2
    %  >> H = hessian(opti.f + dot(opti.lam_g, opti.g), opti.x); disp(sol.value(H))
    %  2
    %  
    %
    %See also: dual
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1i
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2196
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L383-L389
    %
    %
      [varargout{1:nargout}] = casadiMEX(1363, self, varargin{:});
    end
    function varargout = to_function(self,varargin)
    %TO_FUNCTION Same, with inputs and outputs picked by name from a dict of expressions.
    %
    %  Function = TO_FUNCTION(self, char name, {MX} args, {MX} res, struct opts)
    %  Function = TO_FUNCTION(self, char name, struct:MX dict, {char} name_in, {char} name_out, struct opts)
    %  Function = TO_FUNCTION(self, char name, {MX} args, {MX} res, {char} name_in, {char} name_out, struct opts)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2314
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L441-L465
    %
    %
    %.......
    %
    %::
    %
    %  TO_FUNCTION(self, char name, {MX} args, {MX} res, struct opts)
    %
    %
    %
    %Create a CasADi Function from the Opti solver.
    %
    %Packs bounds evaluation, the solver call and the evaluation of ``res`` into
    %one Function, which is much cheaper to call repeatedly than
    %set_value/solve/value. Inputs corresponding to parameters supply their
    %values; inputs corresponding to variables or dual variables supply the
    %initial guess; anything not listed keeps the value stored in the Opti at the
    %time of the call. Outputs are evaluated at the solution.
    %
    %A solver failure does not raise by default: the last iterate is returned and
    %the Function's stats() report success False. Pass "error_on_fail": True in
    %the plugin_options of solver() to raise instead. Function options in
    %``opts`` are applied to the result; the entry "helper_options" is applied
    %to the internal evaluation function.
    %
    %
    %
    %Parameters:
    %    name: Name of the resulting Function
    %    args: List of parameters, decision variables and dual variables (or vertcat of them); each must be purely symbolic and independent, else an error is raised
    %    res: List of expressions evaluated at the solution
    %    name_in: Optional input names (same length as ``args``)
    %    name_out: Optional output names (same length as ``res``)
    %    opts: Function options
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); y = opti.variable(); p = opti.parameter();
    %  >> opti.minimize((x-p)^2 + (y-x)^2); opti.subject_to(x >= 0);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> F = opti.to_function('F', {p, x}, {vertcat(x, y), opti.lam_g}, {'p', 'x0'}, {'xy', 'lam'});
    %  >> F
    %  F:(p,x0)->(xy[2],lam) MXFunction
    %  >> r = F('p', 2, 'x0', 1); disp(r.xy), disp(r.lam)
    %  [2, 2]
    %  0.0000
    %  >> s = F.stats(); disp(s.success)
    %  1
    %  >> F = opti.to_function('F', struct('p', p, 'x', x), {'p'}, {'x'}); disp(F(3))
    %  3
    %  >> try, opti.to_function('F', {p+1}, {x}); catch e, disp(contains(e.message, 'symbolic')); end
    %  1
    %  
    %
    %See also: nlpsol
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1j
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2303
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L435-L439
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  TO_FUNCTION(self, char name, struct:MX dict, {char} name_in, {char} name_out, struct opts)
    %
    %
    %
    %Same, with inputs and outputs picked by name from a dict of expressions.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2314
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L441-L465
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  TO_FUNCTION(self, char name, {MX} args, {MX} res, {char} name_in, {char} name_out, struct opts)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1364, self, varargin{:});
    end
    function varargout = debug(self,varargin)
    %DEBUG Get a copy with advanced (debugging) functionality.
    %
    %  OptiAdvanced = DEBUG(self)
    %
    %
    %Returns an OptiAdvanced deep copy of the current state: same symbols,
    %constraints, values and latest solver result, with extra methods such as
    %value() at a non-converged iterate, show_infeasibilities(),
    %x_describe()/g_describe() and casadi_solver(). Changes to the copy do not
    %affect the original. No API stability is guaranteed for the extra methods.
    %In Python this is a read-only property: opti.debug.value(x).
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.minimize((x-1)^6);
    %  >> ipopt = struct('print_level', 0, 'max_iter', 2, 'sb', 'yes');
    %  >> opti.solver('ipopt', struct('print_time', false), ipopt);
    %  >> try, opti.solve(); catch e, end
    %  >> opti.debug.value(x)
    %  0.36
    %  >> opti.debug.x_describe(1)
    %  Opti decision variable 'opti..._x_1' of shape 1x1, called from ...
    %  
    %
    %See also: OptiAdvanced, advanced, copy
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1l
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2416
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L851-L853
    %
    %
      [varargout{1:nargout}] = casadiMEX(1365, self, varargin{:});
    end
    function varargout = advanced(self,varargin)
    %ADVANCED Get a copy with advanced functionality.
    %
    %  OptiAdvanced = ADVANCED(self)
    %
    %
    %Same as debug(); the name signals use of the unstable OptiAdvanced API
    %rather than debugging. In Python this is a read-only property.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.minimize(x^2);
    %  >> sv = opti.advanced.symvar(); disp(numel(sv)), disp(sv{1})
    %  1
    %  opti..._x_1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1m
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2453
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L854-L856
    %
    %
      [varargout{1:nargout}] = casadiMEX(1366, self, varargin{:});
    end
    function varargout = copy(self,varargin)
    %COPY Get a deep copy of the Opti instance.
    %
    %  Opti = COPY(self)
    %
    %
    %The copy shares the symbols (so expressions in them stay valid for both) but
    %has its own constraints, values, initial guesses and solver state. Updating
    %the copy does not update the original.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.minimize(x^2);
    %  >> opti2 = opti.copy(); opti2.subject_to(x >= 2); fprintf('%d %d\\n', opti.ng, opti2.ng)
    %  0 1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1n
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2494
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L857-L859
    %
    %
      [varargout{1:nargout}] = casadiMEX(1367, self, varargin{:});
    end
    function varargout = update_user_dict(self,varargin)
    %UPDATE_USER_DICT 
    %
    %  UPDATE_USER_DICT(self, MX m, struct meta)
    %  UPDATE_USER_DICT(self, {MX} m, struct meta)
    %
    %
    %.......
    %
    %::
    %
    %  UPDATE_USER_DICT(self, MX m, struct meta)
    %
    %
    %
    %Add user data to a symbol or constraint.
    %
    %Merges ``meta`` into the dict attached to a variable, parameter, dual
    %variable (or every symbol of an expression) or to a constraint expression
    %passed to subject_to(). Opti itself stores a "stacktrace" entry there in
    %Python and MATLAB, which is what describe()/x_describe() print as "called
    %from".
    %
    %
    %
    %Parameters:
    %    m: Symbol, expression of symbols, or constraint expression
    %    meta: Dict entries to add (existing keys are overwritten)
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable();
    %  >> opti.update_user_dict(x, struct('name', 'speed', 'unit', 'm/s'));
    %  >> d = opti.user_dict(x); fprintf('%s %s %d\\n', d.name, d.unit, isfield(d, 'stacktrace'))
    %  speed m/s 1
    %  >> con = x >= 0; opti.subject_to(con); opti.update_user_dict(con, struct('name', 'nonneg'));
    %  >> d = opti.user_dict(con); disp(d.name)
    %  nonneg
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1o
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2551
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L483-L489
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  UPDATE_USER_DICT(self, {MX} m, struct meta)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1368, self, varargin{:});
    end
    function varargout = user_dict(self,varargin)
    %USER_DICT Get the user data of a symbol or constraint.
    %
    %  struct = USER_DICT(self, MX m)
    %
    %
    %
    %
    %Parameters:
    %    m: A single symbol or a constraint expression; other expressions raise an error
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); disp(fieldnames(opti.user_dict(x)))
    %  {'stacktrace'}
    %  >> try, opti.user_dict(x+1); catch e, disp(contains(e.message, 'Symbol expected')); end
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2597
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L496-L502
    %
    %
      [varargout{1:nargout}] = casadiMEX(1369, self, varargin{:});
    end
    function varargout = type_name(self,varargin)
    %TYPE_NAME Readable name of the class.
    %
    %  char = TYPE_NAME(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2600
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2600-L2600
    %
    %
      [varargout{1:nargout}] = casadiMEX(1370, self, varargin{:});
    end
    function varargout = disp(self,varargin)
    %DISP Print a summary of the instance.
    %
    %  std::ostream & = DISP(self, bool more)
    %
    %
    %Shows the instance number, the number of variables, parameters and
    %constraints that appear in the problem, whether the solver is up to date and
    %the last return status.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(2);
    %  >> opti.minimize(sumsqr(x)); opti.subject_to(x(1) >= 1); disp(opti)
    %  Opti {
    %    instance #...
    %    #variables: 1 (nx = 2)
    %    #parameters: 0 (np = 0)
    %    #constraints: 1 (ng = 1)
    %    CasADi solver needs updating.
    %  }
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mx
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2656
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L754-L774
    %
    %
      [varargout{1:nargout}] = casadiMEX(1371, self, varargin{:});
    end
    function varargout = str(self,varargin)
    %STR Get string representation.
    %
    %  char = STR(self, bool more)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2659
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L776-L780
    %
    %
      [varargout{1:nargout}] = casadiMEX(1372, self, varargin{:});
    end
    function varargout = callback_class(self,varargin)
    %CALLBACK_CLASS 
    %
    %  CALLBACK_CLASS(self)
    %  CALLBACK_CLASS(self, OptiCallback callback)
    %
    %
    %.......
    %
    %::
    %
    %  CALLBACK_CLASS(self)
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
    %  CALLBACK_CLASS(self, OptiCallback callback)
    %
    %
    %
    %Helper methods for callback()
    %
    %Do not use directly; use opti.callback(fh) in Python/MATLAB, which wraps a
    %callable in an OptiCallback and registers it here. The no-argument form
    %removes the callback.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1p
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2668
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L467-L473
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1373, self, varargin{:});
    end

      function out = variable(self, varargin)
        st = dbstack('-completenames',1);
        if length(st)>0
          meta = struct('stacktrace', {num2cell(st)});
        else
          meta = struct;
        end
        out = self.internal_variable(varargin{:});
        self.update_user_dict(out, meta);
      end
      function out = parameter(self, varargin)
        st = dbstack('-completenames',1);
        if length(st)>0
          meta = struct('stacktrace', {num2cell(st)});
        else
          meta = struct;
        end
        out = self.internal_parameter(varargin{:});
        self.update_user_dict(out, meta);
      end
      function [] = subject_to(self, varargin)
        if length(varargin)==0
          self.internal_subject_to();
          return;
        end
        st = dbstack('-completenames',1);
        if length(st)>0
          meta = struct('stacktrace', {num2cell(st)});
        else
          meta = struct;
        end
        self.internal_subject_to(varargin{:});
        self.update_user_dict(varargin{1}, meta);
      end
    
    function [] = callback(self, varargin)
      casadi.OptiCallbackHelper.callback_setup(self, varargin{:})
    end
      function self = Opti(varargin)
    %OPTI 
    %
    %  new_obj = OPTI(char problem_type)
    %
    %
      self@casadi.PrintableCommon(SwigRef.Null);
      self@casadi.SharedObject(SwigRef.Null);
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(1374, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1375, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
  end
end
