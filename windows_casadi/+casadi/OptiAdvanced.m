classdef  OptiAdvanced < casadi.Opti
    %OPTIADVANCED Opti with debugging and low-level access.
    %
    %
    %
    %Obtained through Opti::debug or Opti::advanced; it is a deep copy of the
    %Opti instance with the methods below added. No API stability is guaranteed
    %for these methods. Most of them bake the problem (flatten variables and
    %constraints) on the fly, so they also work on a copy that has not been
    %solved.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mz
    %
    %
    %
  methods
    function delete(self)
        if self.swigPtr
          casadiMEX(1406, self);
          self.SwigClear();
        end
    end
    function varargout = casadi_solver(self,varargin)
    %CASADI_SOLVER Get the underlying nlpsol/qpsol Function.
    %
    %  Function = CASADI_SOLVER(self)
    %
    %
    %The solver Function constructed at the last solve() (null before that). Its
    %inputs follow the nlpsol convention (x0, p, lbx, ubx, lbg, ubg, lam_x0,
    %lam_g0), and its get_function() gives access to the derivative functions. In
    %Python this is a read-only property.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(2);
    %  >> opti.minimize(sumsqr(x)); opti.subject_to(x(1) >= 1);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve(); S = opti.debug.casadi_solver();
    %  >> S.name(), S.class_name(), strjoin(cellstr(S.name_in()), ' ')
    %  solver
    %  IpoptInterface
    %  x0 p lbx ubx lbg ubg lam_x0 lam_g0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2n0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2850
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L504-L510
    %
    %
      [varargout{1:nargout}] = casadiMEX(1407, self, varargin{:});
    end
    function varargout = is_parametric(self,varargin)
    %IS_PARAMETRIC Check whether an expression depends on parameters only.
    %
    %  bool = IS_PARAMETRIC(self, MX expr)
    %
    %
    %True when no decision variable of this instance appears in ``expr``
    %(constants count as parametric).
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter();
    %  >> fprintf('%d %d\\n', opti.debug.is_parametric(2*p), opti.debug.is_parametric(x*p))
    %  1 0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2n1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2887
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L512-L518
    %
    %
      [varargout{1:nargout}] = casadiMEX(1408, self, varargin{:});
    end
    function varargout = symvar(self,varargin)
    %SYMVAR 
    %
    %  {MX} = SYMVAR(self)
    %  {MX} = SYMVAR(self, MX expr)
    %  {MX} = SYMVAR(self, MX expr, casadi::VariableType type)
    %
    %
    %.......
    %
    %::
    %
    %  SYMVAR(self)
    %
    %
    %
    %Get the symbols of this instance.
    %
    %Without argument: every symbol created so far (variables, parameters and the
    %dual variables of constraints), whether or not it appears in the problem.
    %With ``expr:`` the symbols of this instance that ``expr`` depends on,
    %optionally filtered by ``type``. The result is ordered by creation.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter(); y = opti.variable();
    %  >> sv = opti.debug.symvar(); disp(numel(sv)), disp(sv{2})
    %  3
    %  opti..._p_1
    %  >> sv = opti.debug.symvar(y*p + 1); disp(sv{1}), disp(sv{2})
    %  opti..._p_1
    %  opti..._x_2
    %  >> sv = opti.debug.symvar(y*p, OPTI_PAR); disp(numel(sv)), disp(sv{1})
    %  1
    %  opti..._p_1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1u
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2940
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L520-L526
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SYMVAR(self, MX expr)
    %  SYMVAR(self, MX expr, casadi::VariableType type)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1409, self, varargin{:});
    end
    function varargout = canon_expr(self,varargin)
    %CANON_EXPR Classify a constraint expression (for internal use only)
    %
    %  MetaCon = CANON_EXPR(self, MX expr)
    %
    %
    %Returns the MetaCon that subject_to() would store: the constraint type,
    %canonical expression and bounds.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable();
    %  >> c = opti.debug.canon_expr(0 <= x <= 1);
    %  >> c.type == OPTI_DOUBLE_INEQUALITY, c.lb, c.ub, c.canon
    %  1
    %  0
    %  1
    %  opti..._x_1
    %  >> c = opti.debug.canon_expr(x + 1); disp(c.type == OPTI_UNKNOWN)
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2n2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2989
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L544-L550
    %
    %
      [varargout{1:nargout}] = casadiMEX(1410, self, varargin{:});
    end
    function varargout = get_meta(self,varargin)
    %GET_META Get meta-data of symbol (for internal use only)
    %
    %  MetaVar = GET_META(self, MX m)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2992
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L552-L558
    %
    %
      [varargout{1:nargout}] = casadiMEX(1411, self, varargin{:});
    end
    function varargout = get_meta_con(self,varargin)
    %GET_META_CON Get meta-data of symbol (for internal use only)
    %
    %  MetaCon = GET_META_CON(self, MX m)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2995
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L560-L566
    %
    %
      [varargout{1:nargout}] = casadiMEX(1412, self, varargin{:});
    end
    function varargout = set_meta(self,varargin)
    %SET_META Set meta-data of an expression.
    %
    %  SET_META(self, MX m, MetaVar meta)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2998
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L568-L574
    %
    %
      [varargout{1:nargout}] = casadiMEX(1413, self, varargin{:});
    end
    function varargout = set_meta_con(self,varargin)
    %SET_META_CON Set meta-data of an expression.
    %
    %  SET_META_CON(self, MX m, MetaCon meta)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3001
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L576-L582
    %
    %
      [varargout{1:nargout}] = casadiMEX(1414, self, varargin{:});
    end
    function varargout = assert_active_symbol(self,varargin)
    %ASSERT_ACTIVE_SYMBOL Raise an error unless ``m`` is a symbol of this instance that appears in the
    %
    %  ASSERT_ACTIVE_SYMBOL(self, MX m)
    %
    %problem.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3004
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L585-L591
    %
    %
      [varargout{1:nargout}] = casadiMEX(1415, self, varargin{:});
    end
    function varargout = active_symvar(self,varargin)
    %ACTIVE_SYMVAR Get the symbols of a given type that appear in the problem.
    %
    %  {MX} = ACTIVE_SYMVAR(self, casadi::VariableType type)
    %
    %
    %Empty before the problem has been baked (solve, or any method that bakes).
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); y = opti.variable(); opti.minimize(x^2);
    %  >> d = opti.debug; disp(isempty(d.active_symvar(OPTI_VAR)))
    %  1
    %  >> d.bake(); a = d.active_symvar(OPTI_VAR); v = d.active_values(OPTI_VAR);
    %  >> a{1}, v{1}
    %  opti..._x_1
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2n3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3053
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L593-L599
    %
    %
      [varargout{1:nargout}] = casadiMEX(1416, self, varargin{:});
    end
    function varargout = active_values(self,varargin)
    %ACTIVE_VALUES Initial guesses (or parameter values) of the symbols returned by
    %
    %  {DM} = ACTIVE_VALUES(self, casadi::VariableType type)
    %
    %active_symvar.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3055
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L601-L607
    %
    %
      [varargout{1:nargout}] = casadiMEX(1417, self, varargin{:});
    end
    function varargout = x_lookup(self,varargin)
    %X_LOOKUP Get the variable that owns entry i of the flattened x vector.
    %
    %  MX = X_LOOKUP(self, index i)
    %
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(2); y = opti.variable();
    %  >> opti.minimize(sumsqr(x) + y^2);
    %  >> opti.debug.x_lookup(2), opti.debug.x_lookup(3)
    %  opti..._x_1
    %  opti..._x_2
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2n4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3093
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L609-L615
    %
    %
      [varargout{1:nargout}] = casadiMEX(1418, self, varargin{:});
    end
    function varargout = g_lookup(self,varargin)
    %G_LOOKUP Get the constraint expression that owns row i of g.
    %
    %  MX = G_LOOKUP(self, index i)
    %
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(2);
    %  >> opti.subject_to(x >= 0); opti.subject_to(x(1) + x(2) == 1);
    %  >> opti.debug.g_lookup(3)
    %  (1==(opti..._x_1[0]+opti..._x_1[1]))
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2n5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3128
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L641-L647
    %
    %
      [varargout{1:nargout}] = casadiMEX(1419, self, varargin{:});
    end
    function varargout = g_index_reduce_g(self,varargin)
    %G_INDEX_REDUCE_G Row of the reduced g for row i of g when "detect_simple_bounds" is active
    %
    %  int = G_INDEX_REDUCE_G(self, index i)
    %
    %(-1 if moved)
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3131
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L617-L623
    %
    %
      [varargout{1:nargout}] = casadiMEX(1420, self, varargin{:});
    end
    function varargout = g_index_reduce_x(self,varargin)
    %G_INDEX_REDUCE_X Index into x when row i of g was reduced to a simple bound (-1 otherwise)
    %
    %  int = G_INDEX_REDUCE_X(self, index i)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3133
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L625-L631
    %
    %
      [varargout{1:nargout}] = casadiMEX(1421, self, varargin{:});
    end
    function varargout = g_index_unreduce_g(self,varargin)
    %G_INDEX_UNREDUCE_G Row of g for row i of the reduced g.
    %
    %  int = G_INDEX_UNREDUCE_G(self, index i)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3135
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L633-L639
    %
    %
      [varargout{1:nargout}] = casadiMEX(1422, self, varargin{:});
    end
    function varargout = x_describe(self,varargin)
    %X_DESCRIBE Describe entry i of the flattened x vector.
    %
    %  char = X_DESCRIBE(self, index i, struct opts)
    %
    %
    %Human-readable description of the variable owning xi , plus the position
    %inside the variable. Use it to trace NaN/Inf reports of a solver back to the
    %source.
    %
    %
    %
    %Parameters:
    %    opts: "max_stacktrace_depth" (default 1)
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(3); opti.minimize(sumsqr(x));
    %  >> opti.debug.x_describe(3)
    %  Opti decision variable 'opti..._x_1' of shape 3x1, called from ...
    %  At nonzero 3.
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2n6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3177
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L649-L655
    %
    %
      [varargout{1:nargout}] = casadiMEX(1423, self, varargin{:});
    end
    function varargout = g_describe(self,varargin)
    %G_DESCRIBE Describe row i of the constraint vector g.
    %
    %  char = G_DESCRIBE(self, index i, struct opts)
    %
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(3); opti.subject_to(x >= 0);
    %  >> opti.debug.g_describe(2)
    %  Opti constraint of shape 3x1, called from ...
    %  At nonzero 2, part 0.
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2n7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3212
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L656-L662
    %
    %
      [varargout{1:nargout}] = casadiMEX(1424, self, varargin{:});
    end
    function varargout = describe(self,varargin)
    %DESCRIBE Describe an expression in terms of this instance.
    %
    %  char = DESCRIBE(self, MX x, index indent, struct opts)
    %
    %
    %For a symbol: its kind, name, shape and origin, or a note that it belongs to
    %another Opti instance or was declared outside of Opti. For a constraint: its
    %shape and origin. For another expression: the symbols it depends on.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter();
    %  >> opti.debug.describe(MX.sym('w'))
    %  MX symbol 'w' of shape 1x1, declared outside of Opti.
    %  >> opti.debug.describe(x*p)
    %  General expression, dependent on 2 symbols:
    %    Opti decision variable 'opti..._x_1' of shape 1x1, called from ...
    %    Opti parameter 'opti..._p_1' of shape 1x1, called from ...
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2n8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3260
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L663-L669
    %
    %
      [varargout{1:nargout}] = casadiMEX(1425, self, varargin{:});
    end
    function varargout = show_infeasibilities(self,varargin)
    %SHOW_INFEASIBILITIES Print the constraints violated at the latest iterate.
    %
    %  SHOW_INFEASIBILITIES(self, double tol, struct opts)
    %
    %
    %For every row of g whose violation max(g-ubg, lbg-g) is at least ``tol``,
    %prints the bounds, the value, the violation and the description of the
    %constraint (also in scaled units when scaling is active). Requires a solve;
    %typically called after an infeasible solve through opti.debug.
    %
    %
    %
    %Parameters:
    %    tol: Violation threshold (default 0, which also lists rounding-level violations)
    %    opts: Passed to g_describe
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.minimize(x^2);
    %  >> opti.subject_to(x >= 1); opti.subject_to(x <= -1);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> try, opti.solve(); catch e, end
    %  >> opti.debug.show_infeasibilities(1e-6)
    %  Violated constraints (tol 1e-06), in order of declaration:
    %  ------- i = 1/2 ------
    %  1 <= ... <= inf (viol ...)
    %  Opti constraint of shape 1x1, called from ...
    %  ------- i = 2/2 ------
    %  -inf <= ... <= -1 (viol ...)
    %  Opti constraint of shape 1x1, called from ...
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2n9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3337
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L671-L677
    %
    %
      [varargout{1:nargout}] = casadiMEX(1426, self, varargin{:});
    end
    function varargout = solve_prepare(self,varargin)
    %SOLVE_PREPARE Prepare the solver arguments (first half of solve)
    %
    %  SOLVE_PREPARE(self)
    %
    %
    %Checks the constraints and parameter values and fills arg() with x0, p,
    %lam_g0, lbg and ubg. solve_actual() then runs the solver on such a dict, and
    %res() stores its result so that value() works. Together they allow custom
    %solver invocations.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter();
    %  >> opti.minimize((x-p)^2); opti.subject_to(x <= 1); opti.set_value(p, 3);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve(); d = opti.debug; d.solve_prepare();
    %  >> a = d.arg(); disp(fieldnames(a)'), disp(a.lbg), disp(a.ubg), disp(a.x0)
    %  {'lam_g0'} {'lbg'} {'p'} {'ubg'} {'x0'}
    %  -inf
    %  1
    %  0
    %  >> r = d.solve_actual(d.arg()); d.res(r);
    %  >> d.value(x), sort(fieldnames(d.res()))'
    %  1
    %  {'f'} {'g'} {'lam_g'} {'lam_p'} {'lam_x'} {'x'}
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2na
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3411
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L679-L685
    %
    %
      [varargout{1:nargout}] = casadiMEX(1427, self, varargin{:});
    end
    function varargout = solve_actual(self,varargin)
    %SOLVE_ACTUAL Run the solver on an argument dict (see solve_prepare)
    %
    %  struct:DM = SOLVE_ACTUAL(self, struct:DM args)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3413
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L686-L692
    %
    %
      [varargout{1:nargout}] = casadiMEX(1428, self, varargin{:});
    end
    function varargout = arg(self,varargin)
    %ARG Solver arguments prepared by solve_prepare (x0, p, lam_g0, lbg, ubg)
    %
    %  struct:DM = ARG(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3416
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L694-L700
    %
    %
      [varargout{1:nargout}] = casadiMEX(1429, self, varargin{:});
    end
    function varargout = res(self,varargin)
    %RES Result dict of the latest solve (x, f, g, lam_x, lam_g, lam_p)
    %
    %  struct:DM = RES(self)
    %  RES(self, struct:DM res)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3420
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L711-L717
    %
    %
    %.......
    %
    %::
    %
    %  RES(self)
    %
    %
    %
    %Result dict of the latest solve (x, f, g, lam_x, lam_g, lam_p)
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3420
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L711-L717
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  RES(self, struct:DM res)
    %
    %
    %
    %Store a solver result dict as the latest values (marks the instance solved)
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3418
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L703-L709
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1430, self, varargin{:});
    end
    function varargout = constraints(self,varargin)
    %CONSTRAINTS Get the constraint expressions as passed to subject_to.
    %
    %  {MX} = CONSTRAINTS(self)
    %
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable();
    %  >> opti.subject_to(x >= 0); opti.subject_to(1 <= x^2 <= 4);
    %  >> c = opti.debug.constraints(); disp(c{1}), disp(c{2})
    %  (0<=opti..._x_1)
    %  ((1<=sq(opti..._x_1))<=4)
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3456
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L719-L725
    %
    %
      [varargout{1:nargout}] = casadiMEX(1431, self, varargin{:});
    end
    function varargout = objective(self,varargin)
    %OBJECTIVE Objective expression; same as f()
    %
    %  MX = OBJECTIVE(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3458
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L726-L728
    %
    %
      [varargout{1:nargout}] = casadiMEX(1432, self, varargin{:});
    end
    function varargout = baked_copy(self,varargin)
    %BAKED_COPY Copy of the instance with the problem baked (see bake)
    %
    %  OptiAdvanced = BAKED_COPY(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3461
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L730-L736
    %
    %
      [varargout{1:nargout}] = casadiMEX(1433, self, varargin{:});
    end
    function varargout = assert_empty(self,varargin)
    %ASSERT_EMPTY Raise an error if an objective or constraints are present.
    %
    %  ASSERT_EMPTY(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3464
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L738-L744
    %
    %
      [varargout{1:nargout}] = casadiMEX(1434, self, varargin{:});
    end
    function varargout = bake(self,varargin)
    %BAKE Fix the structure of the optimization problem.
    %
    %  BAKE(self)
    %
    %
    %Flattens the active variables, parameters and constraints into the x, p, g,
    %lbg and ubg vectors and builds the bounds function. Called automatically by
    %solve() and the accessors; raises an error when neither an objective nor a
    %constraint is set.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3474
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L782-L788
    %
    %
      [varargout{1:nargout}] = casadiMEX(1435, self, varargin{:});
    end
    function v = problem_dirty_(self)
      v = casadiMEX(1436, self);
    end
    function varargout = mark_problem_dirty(self,varargin)
    %MARK_PROBLEM_DIRTY Flag that the problem structure changed since the last bake.
    %
    %  MARK_PROBLEM_DIRTY(self, bool flag)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3478
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L790-L796
    %
    %
      [varargout{1:nargout}] = casadiMEX(1437, self, varargin{:});
    end
    function varargout = problem_dirty(self,varargin)
    %PROBLEM_DIRTY True when the problem must be baked again before solving.
    %
    %  bool = PROBLEM_DIRTY(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3480
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L797-L803
    %
    %
      [varargout{1:nargout}] = casadiMEX(1438, self, varargin{:});
    end
    function v = solver_dirty_(self)
      v = casadiMEX(1439, self);
    end
    function varargout = mark_solver_dirty(self,varargin)
    %MARK_SOLVER_DIRTY Flag that the solver must be reconstructed (solver() was called)
    %
    %  MARK_SOLVER_DIRTY(self, bool flag)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3484
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L805-L811
    %
    %
      [varargout{1:nargout}] = casadiMEX(1440, self, varargin{:});
    end
    function varargout = solver_dirty(self,varargin)
    %SOLVER_DIRTY True when the solver must be reconstructed.
    %
    %  bool = SOLVER_DIRTY(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3486
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L812-L818
    %
    %
      [varargout{1:nargout}] = casadiMEX(1441, self, varargin{:});
    end
    function v = solved_(self)
      v = casadiMEX(1442, self);
    end
    function varargout = mark_solved(self,varargin)
    %MARK_SOLVED Set or clear the solved state.
    %
    %  MARK_SOLVED(self, bool flag)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3490
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L820-L826
    %
    %
      [varargout{1:nargout}] = casadiMEX(1443, self, varargin{:});
    end
    function varargout = solved(self,varargin)
    %SOLVED True when a solver result is available for value()
    %
    %  bool = SOLVED(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3492
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L828-L834
    %
    %
      [varargout{1:nargout}] = casadiMEX(1444, self, varargin{:});
    end
    function varargout = assert_solved(self,varargin)
    %ASSERT_SOLVED Raise an error unless solved()
    %
    %  ASSERT_SOLVED(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3495
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L836-L842
    %
    %
      [varargout{1:nargout}] = casadiMEX(1445, self, varargin{:});
    end
    function varargout = assert_baked(self,varargin)
    %ASSERT_BAKED Raise an error when the problem is dirty.
    %
    %  ASSERT_BAKED(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3497
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L843-L849
    %
    %
      [varargout{1:nargout}] = casadiMEX(1446, self, varargin{:});
    end
    function varargout = instance_number(self,varargin)
    %INSTANCE_NUMBER Sequence number of this Opti instance in the process; prefixes the symbol
    %
    %  int = INSTANCE_NUMBER(self)
    %
    %names.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3500
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L746-L752
    %
    %
      [varargout{1:nargout}] = casadiMEX(1447, self, varargin{:});
    end

    function varargout = solver(self, varargin)
      if isempty(varargin)
        warning('casadi:deprecated', ...
          'OptiAdvanced.solver() is deprecated, use casadi_solver() instead.');
        [varargout{1:nargout}] = self.casadi_solver();
      else
        [varargout{1:nargout}] = solver@casadi.Opti(self, varargin{:});
      end
    end
      function self = OptiAdvanced(varargin)
    %OPTIADVANCED 
    %
    %  new_obj = OPTIADVANCED(Opti x)
    %
    %
      self@casadi.Opti(SwigRef.Null);
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(1448, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
  end
  methods(Static)
  end
end
