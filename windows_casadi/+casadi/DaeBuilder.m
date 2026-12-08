classdef  DaeBuilder < casadi.SharedObject & casadi.PrintableCommon & SwigRef
    %DAEBUILDER A symbolic representation of a differential-algebraic equations model.
    %
    %
    %
    %A DaeBuilder holds a list of uniquely named model variables with FMI-style
    %meta data (causality, variability, type, start value, bounds, unit, ...)
    %together with the model equations. The model is either built symbolically
    %with ``add``, ``eq``, ``when`` and friends, or imported from an FMU /
    %``modelDescription.xml`` (constructor with a path,
    %``load_fmi_description``). Numerical evaluation goes through the function
    %factory ``create``, which returns differentiable Function objects.
    %
    %Every variable belongs to at most one CasADi category, derived from its
    %causality, variability and defining equation:
    %
    %Variables:
    %==========
    %
    %
    %
    %
    %
    %::
    %
    %  t:      independent variable (usually time)
    %  c:      constants
    %  p:      parameters
    %  d:      dependent parameters (time independent)
    %  u:      controls
    %  w:      dependent variables  (time dependent)
    %  x:      differential states
    %  z:      algebraic variables
    %  q:      quadrature states
    %  y:      outputs
    %  
    %
    %
    %
    %Equations:
    %==========
    %
    %
    %
    %
    %
    %::
    %
    %  differential equations: \\dot{x} ==  ode(...)
    %  algebraic equations:          0 ==  alg(...)
    %  quadrature equations:   \\dot{q} == quad(...)
    %  dependent parameters:         d == ddef(d_prev,p)
    %  dependent variables:          w == wdef(w_prev,x,z,u,p,t)
    %  output equations:             y == ydef(...)
    %  initial equations:     init_lhs == init_rhs(...)
    %  events:      when when_cond < 0: when_lhs := when_rhs
    %  
    %
    %
    %
    %The category names (``"x"``, ``"ode"``, ...) are the strings accepted by
    %``all``, ``inputs``, ``outputs``, ``create`` and the other category-based
    %members. Internal helper variables (named ``der(x)``, ``__alg__0``,
    %``__assign__..``, ``__when__0``, ...) are created as equations are added;
    %they show up in ``all()``.
    %
    %::
    %
    %  >> dae = DaeBuilder('rocket');
    %  >> a = dae.add('a', 'parameter', 'tunable'); u = dae.add('u', 'input');
    %  >> h = dae.add('h', struct('start', 0)); v = dae.add('v', struct('start', 0, 'unit', 'm/s'));
    %  >> m = dae.add('m', struct('start', 1));
    %  >> dae.eq(dae.der(h), v); dae.eq(dae.der(v), (u - a*v^2)/m - 9.81); dae.eq(dae.der(m), -u^2);
    %  >> dae.x()
    %  h
    %  v
    %  m
    %  >> dae.u(), dae.p()
    %  u
    %  a
    %  >> f = dae.create('f', {'x', 'u', 'p'}, {'ode'}); disp(f)
    %  f:(x[3],u,p)->(ode[3]) MXFunction
    %  >> f([0; 0; 1], 1, 0.5)
    %  [0, -8.81, -1]
    %  
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_5c
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function varargout = type_name(self,varargin)
    %TYPE_NAME Readable name of the class.
    %
    %  char = TYPE_NAME(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L151
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L151-L151
    %
    %
      [varargout{1:nargout}] = casadiMEX(1118, self, varargin{:});
    end
    function varargout = name(self,varargin)
    %NAME Name of instance.
    %
    %  char = NAME(self)
    %
    %
    %::
    %
    %  >> dae = DaeBuilder('rocket');
    %  >> dae.name()
    %  rocket
    %  >> dae.create()
    %  rocket_dae:(t[0],x[0],z[0],p[0],u[0])->(ode[0],alg[0],quad[0],zero[0]) MXFunction
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_5d
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L279
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L59-L61
    %
    %
      [varargout{1:nargout}] = casadiMEX(1119, self, varargin{:});
    end
    function varargout = time(self,varargin)
    %TIME Expression for independent variable (usually time)
    %
    %  MX = TIME(self)
    %
    %
    %Only available when an independent variable has been declared explicitly
    %with ``add(name, "independent")`` or imported from the model description;
    %otherwise an error is raised. Without an explicit declaration a hidden
    %variable named ``"time"`` exists in ``all()`` but is not categorized as
    %``t``.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); t = dae.add('t', 'independent'); x = dae.add('x');
    %  >> dae.time(), dae.has_t(), dae.t_new()
    %  t
    %  1
    %  t
    %  >> dae = DaeBuilder('m'); x = dae.add('x');
    %  >> dae.all(), dae.has_t(), isempty(dae.t_new())
    %  time
    %  x
    %  0
    %  1
    %  >> try, dae.time(); catch e, disp(contains(e.message, 'No explicit time variable')); end
    %  1
    %  
    %
    %See also: has_t, t_new
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2by
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L350
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L63-L71
    %
    %
      [varargout{1:nargout}] = casadiMEX(1120, self, varargin{:});
    end
    function varargout = t_new(self,varargin)
    %T_NEW Independent variable (usually time)
    %
    %  {char} = T_NEW(self)
    %
    %
    %Name of the independent variable as a list: empty when none has been
    %declared, otherwise a single name. Equivalent to ``all("t")``.
    %
    %
    %
    %See also: time, has_t
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2bz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L360
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L360-L360
    %
    %
      [varargout{1:nargout}] = casadiMEX(1121, self, varargin{:});
    end
    function varargout = x(self,varargin)
    %X Differential states.
    %
    %  {char} = X(self)
    %
    %
    %Names of the variables of category ``x``, in category order. Equivalent to
    %``all("x")``. A continuous variable becomes a differential state once its
    %time derivative is given a defining equation with ``eq``; it is an algebraic
    %variable ``z`` before that.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); y = dae.add('y');
    %  >> isempty(dae.x()), dae.z()
    %  1
    %  x
    %  y
    %  >> dae.eq(dae.der(x), -y);
    %  >> dae.x(), dae.z(), dae.nx()
    %  x
    %  y
    %  1
    %  
    %
    %See also: z, q, nx, all, inputs
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_5f
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L412
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L412-L412
    %
    %
      [varargout{1:nargout}] = casadiMEX(1122, self, varargin{:});
    end
    function varargout = y(self,varargin)
    %Y Outputs.
    %
    %  {char} = Y(self)
    %
    %
    %Names of the variables with causality ``"output"``, in category order.
    %Equivalent to ``all("y")``. Outputs are also members of another category
    %(``x``, ``w``, ``z``, ...); ``outputs("y")`` gives their expressions.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x', 'output'); y = dae.add('y', 'output');
    %  >> w = dae.add('w');
    %  >> dae.eq(dae.der(x), -w); dae.eq(w, x^2); dae.eq(y, 2*x);
    %  >> dae.y()
    %  x
    %  y
    %  >> dae.x(), dae.w()
    %  x
    %  der(x)
    %  w
    %  y
    %  >> cellfun(@disp, dae.outputs('y'))
    %  x
    %  y
    %  >> dae.set_causality('y', 'local');
    %  >> dae.y(), dae.ny()
    %  x
    %  1
    %  
    %
    %See also: set_causality, set_all, ny, outputs
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2fu
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L486
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L486-L486
    %
    %
      [varargout{1:nargout}] = casadiMEX(1123, self, varargin{:});
    end
    function varargout = z(self,varargin)
    %Z Algebraic variables.
    %
    %  {char} = Z(self)
    %
    %
    %Names of the variables of category ``z``, in category order. Equivalent to
    %``all("z")``. Every continuous ``local`` or ``output`` variable starts in
    %this category and leaves it when it gets a defining equation (``w``) or an
    %equation for its derivative (``x``).
    %
    %
    %
    %See also: x, w, nz, eq
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2fv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L497
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L497-L497
    %
    %
      [varargout{1:nargout}] = casadiMEX(1124, self, varargin{:});
    end
    function varargout = q(self,varargin)
    %Q Quadrature states.
    %
    %  {char} = Q(self)
    %
    %
    %Names of the variables of category ``q``: differential states that do not
    %appear in any right-hand side. Equivalent to ``all("q")``. A state is only
    %placed here by ``set_category(name, "q")`` or automatically with the
    %constructor option ``"detect_quad"``.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); q = dae.add('q');
    %  >> dae.eq(dae.der(x), -x); dae.eq(dae.der(q), x^2);
    %  >> dae.x(), isempty(dae.q())
    %  x
    %  q
    %  1
    %  >> dae.set_category('q', 'q');
    %  >> disp(dae.x()), disp(dae.q()), cellfun(@disp, dae.outputs('quad'))
    %  x
    %  q
    %  sq(x)
    %  
    %
    %See also: set_category, x, nq
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2fw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L555
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L555-L555
    %
    %
      [varargout{1:nargout}] = casadiMEX(1125, self, varargin{:});
    end
    function varargout = inputs(self,varargin)
    %INPUTS Input expressions for a specific category.
    %
    %  {MX} = INPUTS(self, char cat)
    %
    %
    %The symbolic expressions of the variables of an input category, in category
    %order.
    %
    %
    %
    %Parameters:
    %    cat: One of ``"t"``, ``"c"``, ``"p"``, ``"d"``, ``"w"``, ``"u"``, ``"x"``, ``"z"``, ``"q"``; an output category such as ``"ode"`` is an error
    %
    %
    %
    %Returns:
    %    List of (column vector) expressions, one per variable; empty when the category is empty
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); z = dae.add('z'); u = dae.add('u', 'input');
    %  >> dae.eq(dae.der(x), -x + z*u); dae.eq(0, x - 2*z);
    %  >> cellfun(@disp, dae.inputs('x')), cellfun(@disp, dae.inputs('z'))
    %  x
    %  z
    %  >> cellfun(@disp, dae.inputs('u')), disp(numel(dae.inputs('p')))
    %  u
    %  0
    %  >> try, dae.inputs('ode'); catch e, disp(contains(e.message, 'not an input category')); end
    %  1
    %  
    %
    %See also: outputs, var, all
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2fx
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L621
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L73-L80
    %
    %
      [varargout{1:nargout}] = casadiMEX(1126, self, varargin{:});
    end
    function varargout = ode(self,varargin)
    %ODE [DEPRECATED] Replaced with outputs("ode")
    %
    %  {MX} = ODE(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L692
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L692-L692
    %
    %
      [varargout{1:nargout}] = casadiMEX(1127, self, varargin{:});
    end
    function varargout = alg(self,varargin)
    %ALG [DEPRECATED] Replaced with outputs("alg")
    %
    %  {MX} = ALG(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L695
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L695-L695
    %
    %
      [varargout{1:nargout}] = casadiMEX(1128, self, varargin{:});
    end
    function varargout = quad(self,varargin)
    %QUAD [DEPRECATED] Replaced with outputs("quad")
    %
    %  {MX} = QUAD(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L698
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L698-L698
    %
    %
      [varargout{1:nargout}] = casadiMEX(1129, self, varargin{:});
    end
    function varargout = zero(self,varargin)
    %ZERO [DEPRECATED] Replaced with outputs("zero")
    %
    %  {MX} = ZERO(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L701
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L701-L701
    %
    %
      [varargout{1:nargout}] = casadiMEX(1130, self, varargin{:});
    end
    function varargout = ydef(self,varargin)
    %YDEF [DEPRECATED] Replaced with outputs("y")
    %
    %  {MX} = YDEF(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L704
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L704-L704
    %
    %
      [varargout{1:nargout}] = casadiMEX(1131, self, varargin{:});
    end
    function varargout = set_y(self,varargin)
    %SET_Y [DEPRECATED] Replaced with set_all("y", name)
    %
    %  SET_Y(self, {char} name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L707
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L707-L707
    %
    %
      [varargout{1:nargout}] = casadiMEX(1132, self, varargin{:});
    end
    function varargout = u(self,varargin)
    %U Free controls.
    %
    %  {char} = U(self)
    %
    %
    %Names of the variables of category ``u`` (causality ``"input"``), in
    %category order. Equivalent to ``all("u")``.
    %
    %
    %
    %See also: p, nu, set_category
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_5n
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L718
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L718-L718
    %
    %
      [varargout{1:nargout}] = casadiMEX(1133, self, varargin{:});
    end
    function varargout = p(self,varargin)
    %P Parameters.
    %
    %  {char} = P(self)
    %
    %
    %Names of the variables of category ``p`` (causality ``"parameter"``,
    %variability ``"tunable"``, floating-point type), in category order.
    %Equivalent to ``all("p")``.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); p = dae.add('p', 'parameter', 'tunable');
    %  >> c = dae.add('c', 'parameter', 'fixed'); u = dae.add('u', 'input');
    %  >> dae.p(), dae.c(), dae.u()
    %  p
    %  c
    %  u
    %  
    %
    %See also: c, u, np, set_variability
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_5o
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L761
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L761-L761
    %
    %
      [varargout{1:nargout}] = casadiMEX(1134, self, varargin{:});
    end
    function varargout = c(self,varargin)
    %C Named constants.
    %
    %  {char} = C(self)
    %
    %
    %Names of the variables of category ``c`` (fixed parameters and constants),
    %in category order. Equivalent to ``all("c")``. Constants are never
    %function inputs: ``create`` substitutes their current value, see ``set``.
    %
    %
    %
    %See also: p, cdef, set, nc
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_5p
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L772
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L772-L772
    %
    %
      [varargout{1:nargout}] = casadiMEX(1135, self, varargin{:});
    end
    function varargout = cdef(self,varargin)
    %CDEF Definitions of named constants.
    %
    %  {MX} = CDEF(self)
    %
    %
    %The binding expressions of the constants ``c``, one per entry of ``c()``.
    %Only constants that have a binding equation (imported from a symbolic model
    %description) are supported; a constant without one raises an error.
    %
    %
    %
    %See also: c, ddef, wdef
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_5q
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L783
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L91-L98
    %
    %
      [varargout{1:nargout}] = casadiMEX(1136, self, varargin{:});
    end
    function varargout = d(self,varargin)
    %D Dependent parameters.
    %
    %  {char} = D(self)
    %
    %
    %Names of the variables of category ``d`` (causality
    %``"calculatedParameter"``, or ``"local"`` with
    %``"fixed"``/``"tunable"`` variability), in category order. Equivalent to
    %``all("d")``. They are defined by binding equations and are calculated by
    %``dependent_fun``.
    %
    %
    %
    %See also: ddef, dependent_fun, nd
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_5r
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L795
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L795-L795
    %
    %
      [varargout{1:nargout}] = casadiMEX(1137, self, varargin{:});
    end
    function varargout = ddef(self,varargin)
    %DDEF Definitions of dependent parameters.
    %
    %  {MX} = DDEF(self)
    %
    %
    %The binding expressions of the dependent parameters, one per entry of
    %``d()``. Interdependencies are allowed but must be non-cyclic (see
    %``sort``). Equivalent to ``outputs("ddef")``. A dependent parameter
    %without a binding equation raises an error.
    %
    %
    %
    %See also: d, wdef, sort, eliminate
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_5s
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L806
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L100-L107
    %
    %
      [varargout{1:nargout}] = casadiMEX(1138, self, varargin{:});
    end
    function varargout = w(self,varargin)
    %W Dependent variables.
    %
    %  {char} = W(self)
    %
    %
    %Names of the variables of category ``w``, in category order. Equivalent to
    %``all("w")``. A variable becomes dependent when it is the left-hand side
    %of an explicit equation ``eq(v, expr)``; the derivative variables ``der(x)``
    %of the states are dependent variables too.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); w = dae.add('w');
    %  >> dae.eq(w, sin(x)); dae.eq(dae.der(x), -w);
    %  >> dae.w()
    %  w
    %  der(x)
    %  >> cellfun(@disp, dae.wdef())
    %  sin(x)
    %  (-w)
    %  
    %
    %See also: wdef, dependent_fun, eliminate, nw
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_5t
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L863
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L863-L863
    %
    %
      [varargout{1:nargout}] = casadiMEX(1139, self, varargin{:});
    end
    function varargout = wdef(self,varargin)
    %WDEF Dependent variables and corresponding definitions.
    %
    %  {MX} = WDEF(self)
    %
    %
    %The binding expressions of the dependent variables, one per entry of
    %``w()``. Interdependencies are allowed but must be non-cyclic (see
    %``sort``). Equivalent to ``outputs("wdef")``.
    %
    %
    %
    %See also: w, ddef, sort, eliminate
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_5u
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L874
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L109-L116
    %
    %
      [varargout{1:nargout}] = casadiMEX(1140, self, varargin{:});
    end
    function varargout = init_lhs(self,varargin)
    %INIT_LHS Initial conditions, left-hand-side.
    %
    %  {MX} = INIT_LHS(self)
    %
    %
    %The variable expressions that have an initial equation, in the order the
    %equations were set with ``set_init``; ``init_rhs()`` holds the matching
    %right-hand sides.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); p = dae.add('p', 'parameter', 'tunable');
    %  >> dae.eq(dae.der(x), -x); dae.set_init('x', 2*p);
    %  >> cellfun(@disp, dae.init_lhs()), cellfun(@disp, dae.init_rhs())
    %  x
    %  (2.*p)
    %  
    %
    %See also: init_rhs, set_init
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2b1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L917
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L118-L120
    %
    %
      [varargout{1:nargout}] = casadiMEX(1141, self, varargin{:});
    end
    function varargout = init_rhs(self,varargin)
    %INIT_RHS Initial conditions, right-hand-side.
    %
    %  {MX} = INIT_RHS(self)
    %
    %
    %The right-hand sides of the initial equations, matching ``init_lhs()``.
    %
    %
    %
    %See also: init_lhs, set_init
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2b2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L926
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L122-L124
    %
    %
      [varargout{1:nargout}] = casadiMEX(1142, self, varargin{:});
    end
    function varargout = outputs(self,varargin)
    %OUTPUTS [DEPRECATED] Renamed "y"
    %
    %  {char} = OUTPUTS(self)
    %  {MX} = OUTPUTS(self, char cat)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L930
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L930-L930
    %
    %
    %.......
    %
    %::
    %
    %  OUTPUTS(self)
    %
    %
    %
    %[DEPRECATED] Renamed "y"
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L930
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L930-L930
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  OUTPUTS(self, char cat)
    %
    %
    %
    %Output expressions for a specific category.
    %
    %The defining expressions of an equation category, in the order of the
    %corresponding input category: ``"ode"`` (right-hand sides of the states
    %``x``), ``"alg"`` (residuals), ``"quad"`` (right-hand sides of ``q``),
    %``"zero"`` (zero-crossing functions of the when equations), ``"ddef"``
    %and ``"wdef"`` (binding expressions of ``d`` and ``w``), ``"y"``
    %(expressions of the outputs).
    %
    %
    %
    %Parameters:
    %    cat: One of the output categories above; an input category is an error
    %
    %
    %
    %Returns:
    %    List of expressions, empty when the category is empty
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); z = dae.add('z'); u = dae.add('u', 'input');
    %  >> dae.eq(dae.der(x), -x + z*u); dae.eq(0, x - 2*z);
    %  >> cellfun(@disp, dae.outputs('ode')), cellfun(@disp, dae.outputs('alg'))
    %  ((z*u)-x)
    %  (-(x-(2.*z)))
    %  >> numel(dae.outputs('y'))
    %  0
    %  >> try, dae.outputs('x'); catch e, disp(contains(e.message, 'No input category')); end
    %  1
    %  
    %
    %See also: inputs, wdef, ddef, create
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2fy
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L688
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L82-L89
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1143, self, varargin{:});
    end
    function varargout = derivatives(self,varargin)
    %DERIVATIVES [DEPRECATED] Renamed "der"
    %
    %  {char} = DERIVATIVES(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L933
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L933-L933
    %
    %
      [varargout{1:nargout}] = casadiMEX(1144, self, varargin{:});
    end
    function varargout = initial_unknowns(self,varargin)
    %INITIAL_UNKNOWNS Model structure: initial unknowns.
    %
    %  {char} = INITIAL_UNKNOWNS(self)
    %
    %
    %Names of the variables listed under ``InitialUnknowns`` in the model
    %structure of an imported model description. Empty for a symbolically
    %constructed model.
    %
    %
    %
    %See also: load_fmi_description, der
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_63
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L944
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L135-L142
    %
    %
      [varargout{1:nargout}] = casadiMEX(1145, self, varargin{:});
    end
    function varargout = has_t(self,varargin)
    %HAS_T Is there a time variable?
    %
    %  bool = HAS_T(self)
    %
    %
    %True when an independent variable has been declared explicitly (or
    %imported), i.e. when ``t_new()`` is non-empty.
    %
    %
    %
    %See also: time, t_new
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_64
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L957
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L144-L151
    %
    %
      [varargout{1:nargout}] = casadiMEX(1146, self, varargin{:});
    end
    function varargout = nx(self,varargin)
    %NX Differential states.
    %
    %  int = NX(self)
    %
    %
    %Number of variables of category ``x``, i.e. the length of ``x()``. Vector-
    %valued variables count once.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); pos = dae.add('pos', struct('dimension', 3));
    %  >> dae.eq(dae.der(pos), -pos);
    %  >> dae.nx(), dae.create()
    %  1
    %  m_dae:(t[0],x[3],z[0],p[0],u[0])->(ode[3],alg[0],quad[0],zero[0]) MXFunction
    %  
    %
    %See also: x
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_65
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L997
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L153-L155
    %
    %
      [varargout{1:nargout}] = casadiMEX(1147, self, varargin{:});
    end
    function varargout = nz(self,varargin)
    %NZ Algebraic variables.
    %
    %  int = NZ(self)
    %
    %
    %Number of variables of category ``z``, i.e. the length of ``z()``.
    %
    %
    %
    %See also: z
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_66
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1006
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L157-L159
    %
    %
      [varargout{1:nargout}] = casadiMEX(1148, self, varargin{:});
    end
    function varargout = nq(self,varargin)
    %NQ Quadrature states.
    %
    %  int = NQ(self)
    %
    %
    %Number of variables of category ``q``, i.e. the length of ``q()``.
    %
    %
    %
    %See also: q
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_67
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1015
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L161-L163
    %
    %
      [varargout{1:nargout}] = casadiMEX(1149, self, varargin{:});
    end
    function varargout = nzero(self,varargin)
    %NZERO Zero-crossing functions.
    %
    %  int = NZERO(self)
    %
    %
    %Number of event indicators, one per ``when`` equation; the length of
    %``outputs("zero")``.
    %
    %
    %
    %See also: when, transition
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2cb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1025
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L165-L167
    %
    %
      [varargout{1:nargout}] = casadiMEX(1150, self, varargin{:});
    end
    function varargout = ny(self,varargin)
    %NY Output variables.
    %
    %  int = NY(self)
    %
    %
    %Number of output variables, i.e. the length of ``y()``.
    %
    %
    %
    %See also: y
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_68
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1034
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L169-L171
    %
    %
      [varargout{1:nargout}] = casadiMEX(1151, self, varargin{:});
    end
    function varargout = nu(self,varargin)
    %NU Free controls.
    %
    %  int = NU(self)
    %
    %
    %Number of variables of category ``u``, i.e. the length of ``u()``.
    %
    %
    %
    %See also: u
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_69
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1043
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L173-L175
    %
    %
      [varargout{1:nargout}] = casadiMEX(1152, self, varargin{:});
    end
    function varargout = np(self,varargin)
    %NP Parameters.
    %
    %  int = NP(self)
    %
    %
    %Number of variables of category ``p``, i.e. the length of ``p()``.
    %
    %
    %
    %See also: p
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_6a
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1052
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L177-L179
    %
    %
      [varargout{1:nargout}] = casadiMEX(1153, self, varargin{:});
    end
    function varargout = nc(self,varargin)
    %NC Named constants.
    %
    %  int = NC(self)
    %
    %
    %Number of variables of category ``c``, i.e. the length of ``c()``.
    %
    %
    %
    %See also: c
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_6b
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1061
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L181-L183
    %
    %
      [varargout{1:nargout}] = casadiMEX(1154, self, varargin{:});
    end
    function varargout = nd(self,varargin)
    %ND Dependent parameters.
    %
    %  int = ND(self)
    %
    %
    %Number of variables of category ``d``, i.e. the length of ``d()``.
    %
    %
    %
    %See also: d
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_6c
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1070
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L185-L187
    %
    %
      [varargout{1:nargout}] = casadiMEX(1155, self, varargin{:});
    end
    function varargout = nw(self,varargin)
    %NW Dependent variables.
    %
    %  int = NW(self)
    %
    %
    %Number of variables of category ``w``, i.e. the length of ``w()``.
    %
    %
    %
    %See also: w
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_6d
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1079
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L189-L191
    %
    %
      [varargout{1:nargout}] = casadiMEX(1156, self, varargin{:});
    end
    function varargout = add(self,varargin)
    %ADD Add a new model variable, symbolic expression already available.
    %
    %  MX = ADD(self, char name, struct opts)
    %  MX = ADD(self, char name, char causality, struct opts)
    %  MX = ADD(self, char name, char causality, char variability, struct opts)
    %  ADD(self, char name, char causality, char variability, MX expr, struct opts)
    %
    %
    %Registers an existing symbolic primitive instead of creating a new one.
    %``expr`` must be a pure symbol (``is_symbolic()``) whose name equals
    %``name``; anything else is an error. The dimension attribute is not taken
    %from the expression.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ks
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1250
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L370-L383
    %
    %
    %.......
    %
    %::
    %
    %  ADD(self, char name, struct opts)
    %
    %
    %
    %Add a new model variable, default variability and causality.
    %
    %The causality defaults to ``"local"``; the variability follows from the
    %type as above, so a plain ``add(name)`` gives a continuous local variable of
    %category ``z``.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2kr
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1240
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L361-L368
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  ADD(self, char name, char causality, struct opts)
    %
    %
    %
    %Add a new model variable, default variability.
    %
    %The variability follows the FMI 3.0 default: ``"fixed"`` for parameters
    %and calculated parameters, ``"continuous"`` for floating-point variables
    %and ``"discrete"`` for any other type (see the ``"type"`` option).
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2kq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1230
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L352-L359
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  ADD(self, char name, char causality, char variability, struct opts)
    %
    %
    %
    %Add a new model variable.
    %
    %Creates a variable with FMI 3.0 causality and variability and returns its
    %symbolic expression, a dense column vector with ``numel`` elements (the
    %product of the dimensions). The category follows from causality and
    %variability and may change later when equations are added:
    %
    %
    %
    %- ``"parameter"``: ``"tunable"`` gives ``p`` (``c`` for non-floating-point types), ``"fixed"`` gives ``c``; other variabilities are an error
    %- ``"calculatedParameter"``: ``d``; requires ``"fixed"`` or ``"tunable"``
    %- ``"input"``: ``u``; requires ``"continuous"`` or ``"discrete"``
    %- ``"output"`` and ``"local"``: ``"constant"`` gives ``c``, ``"discrete"`` gives a state ``x`` with zero derivative, ``"continuous"`` gives ``z`` until an equation defines the variable (``w``) or its derivative (``x``); ``"local"`` also accepts ``"fixed"`` and ``"tunable"`` (``d``)
    %- ``"independent"``: ``t``; requires ``"continuous"``, at most one per model
    %
    %
    %
    %Variables with causality ``"output"`` are additionally listed in ``y()``.
    %Unless the first variable is the independent one, a hidden variable
    %``"time"`` is created first.
    %
    %
    %
    %Parameters:
    %    name: Unique variable name; reusing a name is an error
    %    causality: ``"parameter"``, ``"calculatedParameter"``, ``"input"``, ``"output"``, ``"local"`` or ``"independent"``
    %    variability: ``"constant"``, ``"fixed"``, ``"tunable"``, ``"discrete"`` or ``"continuous"``
    %    opts: Attributes (any other key is an error): ``"dimension"`` (list of int, ``[1]``): shape; all entries must be positive ``"type"`` (string, ``"Float64"``): FMI 3 type, e.g. ``"Float32"``, ``"Int32"``, ``"Boolean"``, ``"String"`` ``"start"`` (double or list): start value, scalar is broadcast; also sets the current value, see ``get`` ``"min"``, ``"max"``, ``"nominal"`` (double): bounds and scaling ``"initial"`` (string): ``"exact"``, ``"approx"``, ``"calculated"`` or ``"na"``; default per FMI from causality and variability ``"description"``, ``"unit"``, ``"display_unit"`` (string): meta data
    %        ``"dimension"`` (list of int, ``[1]``): shape; all entries must be positive
    %        ``"type"`` (string, ``"Float64"``): FMI 3 type, e.g. ``"Float32"``, ``"Int32"``, ``"Boolean"``, ``"String"``
    %        ``"start"`` (double or list): start value, scalar is broadcast; also sets the current value, see ``get``
    %        ``"min"``, ``"max"``, ``"nominal"`` (double): bounds and scaling
    %        ``"initial"`` (string): ``"exact"``, ``"approx"``, ``"calculated"`` or ``"na"``; default per FMI from causality and variability
    %        ``"description"``, ``"unit"``, ``"display_unit"`` (string): meta data
    %
    %
    %
    %Returns:
    %    Symbolic expression of the new variable, named like the variable
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x');
    %  >> x, size(x), dae.category('x'), dae.causality('x')
    %  x
    %  1 1
    %  z
    %  local
    %  >> dae.variability('x')
    %  continuous
    %  >> p = dae.add('p', 'parameter', 'tunable');
    %  >> dae.category('p'), dae.variability('p')
    %  p
    %  tunable
    %  >> b = dae.add('b', 'input', struct('type', 'Boolean', 'start', false));
    %  >> dae.category('b'), dae.variability('b'), dae.type('b')
    %  u
    %  discrete
    %  Boolean
    %  >> r = dae.add('r', struct('dimension', 3, 'start', [1 2 3], 'min', 0, 'unit', 'm'));
    %  >> size(r), dae.start('r'), dae.unit('r')
    %  3 1
    %  1 2 3
    %  m
    %  >> try, dae.add('x'); catch e, disp(contains(e.message, 'already exists')); end
    %  1
    %  >> try, dae.add('q', 'parameter', 'continuous'); catch e, msg = e.message; end
    %  >> contains(msg, 'requires ''fixed'' or ''tunable''')
    %  1
    %  
    %
    %See also: eq, der, var, category, set_category
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2kp
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1218
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L341-L350
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  ADD(self, char name, char causality, char variability, MX expr, struct opts)
    %
    %
    %
    %Add a new model variable, symbolic expression already available.
    %
    %Registers an existing symbolic primitive instead of creating a new one.
    %``expr`` must be a pure symbol (``is_symbolic()``) whose name equals
    %``name``; anything else is an error. The dimension attribute is not taken
    %from the expression.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ks
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1250
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L370-L383
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1157, self, varargin{:});
    end
    function varargout = eq(self,varargin)
    %EQ Add a simple equation.
    %
    %  EQ(self, MX lhs, MX rhs, struct opts)
    %
    %
    %Adds the equation ``lhs == rhs`` and reclassifies variables accordingly:
    %
    %
    %
    %- ``lhs`` is the derivative of a state (``der(x)``): the equation becomes the ODE of ``x``, which moves from ``z`` to ``x``; ``der(x)`` becomes a dependent variable ``w``
    %- ``lhs`` is a variable of category ``z``: the equation is its binding equation and the variable moves to ``w``; it must not have a binding equation already
    %- ``lhs`` is a concatenation of such variables: split into one equation per component
    %- ``lhs`` is anything else, typically ``0``: an implicit (algebraic) equation ``0 == lhs - rhs`` is added to ``outputs("alg")``; a second equation for a variable that already has a binding equation is treated this way too
    %
    %
    %
    %A derivative ``der(x)`` that appears in ``rhs`` before it was defined is
    %replaced by a new algebraic variable ``der_x`` with the trivial ODE ``der(x)
    %== der_x``, keeping the DAE semi-explicit. Scalar sides are broadcast to the
    %length of the other side; sparse sides are densified. Variables appearing in
    %``rhs`` are marked as used, so a quadrature state ``q`` referenced there
    %becomes a regular state ``x``.
    %
    %
    %
    %Parameters:
    %    lhs: Column vector expression; a parameter, constant or state as left-hand side is an error
    %    rhs: Column vector expression in model variables only; dimensions must match after broadcasting
    %    opts: Must be empty
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); y = dae.add('y');
    %  >> z = dae.add('z'); w = dae.add('w');
    %  >> isempty(dae.x()), dae.z(), isempty(dae.w())
    %  1
    %  x
    %  y
    %  z
    %  w
    %  1
    %  >> dae.eq(dae.der(x), -x + z);
    %  >> dae.x(), dae.z(), dae.w()
    %  x
    %  y
    %  z
    %  w
    %  der(x)
    %  >> dae.eq(0, x - 2*z);
    %  >> disp(dae.z()), cellfun(@disp, dae.outputs('alg'))
    %  y
    %  z
    %  w
    %  (-(x-(2.*z)))
    %  >> dae.eq(w, x*z);
    %  >> disp(dae.w()), cellfun(@disp, dae.wdef())
    %  der(x)
    %  w
    %  (z-x)
    %  (x*z)
    %  >> dae.eq([dae.der(y); w], [w; 1]);
    %  >> disp(dae.x()), cellfun(@disp, dae.outputs('ode')), cellfun(@disp, dae.outputs('alg'))
    %  x
    %  y
    %  (z-x)
    %  w
    %  (-(x-(2.*z)))
    %  (-(w-1))
    %  >> try, dae.eq(x, 1); catch e, disp(contains(e.message, 'Cannot handle left-hand-side')); end
    %  1
    %  >> try, dae.eq([dae.der(x); dae.der(y)], [1; 2; 3]); catch e, msg = e.message; end
    %  >> contains(msg, 'Mismatched dimensions')
    %  1
    %  
    %
    %See also: der, when, set_init, add
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2kt
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1400
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L385-L391
    %
    %
      [varargout{1:nargout}] = casadiMEX(1158, self, varargin{:});
    end
    function varargout = when(self,varargin)
    %WHEN Add when equations.
    %
    %  WHEN(self, MX cond, {char} eqs, struct opts)
    %
    %
    %Adds an event: whenever the zero-crossing function of ``cond`` becomes
    %negative, the assignments in ``eqs`` are executed. The condition must be a
    %strict inequality ``a < b`` (or ``a > b``); it is stored as the zero-
    %crossing function ``a - b`` in ``outputs("zero")``. The event transition
    %can be obtained with ``transition``.
    %
    %
    %
    %Parameters:
    %    cond: Strict inequality between model expressions; ``<=`` or any other expression is an error
    %    eqs: Names returned by ``reinit`` or ``assign``; may be empty
    %    opts: Must be empty
    %
    %::
    %
    %  >> dae = DaeBuilder('ball');
    %  >> h = dae.add('h', struct('start', 5)); v = dae.add('v', struct('start', 0));
    %  >> dae.eq(dae.der(h), v); dae.eq(dae.der(v), -9.81);
    %  >> dae.when(h < 0, {dae.reinit('v', -0.8*v)});
    %  >> disp(dae.nzero()), cellfun(@disp, dae.outputs('zero'))
    %  1
    %  h
    %  >> T = dae.transition(); disp(T)
    %  ball_transition:(index[],t[0],x[2],z[0],p[0],u[0])->(post_x[2],post_z[0]) MXFunction
    %  >> [post_x, post_z] = T(0, 0, [-0.1; -3], [], [], []); disp(post_x), disp(post_z)
    %  [-0.1, 2.4]
    %  0x1
    %  >> try, dae.when(h <= 0, {}); catch e, msg = e.message; end
    %  >> contains(msg, 'Only strict inequality')
    %  1
    %  
    %
    %See also: reinit, assign, transition, nzero
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ku
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1483
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L393-L399
    %
    %
      [varargout{1:nargout}] = casadiMEX(1159, self, varargin{:});
    end
    function varargout = assign(self,varargin)
    %ASSIGN Assignment inside a when-equation or if-else equation.
    %
    %  char = ASSIGN(self, char name, MX val)
    %
    %
    %Creates a helper variable holding the expression ``val`` assigned to the
    %variable ``name`` when the event fires, and returns the helper's name for
    %use in ``when``. Intended for discrete-valued variables; ``reinit`` is the
    %counterpart for continuous states.
    %
    %
    %
    %Parameters:
    %    name: Model variable that receives the value
    %    val: Expression in model variables
    %
    %
    %
    %Returns:
    %    Name of the created assignment variable, e.g. ``__assign__b__``
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x', struct('start', 0));
    %  >> b = dae.add('b', struct('type', 'Boolean', 'start', false));
    %  >> dae.eq(dae.der(x), 1);
    %  >> dae.assign('b', true)
    %  __assign__b__
    %  >> dae.when(x > 1, {dae.assign('b', true)});
    %  >> dae.disp(true)
    %  nt = 0, nx = 2, nz = 0, nq = 0, ny = 0, np = 0, nc = 0, nd = 0, nw = 1, nu = 0
    %  Model variables:
    %    x = [x, b]
    %    w = [der(x)]
    %  List of dependent variables (w):
    %    der(x) := 1
    %  Time derivatives of differential states (x):
    %    x: der(x)
    %    b: 0
    %  When equations:
    %    when (1-x) < 0 :
    %      b := 1
    %  
    %
    %See also: when, reinit
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2kv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1573
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L401-L408
    %
    %
      [varargout{1:nargout}] = casadiMEX(1160, self, varargin{:});
    end
    function varargout = reinit(self,varargin)
    %REINIT Reinitialize a state inside when-equations.
    %
    %  char = REINIT(self, char name, MX val)
    %
    %
    %Creates a helper variable holding the new value ``val`` of the state
    %``name`` after the event, and returns the helper's name for use in ``when``.
    %Use ``pre(v)`` for the value before the event (currently an identity
    %mapping).
    %
    %
    %
    %Parameters:
    %    name: Model variable that is reinitialized
    %    val: Expression in model variables
    %
    %
    %
    %Returns:
    %    Name of the created variable, e.g. ``__reinit__v__0``
    %
    %::
    %
    %  >> dae = DaeBuilder('ball');
    %  >> h = dae.add('h', struct('start', 5)); v = dae.add('v', struct('start', 0));
    %  >> dae.eq(dae.der(h), v); dae.eq(dae.der(v), -9.81);
    %  >> r = dae.reinit('v', -0.8*v); disp(r), disp(dae.category(r))
    %  __reinit__v__0
    %  calculated
    %  >> dae.when(h < 0, {r}); disp(dae.nzero())
    %  1
    %  
    %
    %See also: when, assign, pre
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2kw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1633
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L410-L417
    %
    %
      [varargout{1:nargout}] = casadiMEX(1161, self, varargin{:});
    end
    function varargout = set_init(self,varargin)
    %SET_INIT Specify the initial equation for a variable.
    %
    %  SET_INIT(self, char name, MX init_rhs)
    %
    %
    %Sets ``name == init_rhs`` as initial equation, replacing any previous one
    %for the same variable. An empty ``init_rhs`` removes the initial equation.
    %
    %
    %
    %Parameters:
    %    name: Model variable
    %    init_rhs: Expression in model variables, or an empty expression to remove
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); p = dae.add('p', 'parameter', 'tunable');
    %  >> dae.eq(dae.der(x), -x);
    %  >> numel(dae.init_lhs()), numel(dae.init_rhs())
    %  0
    %  0
    %  >> dae.set_init('x', 2*p);
    %  >> cellfun(@disp, dae.init_lhs()), cellfun(@disp, dae.init_rhs())
    %  x
    %  (2.*p)
    %  >> dae.set_init('x', MX());
    %  >> numel(dae.init_lhs()), numel(dae.init_rhs())
    %  0
    %  0
    %  
    %
    %See also: init_lhs, init_rhs
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2kx
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1697
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L419-L425
    %
    %
      [varargout{1:nargout}] = casadiMEX(1162, self, varargin{:});
    end
    function varargout = sanity_check(self,varargin)
    %SANITY_CHECK Check if dimensions match.
    %
    %  SANITY_CHECK(self)
    %
    %
    %Raises an error if there is more than one independent variable or if it is
    %not scalar. Called by ``disp`` with ``more`` set and by ``add_lc``.
    %
    %::
    %
    %  >> dae = DaeBuilder('m');
    %  >> dae.sanity_check()
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ky
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1726
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L427-L433
    %
    %
      [varargout{1:nargout}] = casadiMEX(1163, self, varargin{:});
    end
    function varargout = reorder(self,varargin)
    %REORDER Reorder variables in a category.
    %
    %  REORDER(self, char cat, {char} v)
    %
    %
    %Replaces the ordering of a category by ``v``, which must be a permutation of
    %the current members: a missing or extra name is an error. The ordering
    %determines the order of the entries in the vectors used by ``create`` (e.g.
    %of ``x`` and ``ode``).
    %
    %
    %
    %Parameters:
    %    cat: Category name, e.g. ``"x"``
    %    v: All current members of the category, in the new order
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); y = dae.add('y');
    %  >> dae.eq(dae.der(x), -y); dae.eq(dae.der(y), x);
    %  >> disp(dae.x()), cellfun(@disp, dae.outputs('ode'))
    %  x
    %  y
    %  (-y)
    %  x
    %  >> dae.reorder('x', {'y', 'x'});
    %  >> disp(dae.x()), cellfun(@disp, dae.outputs('ode'))
    %  y
    %  x
    %  x
    %  (-y)
    %  >> try, dae.reorder('x', {'y'}); catch e, msg = e.message; end
    %  >> contains(msg, '1 elements provided for 2 components')
    %  1
    %  
    %
    %See also: set_all, all
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2kz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1803
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L333-L339
    %
    %
      [varargout{1:nargout}] = casadiMEX(1164, self, varargin{:});
    end
    function varargout = set_all(self,varargin)
    %SET_ALL Set all variables within a a category.
    %
    %  SET_ALL(self, char v, {char} name)
    %
    %
    %Makes ``name`` the complete, ordered content of category ``v``, moving
    %variables in and out as needed:
    %
    %
    %
    %- ``"y"``: the listed variables get causality ``"output"``, all other outputs become ``"local"``
    %- ``"u"``, ``"p"``, ``"c"``: the listed variables are moved into the category with ``set_category``; members not listed become constants ``c`` (for ``"u"`` and ``"p"``)
    %- ``"x"``, ``"q"``: the listed states are moved in; members not listed lose their category (they must not appear in any right-hand side)
    %
    %
    %
    %Other categories and duplicate names are an error. Names not permitted in
    %the category raise the error of ``set_category``.
    %
    %
    %
    %Parameters:
    %    v: Category name
    %    name: Variables that should form the category, in order
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); u1 = dae.add('u1', 'input');
    %  >> p1 = dae.add('p1', 'parameter', 'tunable');
    %  >> dae.eq(dae.der(x), -x + u1*p1);
    %  >> dae.set_all('u', {'p1', 'u1'});
    %  >> dae.u(), isempty(dae.p()), isempty(dae.c())
    %  p1
    %  u1
    %  1
    %  1
    %  >> dae.set_all('p', {'u1'});
    %  >> dae.u(), dae.p()
    %  p1
    %  u1
    %  >> dae.set_all('y', {'x'});
    %  >> dae.y(), dae.causality('x')
    %  x
    %  output
    %  >> try, dae.set_all('x', {'x', 'x'}); catch e, msg = e.message; end
    %  >> contains(msg, 'Duplicate names')
    %  1
    %  
    %
    %See also: reorder, set_category, set_causality
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2l0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1899
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L281-L331
    %
    %
      [varargout{1:nargout}] = casadiMEX(1165, self, varargin{:});
    end
    function varargout = eliminate(self,varargin)
    %ELIMINATE Eliminate all dependent parameters.
    %
    %  ELIMINATE(self, char cat)
    %
    %
    %Substitutes the variables of an acyclic category out of all model
    %expressions: ``"c"``, ``"d"`` or ``"w"`` (sorted first with ``sort``).
    %The variables keep existing but become ``calculated`` and the category is
    %left empty. For ``"q"`` the quadrature states are turned into regular
    %states ``x`` instead. Any other category is an error.
    %
    %
    %
    %Parameters:
    %    cat: ``"c"``, ``"d"``, ``"w"`` or ``"q"``
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); w1 = dae.add('w1'); w2 = dae.add('w2');
    %  >> dae.eq(w2, w1^2); dae.eq(w1, 2*x); dae.eq(dae.der(x), -w2);
    %  >> dae.eliminate('w');
    %  >> disp(isempty(dae.w())), cellfun(@disp, dae.outputs('ode')), disp(dae.category('w1'))
    %  1
    %  (-sq((2.*x)))
    %  calculated
    %  >> try, dae.eliminate('x'); catch e, msg = e.message; end
    %  >> contains(msg, 'Elimination not supported')
    %  1
    %  
    %
    %See also: sort, dependent_fun, lift
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2l1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L1975
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L530-L536
    %
    %
      [varargout{1:nargout}] = casadiMEX(1166, self, varargin{:});
    end
    function varargout = sort(self,varargin)
    %SORT Sort dependent parameters.
    %
    %  SORT(self, char cat)
    %
    %
    %Reorders an acyclic category (``"c"``, ``"d"`` or ``"w"``) so that
    %every variable comes after the ones it depends on, using a block triangular
    %(Dulmage-Mendelsohn) decomposition of the dependency pattern. Vector-valued
    %variables are treated as a unit. Other categories are an error.
    %
    %
    %
    %Parameters:
    %    cat: ``"c"``, ``"d"`` or ``"w"``
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); w1 = dae.add('w1'); w2 = dae.add('w2');
    %  >> dae.eq(w2, w1^2); dae.eq(w1, 2*x); dae.eq(dae.der(x), -w2);
    %  >> disp(dae.w()), cellfun(@disp, dae.wdef())
    %  w2
    %  w1
    %  der(x)
    %  sq(w1)
    %  (2.*x)
    %  (-w2)
    %  >> dae.sort('w');
    %  >> disp(dae.w()), cellfun(@disp, dae.wdef())
    %  w1
    %  w2
    %  der(x)
    %  (2.*x)
    %  sq(w1)
    %  (-w2)
    %  
    %
    %See also: eliminate, reorder
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2l2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2045
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L538-L544
    %
    %
      [varargout{1:nargout}] = casadiMEX(1167, self, varargin{:});
    end
    function varargout = lift(self,varargin)
    %LIFT Lift problem formulation by extracting shared subexpressions.
    %
    %  LIFT(self, bool lift_shared, bool lift_calls)
    %
    %
    %Scans the right-hand sides of the ODEs, quadratures and algebraic equations
    %and replaces shared subexpressions and/or embedded function calls by new
    %dependent variables named ``w_<k>``, appended to ``w`` with their
    %definitions. The lifted definitions become part of ``wdef``; ``create`` with
    %``"w"`` as input then exposes them, and ``create`` with ``lifted_calls``
    %accounts for the calls in ``jac_wdef_w`` and Hessians. A warning is issued
    %when ``w`` is non-empty already, which is the case as soon as a state has an
    %ODE.
    %
    %
    %
    %Parameters:
    %    lift_shared: Lift subexpressions that are used more than once
    %    lift_calls: Lift calls to embedded Function objects, including their arguments
    %
    %::
    %
    %  >> a = MX.sym('a'); F = Function('F', {a}, {sin(a) + a^2});
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); y = dae.add('y');
    %  >> dae.eq(0, x - F(y)); dae.eq(0, y - F(x)^2 - F(y));
    %  >> dae.lift();
    %  >> dae.w()
    %  w_0
    %  w_1
    %  w_2
    %  w_3
    %  w_4
    %  >> cellfun(@disp, dae.wdef())
    %  x
    %  y
    %  F(w_1){0}
    %  F(w_0){0}
    %  F(w_1){0}
    %  >> cellfun(@disp, dae.outputs('alg'))
    %  (-(w_0-w_2))
    %  (-((w_1-sq(w_3))-w_4))
    %  >> dae.create('f', {'z', 'w'}, {'alg', 'wdef'})
    %  f:(z[2],w[5])->(alg[2],wdef[5]) MXFunction
    %  
    %
    %See also: eliminate, w, wdef
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2l3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2143
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L546-L552
    %
    %
      [varargout{1:nargout}] = casadiMEX(1168, self, varargin{:});
    end
    function varargout = prune(self,varargin)
    %PRUNE Prune unused controls.
    %
    %  PRUNE(self, bool prune_p, bool prune_u)
    %
    %
    %Intended to drop the parameters ``p`` and/or controls ``u`` that do not
    %appear in any model equation from their categories (the variables themselves
    %remain).
    %
    %
    %
    %Parameters:
    %    prune_p: Consider the parameters ``p``
    %    prune_u: Consider the controls ``u``
    %
    %
    %
    %See also: p, u
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2l4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2156
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L238-L244
    %
    %
      [varargout{1:nargout}] = casadiMEX(1169, self, varargin{:});
    end
    function varargout = tear(self,varargin)
    %TEAR Identify iteration variables and residual equations using naming convention.
    %
    %  TEAR(self)
    %
    %
    %Variables named ``res__<iv>`` are interpreted as residual equations with
    %iteration variable ``<iv>`` (optionally followed by ``__<hold>`` markers).
    %The iteration variables are removed from ``z`` and ``u`` and appended to
    %``z``, so that ``z`` and ``alg`` match up. Hold markers are not implemented
    %and only produce a warning.
    %
    %
    %
    %See also: z, sort
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2l5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2168
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L246-L252
    %
    %
      [varargout{1:nargout}] = casadiMEX(1170, self, varargin{:});
    end
    function varargout = add_fun(self,varargin)
    %ADD_FUN Add an external function.
    %
    %  Function = ADD_FUN(self, Function f)
    %  Function = ADD_FUN(self, char name, Importer compiler, struct opts)
    %  Function = ADD_FUN(self, char name, {char} arg, {char} res, struct opts)
    %
    %
    %Loads the function ``name`` from the compiled sources or shared library
    %behind ``compiler`` (see ``external``) and stores it.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2l8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2299
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L814-L817
    %
    %
    %.......
    %
    %::
    %
    %  ADD_FUN(self, Function f)
    %
    %
    %
    %Add an already existing function.
    %
    %Stores ``f`` under its own name; a stored function with the same name is an
    %error.
    %
    %::
    %
    %  >> a = MX.sym('a'); F = Function('F', {a}, {a^2});
    %  >> dae = DaeBuilder('m');
    %  >> dae.add_fun(F)
    %  F:(i0)->(o0) MXFunction
    %  >> cellfun(@(g) disp(g.name()), dae.fun())
    %  F
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2l7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2291
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L795-L802
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  ADD_FUN(self, char name, Importer compiler, struct opts)
    %
    %
    %
    %Add an external function.
    %
    %Loads the function ``name`` from the compiled sources or shared library
    %behind ``compiler`` (see ``external``) and stores it.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2l8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2299
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L814-L817
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  ADD_FUN(self, char name, {char} arg, {char} res, struct opts)
    %
    %
    %
    %Add a function from loaded expressions.
    %
    %Creates a Function mapping the model variables ``arg`` to the binding
    %expressions of the dependent variables ``res`` and stores it in the
    %instance. Stored functions are listed by ``disp`` and retrieved with
    %``fun``.
    %
    %
    %
    %Parameters:
    %    name: Function name; must not exist yet
    %    arg: Names of model variables used as inputs
    %    res: Names of dependent variables ``w``, whose definitions become the outputs; any other name is an error
    %    opts: Function options
    %
    %
    %
    %Returns:
    %    The created function
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); w = dae.add('w');
    %  >> dae.eq(w, sin(x)); dae.eq(dae.der(x), -w);
    %  >> f = dae.add_fun('wfun', {'x'}, {'w'}); disp(f)
    %  wfun:(x)->(w) MXFunction
    %  >> dae.has_fun('wfun'), dae.has_fun('nope')
    %  1
    %  0
    %  >> try, dae.add_fun('bad', {'x'}, {'x'}); catch e, msg = e.message; end
    %  >> contains(msg, 'Cannot find dependent')
    %  1
    %  
    %
    %See also: fun, has_fun, gather_fun
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2l6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2246
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L804-L812
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1171, self, varargin{:});
    end
    function varargout = has_fun(self,varargin)
    %HAS_FUN Does a particular function already exist?
    %
    %  bool = HAS_FUN(self, char name)
    %
    %
    %True when a function with this name has been stored with ``add_fun`` or
    %``gather_fun``.
    %
    %
    %
    %See also: fun, add_fun
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2l9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2309
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L819-L826
    %
    %
      [varargout{1:nargout}] = casadiMEX(1172, self, varargin{:});
    end
    function varargout = fun(self,varargin)
    %FUN Get all functions.
    %
    %  {Function} = FUN(self)
    %  Function = FUN(self, char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2363
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L858-L860
    %
    %
    %.......
    %
    %::
    %
    %  FUN(self)
    %
    %
    %
    %Get all functions.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2363
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L858-L860
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  FUN(self, char name)
    %
    %
    %
    %Get function by name.
    %
    %Returns the stored function with this name; an unknown name is an error.
    %
    %::
    %
    %  >> a = MX.sym('a'); dae = DaeBuilder('m');
    %  >> f = dae.add_fun(Function('F', {a}, {a^2}));
    %  >> dae.fun('F')
    %  F:(i0)->(o0) MXFunction
    %  >> try, dae.fun('nope'); catch e, disp(contains(e.message, 'No such function')); end
    %  1
    %  
    %
    %See also: has_fun, add_fun
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2la
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2360
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L828-L835
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1173, self, varargin{:});
    end
    function varargout = gather_fun(self,varargin)
    %GATHER_FUN Collect embedded functions from the expression graph.
    %
    %  GATHER_FUN(self, int max_depth)
    %
    %
    %Finds the Function objects called inside the model equations and stores
    %them, so that they are listed by ``fun()``. Functions whose name is already
    %stored are skipped with a warning.
    %
    %
    %
    %Parameters:
    %    max_depth: How deep to look into nested function calls; ``-1`` for unlimited
    %
    %::
    %
    %  >> a = MX.sym('a'); F = Function('F', {a}, {a^2});
    %  >> dae = DaeBuilder('m'); x = dae.add('x');
    %  >> dae.eq(dae.der(x), F(x));
    %  >> numel(dae.fun())
    %  0
    %  >> dae.gather_fun();
    %  >> cellfun(@(g) disp(g.name()), dae.fun())
    %  F
    %  
    %
    %See also: fun, add_fun
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2420
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L837-L856
    %
    %
      [varargout{1:nargout}] = casadiMEX(1174, self, varargin{:});
    end
    function varargout = parse_fmi(self,varargin)
    %PARSE_FMI Import existing problem from FMI/XML, alias of load_fmi_description
    %
    %  PARSE_FMI(self, char filename)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2427
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2427-L2427
    %
    %
      [varargout{1:nargout}] = casadiMEX(1175, self, varargin{:});
    end
    function varargout = provides_directional_derivatives(self,varargin)
    %PROVIDES_DIRECTIONAL_DERIVATIVES Does the FMU provide support for analytic derivatives.
    %
    %  bool = PROVIDES_DIRECTIONAL_DERIVATIVES(self)
    %
    %
    %Reads the ``providesDirectionalDerivatives`` flag of an imported FMU.
    %Calling it on a symbolic instance is an error.
    %
    %
    %
    %See also: symbolic, load_fmi_description
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2437
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L201-L209
    %
    %
      [varargout{1:nargout}] = casadiMEX(1176, self, varargin{:});
    end
    function varargout = provides_directional_derivative(self,varargin)
    %PROVIDES_DIRECTIONAL_DERIVATIVE Does the FMU provide support for analytic derivatives (FMI 2 naming)
    %
    %  bool = PROVIDES_DIRECTIONAL_DERIVATIVE(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2440
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2440-L2440
    %
    %
      [varargout{1:nargout}] = casadiMEX(1177, self, varargin{:});
    end
    function varargout = load_fmi_description(self,varargin)
    %LOAD_FMI_DESCRIPTION Import problem description from FMI or XML.
    %
    %  LOAD_FMI_DESCRIPTION(self, char filename)
    %
    %
    %Reads a ``modelDescription.xml`` (FMI 1.0, 2.0 or 3.0) into an empty
    %instance: model variables with their attributes, the default experiment
    %(``start_time`` etc.), the model structure (``der``, ``initial_unknowns``,
    %dependencies used by ``jac_sparsity``) and, for symbolic model descriptions,
    %the equations. A standard FMU results in a non-symbolic instance whose
    %functions call the FMU binary found in the FMU directory. The constructor
    %with a path calls this for ``<path>/modelDescription.xml``. An instance that
    %already has variables, or a missing file, is an error.
    %
    %
    %
    %Parameters:
    %    filename: Path to the XML file
    %
    %
    %
    %See also: DaeBuilder, symbolic, provides_directional_derivatives
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ld
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2458
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L193-L199
    %
    %
      [varargout{1:nargout}] = casadiMEX(1178, self, varargin{:});
    end
    function varargout = export_fmu(self,varargin)
    %EXPORT_FMU Export instance into an FMU.
    %
    %  struct = EXPORT_FMU(self, struct opts)
    %
    %
    %Generates the files of an FMI 3.0 model exchange FMU in the current
    %directory: C code for the model equations and their derivatives
    %(``<name>.c``, ``<name>.h``), the FMI wrapper ``<name>_wrap.c``,
    %``buildDescription.xml``, ``modelDescription.xml`` and, with serialization,
    %the oracle as ``oracle.casadi`` plus a layered-standard manifest. Quadrature
    %states are not supported. The result maps each local file name to its path
    %inside the FMU archive, ready for ``compile_fmu`` and ``pack_fmu``.
    %
    %
    %
    %Parameters:
    %    opts: Options (any other key is an error): ``"no_warning"`` (bool, false): suppress the "experimental" warning ``"with_serialization"`` (bool, true): include the serialized oracle
    %        ``"no_warning"`` (bool, false): suppress the "experimental" warning
    %        ``"with_serialization"`` (bool, true): include the serialized oracle
    %
    %
    %
    %Returns:
    %    Map local file name to archive path
    %
    %
    %
    %See also: compile_fmu, pack_fmu, oracle
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2le
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2477
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L211-L218
    %
    %
      [varargout{1:nargout}] = casadiMEX(1179, self, varargin{:});
    end
    function varargout = compile_fmu(self,varargin)
    %COMPILE_FMU Compile the sources produced by export_fmu.
    %
    %  struct = COMPILE_FMU(self, struct files, struct opts)
    %
    %
    %Compiles all ``.c`` entries of ``files`` (through one amalgamation
    %translation unit) into a shared library ``<name>.<ext>`` in the current
    %directory using an Importer plugin, and returns the map extended with the
    %binary at its FMI 3 archive location ``binaries/<platform>/``. The FMI 3
    %headers must be on the include path.
    %
    %
    %
    %Parameters:
    %    files: the {local_file -> archive path} map returned by export_fmu
    %    opts: compile options: ``"compiler"`` (Importer plugin, default ``"shell"``), ``"compiler_options"`` (options for that plugin), ``"include_dirs"`` (list of directories)
    %
    %
    %
    %Returns:
    %    the file map augmented with the amalgamation source and compiled binary
    %
    %
    %
    %See also: export_fmu, pack_fmu
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2iq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2495
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L220-L227
    %
    %
      [varargout{1:nargout}] = casadiMEX(1180, self, varargin{:});
    end
    function varargout = pack_fmu(self,varargin)
    %PACK_FMU Pack files from export_fmu / compile_fmu into a single .fmu archive.
    %
    %  char = PACK_FMU(self, struct files, struct opts)
    %
    %
    %Zips the entries of ``files`` at their archive paths and removes the local
    %files afterwards. Requires a build with ``WITH_LIBZIP=ON``.
    %
    %
    %
    %Parameters:
    %    files: the {local_file -> archive path} map to pack
    %    opts: packaging options: path (default '<name>.fmu')
    %
    %
    %
    %Returns:
    %    Path of the created archive
    %
    %
    %
    %See also: export_fmu, compile_fmu
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ir
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2509
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L229-L236
    %
    %
      [varargout{1:nargout}] = casadiMEX(1181, self, varargin{:});
    end
    function varargout = add_lc(self,varargin)
    %ADD_LC Add a named linear combination of output expressions.
    %
    %  ADD_LC(self, char name, {char} f_out)
    %
    %
    %Declares the name of a linear combination of output categories, so that
    %``create`` can produce its Hessian blocks ``hess_<name>_<in1>_<in2>`` with
    %the multipliers ``lam_<out>`` as extra inputs.
    %
    %
    %
    %Parameters:
    %    name: Alphanumeric name
    %    f_out: Output categories in the combination, e.g. ``["ode", "alg"]``; must be non-empty without duplicates
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); z = dae.add('z');
    %  >> dae.eq(dae.der(x), -x*z); dae.eq(0, z - x^2);
    %  >> dae.add_lc('gamma', {'ode', 'alg'});
    %  >> out = {'hess_gamma_x_x', 'hess_gamma_x_z'};
    %  >> H = dae.create('H', {'x', 'z', 'lam_ode', 'lam_alg'}, out); disp(H)
    %  H:(x,z,lam_ode,lam_alg)->(hess_gamma_x_x,hess_gamma_x_z) MXFunction
    %  >> [Hxx, Hxz] = H(1, 2, 1, 1); disp(Hxx), disp(Hxz)
    %  2
    %  -1
    %  
    %
    %See also: create
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2571
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L755-L762
    %
    %
      [varargout{1:nargout}] = casadiMEX(1182, self, varargin{:});
    end
    function varargout = create(self,varargin)
    %CREATE Create a function with standard integrator DAE signature, default naming.
    %
    %  Function = CREATE(self)
    %  Function = CREATE(self, char fname, struct opts)
    %  Function = CREATE(self, char name, {char} name_in, {char} name_out, struct opts)
    %  Function = CREATE(self, char fname, {char} name_in, {char} name_out, bool sx, bool lifted_calls)
    %
    %
    %The function is named ``<name>_dae``.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2c1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2787
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2787-L2787
    %
    %
    %.......
    %
    %::
    %
    %  CREATE(self)
    %
    %
    %
    %Create a function with standard integrator DAE signature, default naming.
    %
    %The function is named ``<name>_dae``.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2c1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2787
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2787-L2787
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  CREATE(self, char fname, struct opts)
    %
    %
    %
    %Create a function with standard integrator DAE signature.
    %
    %Shorthand for ``create(fname, ["t", "x", "z", "p", "u"], ["ode",
    %"alg", "quad", "zero"], opts)``: a function that can be passed
    %directly to ``integrator``. Empty categories give empty inputs or outputs.
    %
    %
    %
    %Parameters:
    %    name: Name assigned to the resulting function object
    %    opts: Optional settings
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); u = dae.add('u', 'input');
    %  >> dae.eq(dae.der(x), -x + u);
    %  >> f = dae.create('mydae'); disp(f)
    %  mydae:(t[0],x,z[0],p[0],u)->(ode,alg[0],quad[0],zero[0]) MXFunction
    %  >> [ode, alg, quad, zero] = f(0, 1, [], [], 3); disp(ode), disp(alg), disp(quad), disp(zero)
    %  2
    %  0x1
    %  0x1
    %  0x1
    %  >> res = f('t', 0, 'x', 1, 'u', 3); disp(res.ode)
    %  2
    %  
    %
    %See also: transition
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2c0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2780
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L786-L793
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  CREATE(self, char name, {char} name_in, {char} name_out, struct opts)
    %
    %
    %
    %Construct a function object, names provided.
    %
    %The function factory: builds a Function whose inputs are variable categories
    %and whose outputs are equation categories or derivatives of them. Inputs are
    %any of ``t``, ``p``, ``d``, ``u``, ``x``, ``z``, ``q``, ``w``; constants
    %``c`` are never inputs, their current values (see ``set``) are substituted.
    %Outputs are ``ode``, ``alg``, ``quad``, ``zero``, ``ddef``, ``wdef``, ``y``.
    %Dependent variables ``w`` and parameters ``d`` not given as inputs are
    %substituted out. Derivative outputs use the Function factory naming with
    %underscores: ``jac_ode_x`` (Jacobian block) or ``hess_<lc>_x_x`` for a
    %linear combination declared with ``add_lc``, with the multipliers
    %``lam_ode``, ``lam_alg``, ... as inputs. The created function is a snapshot:
    %later changes to the instance do not affect it. For an imported FMU the
    %function evaluates the FMU binary.
    %
    %
    %
    %Parameters:
    %    name: Name assigned to the resulting function object
    %    name_in: Names of all the inputs
    %    name_out: Names of all the outputs
    %    opts: Optional settings: Function options for a symbolic model; for an FMU also ``"aux"`` (names of variables reported in ``stats()`` after evaluation), ``"enable_ad"``, ``"parallelization"`` and the other FmuFunction options
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); z = dae.add('z'); u = dae.add('u', 'input');
    %  >> p = dae.add('p', 'parameter', 'tunable');
    %  >> c = dae.add('c', 'parameter', 'fixed', struct('start', 3));
    %  >> w = dae.add('w'); y = dae.add('y', 'output');
    %  >> dae.eq(dae.der(x), -c*x + z*u); dae.eq(0, x - p*z^2);
    %  >> dae.eq(w, x + z); dae.eq(y, w^2);
    %  >> f = dae.create('f', {'x', 'z', 'u', 'p'}, {'ode', 'alg', 'y'}); disp(f)
    %  f:(x,z,u,p)->(ode,alg,y) MXFunction
    %  >> [ode, alg, yval] = f(1, 2, 3, 4); disp(ode), disp(alg), disp(yval)
    %  3
    %  15
    %  9
    %  >> J = dae.create('J', {'x', 'z', 'u', 'p'}, {'jac_ode_x', 'jac_alg_z'});
    %  >> [J_ode_x, J_alg_z] = J(1, 2, 3, 4); disp(J_ode_x), disp(J_alg_z)
    %  -3
    %  16
    %  >> dae.create('g', {'x', 'z', 'w'}, {'ode', 'wdef'})
    %  g:(x,z,w[3])->(ode,wdef[3]) MXFunction
    %  >> dae.create('s', {'x', 'z', 'u', 'p'}, {'ode'}, true)
    %  s:(x,z,u,p)->(ode) SXFunction
    %  >> try, dae.create('f', {'x', 'z', 'c'}, {'ode'}); catch e, msg = e.message; end
    %  >> contains(msg, 'Cannot process "c" as input')
    %  1
    %  >> try, dae.create('f', {'x', 'z'}, {'w'}); catch e, msg = e.message; end
    %  >> contains(msg, 'Cannot process "w" as output')
    %  1
    %  
    %
    %See also: oracle, add_lc, dependent_fun, transition
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_6e
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2717
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L775-L784
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  CREATE(self, char fname, {char} name_in, {char} name_out, bool sx, bool lifted_calls)
    %
    %
    %
    %Construct a function object, legacy syntax.
    %
    %Same as the overload with options, but with the flags ``sx`` (expand to an
    %SX function) and ``lifted_calls`` (account for function calls lifted into
    %``w``, see ``lift``) instead; neither is available for an imported FMU.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2580
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L764-L773
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1183, self, varargin{:});
    end
    function varargout = dependent_fun(self,varargin)
    %DEPENDENT_FUN Construct a function for evaluating dependent parameters.
    %
    %  Function = DEPENDENT_FUN(self, char fname, {char} s_in, {char} s_out)
    %
    %
    %Builds a Function that calculates the dependent parameters ``d`` and/or
    %dependent variables ``w`` from their binding equations, substituting the
    %interdependencies out, with the given categories as inputs.
    %
    %
    %
    %Parameters:
    %    fname: Function name
    %    s_in: Input categories; a category that is also an output is an error, and every variable the definitions depend on must be covered
    %    s_out: ``"d"``, ``"w"`` or both; anything else is an error
    %
    %
    %
    %Returns:
    %    Function with one (concatenated) output per entry of ``s_out``
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); w1 = dae.add('w1'); w2 = dae.add('w2');
    %  >> p = dae.add('p', 'parameter', 'tunable');
    %  >> dae.eq(w1, 2*x); dae.eq(w2, w1^2 + p); dae.eq(dae.der(x), -w2);
    %  >> f = dae.dependent_fun('f', {'x', 'p'}, {'w'}); disp(f)
    %  f:(x,p)->(w[3]) MXFunction
    %  >> f(1, 3)
    %  [2, 7, -7]
    %  >> try, dae.dependent_fun('f', {'x', 'w'}, {'w'}); catch e, msg = e.message; end
    %  >> contains(msg, 'cannot be both input and output')
    %  1
    %  
    %
    %See also: w, d, create, eliminate
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2865
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L871-L880
    %
    %
      [varargout{1:nargout}] = casadiMEX(1184, self, varargin{:});
    end
    function varargout = transition(self,varargin)
    %TRANSITION Construct an event transition function, default naming.
    %
    %  Function = TRANSITION(self)
    %  Function = TRANSITION(self, char fname)
    %  Function = TRANSITION(self, char fname, int index)
    %
    %
    %The function is named ``<name>_transition``.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3002
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3002-L3002
    %
    %
    %.......
    %
    %::
    %
    %  TRANSITION(self)
    %
    %
    %
    %Construct an event transition function, default naming.
    %
    %The function is named ``<name>_transition``.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3002
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3002-L3002
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  TRANSITION(self, char fname)
    %
    %
    %
    %Construct a function describing transition at any events.
    %
    %Builds the event function expected by the ``"transition"`` option of
    %``integrator``, with an event ``index`` as first input: for a single event
    %the function of ``transition(fname, 0)`` with a dummy index input, for
    %several events a ``switch`` over the per-event functions. Without when
    %equations a null Function is returned.
    %
    %::
    %
    %  >> dae = DaeBuilder('ball');
    %  >> h = dae.add('h', struct('start', 5)); v = dae.add('v', struct('start', 0));
    %  >> dae.eq(dae.der(h), v); dae.eq(dae.der(v), -9.81);
    %  >> dae.transition().is_null()
    %  1
    %  >> dae.when(h < 0, {dae.reinit('v', -0.8*v)});
    %  >> dae.transition('tr')
    %  tr:(index[],t[0],x[2],z[0],p[0],u[0])->(post_x[2],post_z[0]) MXFunction
    %  
    %
    %See also: when, create
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2995
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L891-L898
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  TRANSITION(self, char fname, int index)
    %
    %
    %
    %Construct a function describing transition at a specific events.
    %
    %Builds a Function with inputs ``t``, ``x``, ``z``, ``p``, ``u`` and outputs
    %``post_x``, ``post_z``: the states after the event with index ``index``
    %(0-based, in the order the ``when`` equations were added). Dependent
    %variables are substituted out.
    %
    %
    %
    %Parameters:
    %    fname: Function name
    %    index: Event index; out of range is an error
    %
    %::
    %
    %  >> dae = DaeBuilder('ball');
    %  >> h = dae.add('h', struct('start', 5)); v = dae.add('v', struct('start', 0));
    %  >> dae.eq(dae.der(h), v); dae.eq(dae.der(v), -9.81);
    %  >> dae.when(h < 0, {dae.reinit('v', -0.8*v)});
    %  >> T = dae.transition('tr', 0); disp(T)
    %  tr:(t[0],x[2],z[0],p[0],u[0])->(post_x[2],post_z[0]) MXFunction
    %  >> [post_x, post_z] = T(0, [-0.1; -3], [], [], []); disp(post_x), disp(post_z)
    %  [-0.1, 2.4]
    %  0x1
    %  >> try, dae.transition('tr', 1); catch e, msg = e.message; end
    %  >> contains(msg, 'Illegal event index')
    %  1
    %  
    %
    %See also: when, create
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2li
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L2940
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L882-L889
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1185, self, varargin{:});
    end
    function varargout = var(self,varargin)
    %VAR Get variable expression by name.
    %
    %  MX = VAR(self, char name)
    %
    %
    %The symbolic expression of a model variable: a dense column vector with
    %``numel`` entries, named after the variable. An unknown name is an error.
    %Also available via the call operator.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x', struct('dimension', 2));
    %  >> dae.var('x'), size(dae.var('x'))
    %  x
    %  2 1
    %  >> dae.has('x'), dae.has('y')
    %  1
    %  0
    %  >> try, dae.var('y'); catch e, disp(contains(e.message, 'No such variable')); end
    %  1
    %  
    %
    %See also: has, all, inputs
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ll
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3061
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L435-L442
    %
    %
      [varargout{1:nargout}] = casadiMEX(1186, self, varargin{:});
    end
    function varargout = paren(self,varargin)
    %PAREN 
    %
    %  MX = PAREN(self, char name)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1187, self, varargin{:});
    end
    function varargout = der(self,varargin)
    %DER 
    %
    %  {char} = DER(self)
    %  {char} = DER(self, {char} name)
    %  MX = DER(self, MX v)
    %  MX = DER(self, MX v)
    %
    %
    %.......
    %
    %::
    %
    %  DER(self)
    %
    %
    %
    %Model structure: All time derivatives.
    %
    %Names of all derivative variables, in creation order: the ``der(x)``
    %variables created by ``der`` for a symbolic model, or the variables marked
    %as derivatives in an imported model structure.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); y = dae.add('y');
    %  >> isempty(dae.der())
    %  1
    %  >> dae.eq(dae.der(x), -y); dae.eq(dae.der(y), x);
    %  >> dae.der()
    %  der(x)
    %  der(y)
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2fz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3114
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L126-L133
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DER(self, {char} name)
    %
    %
    %
    %Get the time derivative of model variables.
    %
    %The names of the derivative variables of the given variables; a variable
    %without a derivative variable is an error.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); y = dae.add('y');
    %  >> p = dae.add('p', 'parameter', 'tunable');
    %  >> dae.eq(dae.der(x), -y); dae.eq(dae.der(y), x);
    %  >> dae.der('x'), dae.der({'x', 'y'})
    %  der(x)
    %  der(x)
    %  der(y)
    %  >> try, dae.der('p'); catch e, disp(contains(e.message, 'No derivative expression')); end
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lm
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3173
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L489-L498
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DER(self, MX v)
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
    %  DER(self, MX v)
    %
    %
    %
    %Differentiate an expression with respect to time.
    %
    %For a model variable ``x`` the derivative variable ``der(x)`` is returned,
    %created on first use (as an algebraic variable until ``eq`` gives it a
    %defining equation). For a concatenation of variables the derivatives are
    %concatenated; for a general expression the chain rule is applied through the
    %derivatives of the variables it depends on. The derivative of the
    %independent variable is 1 and that of parameters, constants, inputs and
    %discrete variables is 0. The expression must be a column vector in model
    %variables.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); y = dae.add('y');
    %  >> p = dae.add('p', 'parameter', 'tunable');
    %  >> dae.der(x)
    %  der(x)
    %  >> dae.der([x; y])
    %  vertcat(der(x), der(y))
    %  >> dae.der(x*y + p)
    %  ((y*der(x))+(x*der(y)))
    %  >> dae.der(p)
    %  0
    %  >> dae.z()
    %  x
    %  y
    %  der(x)
    %  der(y)
    %  >> try, dae.der([x; y]'); catch e, disp(contains(e.message, 'must be a vector')); end
    %  1
    %  >> try, dae.der(MX.sym('foo')); catch e, disp(contains(e.message, 'No such variable')); end
    %  1
    %  
    %
    %See also: eq, der, var
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ln
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3277
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L912-L919
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1188, self, varargin{:});
    end
    function varargout = pre(self,varargin)
    %PRE Get the pre-expression given variable expression.
    %
    %  {char} = PRE(self, {char} name)
    %  MX = PRE(self, MX v)
    %
    %
    %Not implemented: returns the expression unchanged, with a warning the first
    %time. Meant for the value of a variable just before an event, as in
    %``reinit("v", -0.8*pre(v))``.
    %
    %
    %
    %See also: reinit, when
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lp
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3299
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L474-L487
    %
    %
    %.......
    %
    %::
    %
    %  PRE(self, {char} name)
    %
    %
    %
    %Get the pre-variables of model variables.
    %
    %Not implemented: returns the names unchanged, with a warning the first time.
    %
    %
    %
    %See also: reinit
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lo
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3288
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L500-L509
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  PRE(self, MX v)
    %
    %
    %
    %Get the pre-expression given variable expression.
    %
    %Not implemented: returns the expression unchanged, with a warning the first
    %time. Meant for the value of a variable just before an event, as in
    %``reinit("v", -0.8*pre(v))``.
    %
    %
    %
    %See also: reinit, when
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lp
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3299
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L474-L487
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1189, self, varargin{:});
    end
    function varargout = has_beq(self,varargin)
    %HAS_BEQ Does a variable have a binding equation?
    %
    %  bool = HAS_BEQ(self, char name)
    %
    %
    %A binding equation is the right-hand side of an explicit equation ``eq(v,
    %expr)`` (or an imported one); dependent variables, dependent parameters and
    %defined derivatives have one.
    %
    %
    %
    %See also: beq, eq
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3310
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L511-L518
    %
    %
      [varargout{1:nargout}] = casadiMEX(1190, self, varargin{:});
    end
    function varargout = beq(self,varargin)
    %BEQ Get the binding equation for a variable.
    %
    %  MX = BEQ(self, char name)
    %
    %
    %The right-hand side of the explicit equation defining the variable; a
    %variable without binding equation is an error.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); w = dae.add('w');
    %  >> dae.eq(w, sin(x)); dae.eq(dae.der(x), -w);
    %  >> dae.beq('w'), dae.beq('der(x)')
    %  sin(x)
    %  (-w)
    %  
    %
    %See also: has_beq, wdef
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lr
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3353
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L520-L528
    %
    %
      [varargout{1:nargout}] = casadiMEX(1191, self, varargin{:});
    end
    function varargout = value_reference(self,varargin)
    %VALUE_REFERENCE Get/set value reference.
    %
    %  int = VALUE_REFERENCE(self, char name)
    %
    %
    %The FMI value reference of a variable: imported from the model description,
    %or by default the index of the variable in the instance.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); y = dae.add('y');
    %  >> dae.value_reference('x'), dae.value_reference('y')
    %  1
    %  2
    %  >> dae.set_value_reference('x', 100);
    %  >> dae.value_reference('x')
    %  100
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ls
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3400
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L554-L556
    %
    %
      [varargout{1:nargout}] = casadiMEX(1192, self, varargin{:});
    end
    function varargout = set_value_reference(self,varargin)
    %SET_VALUE_REFERENCE Get/set value reference.
    %
    %  SET_VALUE_REFERENCE(self, char name, int val)
    %
    %
    %The FMI value reference of a variable: imported from the model description,
    %or by default the index of the variable in the instance.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); y = dae.add('y');
    %  >> dae.value_reference('x'), dae.value_reference('y')
    %  1
    %  2
    %  >> dae.set_value_reference('x', 100);
    %  >> dae.value_reference('x')
    %  100
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ls
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3401
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L558-L560
    %
    %
      [varargout{1:nargout}] = casadiMEX(1193, self, varargin{:});
    end
    function varargout = description(self,varargin)
    %DESCRIPTION Get/set description.
    %
    %  char = DESCRIPTION(self, char name)
    %
    %
    %Free-text description of a variable, also settable with the
    %``"description"`` option of ``add``.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x', struct('description', 'position'));
    %  >> dae.description('x')
    %  position
    %  >> dae.set_description('x', 'height');
    %  >> dae.description('x')
    %  height
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lt
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3446
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L562-L564
    %
    %
      [varargout{1:nargout}] = casadiMEX(1194, self, varargin{:});
    end
    function varargout = set_description(self,varargin)
    %SET_DESCRIPTION Get/set description.
    %
    %  SET_DESCRIPTION(self, char name, char val)
    %
    %
    %Free-text description of a variable, also settable with the
    %``"description"`` option of ``add``.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x', struct('description', 'position'));
    %  >> dae.description('x')
    %  position
    %  >> dae.set_description('x', 'height');
    %  >> dae.description('x')
    %  height
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lt
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3447
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L566-L568
    %
    %
      [varargout{1:nargout}] = casadiMEX(1195, self, varargin{:});
    end
    function varargout = type(self,varargin)
    %TYPE Get/set the type.
    %
    %  char = TYPE(self, char name, int fmi_version)
    %
    %
    %The variable type in FMI 3 naming (``"Float64"``, ``"Float32"``,
    %``"Int32"``, ``"Boolean"``, ``"String"``, ...) or, with
    %``fmi_version`` 2, in FMI 2 naming (``"real"``, ``"integer"``,
    %``"boolean"``, ``"string"``, ``"enum"``). Setting accepts FMI 3 names;
    %other versions or names are an error.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); n = dae.add('n', struct('type', 'Int32'));
    %  >> dae.type('x'), dae.type('x', 2), dae.type('n'), dae.type('n', 2)
    %  Float64
    %  real
    %  Int32
    %  integer
    %  >> dae.set_type('x', 'Float32');
    %  >> dae.type('x')
    %  Float32
    %  >> try, dae.set_type('x', 'bogus'); catch e, disp(contains(e.message, 'No such enum')); end
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lu
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3512
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L570-L579
    %
    %
      [varargout{1:nargout}] = casadiMEX(1196, self, varargin{:});
    end
    function varargout = set_type(self,varargin)
    %SET_TYPE Get/set the type.
    %
    %  SET_TYPE(self, char name, char val)
    %
    %
    %The variable type in FMI 3 naming (``"Float64"``, ``"Float32"``,
    %``"Int32"``, ``"Boolean"``, ``"String"``, ...) or, with
    %``fmi_version`` 2, in FMI 2 naming (``"real"``, ``"integer"``,
    %``"boolean"``, ``"string"``, ``"enum"``). Setting accepts FMI 3 names;
    %other versions or names are an error.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); n = dae.add('n', struct('type', 'Int32'));
    %  >> dae.type('x'), dae.type('x', 2), dae.type('n'), dae.type('n', 2)
    %  Float64
    %  real
    %  Int32
    %  integer
    %  >> dae.set_type('x', 'Float32');
    %  >> dae.type('x')
    %  Float32
    %  >> try, dae.set_type('x', 'bogus'); catch e, disp(contains(e.message, 'No such enum')); end
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lu
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3513
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L581-L588
    %
    %
      [varargout{1:nargout}] = casadiMEX(1197, self, varargin{:});
    end
    function varargout = causality(self,varargin)
    %CAUSALITY Get the causality.
    %
    %  char = CAUSALITY(self, char name)
    %
    %
    %One of ``"parameter"``, ``"calculatedParameter"``, ``"input"``,
    %``"output"``, ``"local"``, ``"independent"``.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); t = dae.add('t', 'independent'); u = dae.add('u', 'input');
    %  >> x = dae.add('x');
    %  >> dae.causality('t'), dae.causality('u'), dae.causality('x')
    %  independent
    %  input
    %  local
    %  
    %
    %See also: set_causality, variability, category
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3557
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L590-L597
    %
    %
      [varargout{1:nargout}] = casadiMEX(1198, self, varargin{:});
    end
    function varargout = categories(self,varargin)
    %CATEGORIES Which categories are possible for a variable?
    %
    %  {char} = CATEGORIES(self, char name)
    %
    %
    %The categories ``set_category`` accepts for the variable given its current
    %category and usage; an empty string stands for "no category". Controls,
    %parameters and constants can be exchanged freely; states not used in any
    %right-hand side can become quadrature states or lose their category.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); u = dae.add('u', 'input'); x = dae.add('x'); q = dae.add('q');
    %  >> dae.eq(dae.der(x), -x); dae.eq(dae.der(q), x^2);
    %  >> dae.categories('u'), dae.categories('x')
    %  p
    %  u
    %  c
    %  x
    %  >> strjoin(cellstr(dae.categories('q')), ',')
    %  x,q,
    %  
    %
    %See also: category, set_category
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3609
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L599-L610
    %
    %
      [varargout{1:nargout}] = casadiMEX(1199, self, varargin{:});
    end
    function varargout = set_causality(self,varargin)
    %SET_CAUSALITY Set the causality, if permitted.
    %
    %  SET_CAUSALITY(self, char name, char val)
    %
    %
    %The following changes are permitted:
    %
    %
    %
    %- For controls ``u`` (variability ``"continuous"``, causality ``"input"``), free parameters ``p`` (variability ``"tunable"``, causality ``"parameter"``) and fixed parameters ``c`` (variability ``"fixed"``, causality ``"parameter"``), causality can only be changed indirectly, by updating the variability
    %- Add or remove an output ``y`` by setting the causality to ``"output"`` or ``"local"``, respectively
    %
    %
    %
    %No other changes are permitted.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); y = dae.add('y', 'output');
    %  >> dae.eq(dae.der(x), -x); dae.eq(y, 2*x);
    %  >> dae.set_causality('y', 'local'); dae.set_causality('x', 'output');
    %  >> dae.y(), dae.causality('y')
    %  x
    %  local
    %  >> try, dae.set_causality('x', 'input'); catch e, msg = e.message; end
    %  >> contains(msg, 'Cannot change causality')
    %  1
    %  
    %
    %See also: causality, set_variability, set_category, set_all
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2c2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3679
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L612-L618
    %
    %
      [varargout{1:nargout}] = casadiMEX(1200, self, varargin{:});
    end
    function varargout = variability(self,varargin)
    %VARIABILITY Get the variability.
    %
    %  char = VARIABILITY(self, char name)
    %
    %
    %One of ``"constant"``, ``"fixed"``, ``"tunable"``, ``"discrete"``,
    %``"continuous"``.
    %
    %
    %
    %See also: set_variability, causality
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lx
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3688
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L620-L627
    %
    %
      [varargout{1:nargout}] = casadiMEX(1201, self, varargin{:});
    end
    function varargout = set_variability(self,varargin)
    %SET_VARIABILITY Set the variability, if permitted.
    %
    %  SET_VARIABILITY(self, char name, char val)
    %
    %
    %For controls ``u`` (variability ``"continuous"``, causality
    %``"input"``), free parameters ``p`` (variability ``"tunable"``,
    %causality ``"parameter"``) and fixed parameters ``c`` (variability
    %``"fixed"``, causality ``"parameter"``), update variability in order to
    %change the category. Causality is updated accordingly.
    %
    %Other changes are not permitted.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); u = dae.add('u', 'input'); x = dae.add('x');
    %  >> dae.eq(dae.der(x), -u*x);
    %  >> dae.set_variability('u', 'fixed');
    %  >> isempty(dae.u()), dae.c(), dae.causality('u')
    %  1
    %  u
    %  parameter
    %  >> dae.set_variability('u', 'tunable');
    %  >> dae.p(), dae.causality('u')
    %  u
    %  parameter
    %  >> dae.set_variability('u', 'continuous');
    %  >> dae.u(), dae.causality('u')
    %  u
    %  input
    %  >> try, dae.set_variability('x', 'discrete'); catch e, msg = e.message; end
    %  >> contains(msg, 'Cannot change variability')
    %  1
    %  
    %
    %See also: variability, set_causality, set_category
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2c3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3771
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L629-L635
    %
    %
      [varargout{1:nargout}] = casadiMEX(1202, self, varargin{:});
    end
    function varargout = category(self,varargin)
    %CATEGORY Get the variable category.
    %
    %  char = CATEGORY(self, char name)
    %
    %
    %One of ``"t"``, ``"c"``, ``"p"``, ``"d"``, ``"w"``, ``"u"``,
    %``"x"``, ``"z"``, ``"q"``, ``"calculated"`` (internal helper
    %variables), or an empty string for no category.
    %
    %
    %
    %See also: categories, set_category, causality, variability
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ly
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3781
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L637-L644
    %
    %
      [varargout{1:nargout}] = casadiMEX(1203, self, varargin{:});
    end
    function varargout = set_category(self,varargin)
    %SET_CATEGORY Set the variable category, if permitted.
    %
    %  SET_CATEGORY(self, char name, char val)
    %
    %
    %The following changes are permitted:
    %
    %
    %
    %- Controls ``u`` can be changed to/from tunable parameters ``p`` or fixed parameters ``c``
    %- Differential states that do not appear in the right-hand-sides can be changed between regular states ``x``, quadrature states ``q`` and no category (empty string)
    %- A state can be made the independent variable ``t``, replacing the current one
    %
    %
    %
    %Other changes are not permitted. Causality and variability is updated
    %accordingly.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); u = dae.add('u', 'input'); x = dae.add('x'); q = dae.add('q');
    %  >> dae.eq(dae.der(x), -x); dae.eq(dae.der(q), x^2);
    %  >> dae.set_category('q', 'q');
    %  >> dae.x(), dae.q()
    %  x
    %  q
    %  >> dae.set_category('q', '');
    %  >> dae.x(), isempty(dae.q()), isempty(dae.category('q'))
    %  x
    %  1
    %  1
    %  >> dae.set_category('u', 'p');
    %  >> isempty(dae.u()), dae.p()
    %  1
    %  u
    %  >> dae.causality('u'), dae.variability('u')
    %  parameter
    %  tunable
    %  >> try, dae.set_category('x', 'q'); catch e, msg = e.message; end
    %  >> contains(msg, 'Cannot change category of x from ''x'' to ''q''')
    %  1
    %  
    %
    %See also: category, categories, set_all
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2c4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3874
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L646-L653
    %
    %
      [varargout{1:nargout}] = casadiMEX(1204, self, varargin{:});
    end
    function varargout = initial(self,varargin)
    %INITIAL Get/set the initial property.
    %
    %  char = INITIAL(self, char name)
    %
    %
    %The FMI ``initial`` attribute: ``"exact"``, ``"approx"``,
    %``"calculated"`` or ``"na"``. The default follows from causality and
    %variability per the FMI specification; it can be given with the
    %``"initial"`` option of ``add``. Other values are an error.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x', struct('initial', 'approx'));
    %  >> p = dae.add('p', 'parameter', 'tunable'); u = dae.add('u', 'input');
    %  >> dae.initial('x'), dae.initial('p'), dae.initial('u')
    %  approx
    %  exact
    %  na
    %  >> dae.set_initial('x', 'exact');
    %  >> dae.initial('x')
    %  exact
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3926
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L655-L657
    %
    %
      [varargout{1:nargout}] = casadiMEX(1205, self, varargin{:});
    end
    function varargout = set_initial(self,varargin)
    %SET_INITIAL Get/set the initial property.
    %
    %  SET_INITIAL(self, char name, char val)
    %
    %
    %The FMI ``initial`` attribute: ``"exact"``, ``"approx"``,
    %``"calculated"`` or ``"na"``. The default follows from causality and
    %variability per the FMI specification; it can be given with the
    %``"initial"`` option of ``add``. Other values are an error.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x', struct('initial', 'approx'));
    %  >> p = dae.add('p', 'parameter', 'tunable'); u = dae.add('u', 'input');
    %  >> dae.initial('x'), dae.initial('p'), dae.initial('u')
    %  approx
    %  exact
    %  na
    %  >> dae.set_initial('x', 'exact');
    %  >> dae.initial('x')
    %  exact
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2lz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3927
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L659-L661
    %
    %
      [varargout{1:nargout}] = casadiMEX(1206, self, varargin{:});
    end
    function varargout = unit(self,varargin)
    %UNIT Get/set the unit.
    %
    %  char = UNIT(self, char name)
    %
    %
    %Unit string of a variable, e.g. ``"m/s"``; empty by default. Also settable
    %with the ``"unit"`` option of ``add``.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); v = dae.add('v', struct('unit', 'm/s'));
    %  >> dae.unit('v')
    %  m/s
    %  >> dae.set_unit('v', 'km/h');
    %  >> dae.unit('v')
    %  km/h
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2m0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3972
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L663-L665
    %
    %
      [varargout{1:nargout}] = casadiMEX(1207, self, varargin{:});
    end
    function varargout = set_unit(self,varargin)
    %SET_UNIT Get/set the unit.
    %
    %  SET_UNIT(self, char name, char val)
    %
    %
    %Unit string of a variable, e.g. ``"m/s"``; empty by default. Also settable
    %with the ``"unit"`` option of ``add``.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); v = dae.add('v', struct('unit', 'm/s'));
    %  >> dae.unit('v')
    %  m/s
    %  >> dae.set_unit('v', 'km/h');
    %  >> dae.unit('v')
    %  km/h
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2m0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3973
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L667-L669
    %
    %
      [varargout{1:nargout}] = casadiMEX(1208, self, varargin{:});
    end
    function varargout = display_unit(self,varargin)
    %DISPLAY_UNIT Get/set the display unit.
    %
    %  char = DISPLAY_UNIT(self, char name)
    %
    %
    %Display unit string of a variable; empty by default. Also settable with the
    %``"display_unit"`` option of ``add``.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2m1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3983
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L671-L673
    %
    %
      [varargout{1:nargout}] = casadiMEX(1209, self, varargin{:});
    end
    function varargout = set_display_unit(self,varargin)
    %SET_DISPLAY_UNIT Get/set the display unit.
    %
    %  SET_DISPLAY_UNIT(self, char name, char val)
    %
    %
    %Display unit string of a variable; empty by default. Also settable with the
    %``"display_unit"`` option of ``add``.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2m1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L3984
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L675-L677
    %
    %
      [varargout{1:nargout}] = casadiMEX(1210, self, varargin{:});
    end
    function varargout = numel(self,varargin)
    %NUMEL Get the number of elements of a variable.
    %
    %  int = NUMEL(self, char name)
    %
    %
    %Product of the dimensions, i.e. the length of the variable's column vector
    %expression.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); m = dae.add('m', struct('dimension', [2 3]));
    %  >> dae.numel('x'), dae.numel('m')
    %  1
    %  6
    %  >> dae.dimension('m'), size(dae.var('m'))
    %  2 3
    %  6 1
    %  
    %
    %See also: dimension, var
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2m2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4027
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L679-L681
    %
    %
      [varargout{1:nargout}] = casadiMEX(1211, self, varargin{:});
    end
    function varargout = dimension(self,varargin)
    %DIMENSION Get the dimensions of a variable.
    %
    %  [int] = DIMENSION(self, char name)
    %
    %
    %The ``"dimension"`` list given to ``add`` (default ``[1]``). The
    %expression is always flattened to a column vector.
    %
    %
    %
    %See also: numel
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2m3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4037
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L683-L685
    %
    %
      [varargout{1:nargout}] = casadiMEX(1212, self, varargin{:});
    end
    function varargout = start_time(self,varargin)
    %START_TIME Get the start time.
    %
    %  double = START_TIME(self)
    %
    %
    %Start time of the default experiment: imported from the model description or
    %set with ``set_start_time``; nan when unknown.
    %
    %::
    %
    %  >> dae = DaeBuilder('m');
    %  >> fprintf('%g %g %g %g\\n', dae.start_time, dae.stop_time, dae.tolerance, dae.step_size)
    %  NaN NaN NaN NaN
    %  >> dae.set_start_time(0); dae.set_stop_time(10);
    %  >> dae.set_tolerance(1e-6); dae.set_step_size(0.01);
    %  >> fprintf('%g %g %g %g\\n', dae.start_time, dae.stop_time, dae.tolerance, dae.step_size)
    %  0 10 1e-06 0.01
    %  
    %
    %See also: set_start_time, stop_time
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2m4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4087
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L687-L694
    %
    %
      [varargout{1:nargout}] = casadiMEX(1213, self, varargin{:});
    end
    function varargout = set_start_time(self,varargin)
    %SET_START_TIME Set the start time of the default experiment.
    %
    %  SET_START_TIME(self, double val)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4090
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L696-L702
    %
    %
      [varargout{1:nargout}] = casadiMEX(1214, self, varargin{:});
    end
    function varargout = stop_time(self,varargin)
    %STOP_TIME Get the stop time of the default experiment, nan when unknown.
    %
    %  double = STOP_TIME(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4093
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L704-L711
    %
    %
      [varargout{1:nargout}] = casadiMEX(1215, self, varargin{:});
    end
    function varargout = set_stop_time(self,varargin)
    %SET_STOP_TIME Set the stop time of the default experiment.
    %
    %  SET_STOP_TIME(self, double val)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4096
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L713-L719
    %
    %
      [varargout{1:nargout}] = casadiMEX(1216, self, varargin{:});
    end
    function varargout = tolerance(self,varargin)
    %TOLERANCE Get the tolerance of the default experiment, nan when unknown.
    %
    %  double = TOLERANCE(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4099
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L721-L728
    %
    %
      [varargout{1:nargout}] = casadiMEX(1217, self, varargin{:});
    end
    function varargout = set_tolerance(self,varargin)
    %SET_TOLERANCE Set the tolerance of the default experiment.
    %
    %  SET_TOLERANCE(self, double val)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4102
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L730-L736
    %
    %
      [varargout{1:nargout}] = casadiMEX(1218, self, varargin{:});
    end
    function varargout = step_size(self,varargin)
    %STEP_SIZE Get the step size of the default experiment, nan when unknown.
    %
    %  double = STEP_SIZE(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4105
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L738-L745
    %
    %
      [varargout{1:nargout}] = casadiMEX(1219, self, varargin{:});
    end
    function varargout = set_step_size(self,varargin)
    %SET_STEP_SIZE Set the step size of the default experiment.
    %
    %  SET_STEP_SIZE(self, double val)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4108
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L747-L753
    %
    %
      [varargout{1:nargout}] = casadiMEX(1220, self, varargin{:});
    end
    function varargout = attribute(self,varargin)
    %ATTRIBUTE Get an attribute for several variables, concatenated
    %
    %  [double] = ATTRIBUTE(self, char a, {char} name)
    %
    %(``"start"``/``"value"`` per element)
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4532
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L939-L947
    %
    %
      [varargout{1:nargout}] = casadiMEX(1221, self, varargin{:});
    end
    function varargout = set_attribute(self,varargin)
    %SET_ATTRIBUTE Set an attribute, one value per variable or one value per element.
    %
    %  SET_ATTRIBUTE(self, char a, {char} name, [double] val)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4535
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L957-L964
    %
    %
      [varargout{1:nargout}] = casadiMEX(1222, self, varargin{:});
    end
    function varargout = min(self,varargin)
    %MIN Get the lower bound for several (scalar) variables.
    %
    %  [double] = MIN(self, {char} name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4539
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L975-L982
    %
    %
      [varargout{1:nargout}] = casadiMEX(1223, self, varargin{:});
    end
    function varargout = set_min(self,varargin)
    %SET_MIN Set the lower bound for several variables.
    %
    %  SET_MIN(self, {char} name, [double] val)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4542
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L992-L998
    %
    %
      [varargout{1:nargout}] = casadiMEX(1224, self, varargin{:});
    end
    function varargout = max(self,varargin)
    %MAX Get the upper bound for several (scalar) variables.
    %
    %  [double] = MAX(self, {char} name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4545
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L1009-L1016
    %
    %
      [varargout{1:nargout}] = casadiMEX(1225, self, varargin{:});
    end
    function varargout = set_max(self,varargin)
    %SET_MAX Set the upper bound for several variables.
    %
    %  SET_MAX(self, {char} name, [double] val)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4548
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L1026-L1032
    %
    %
      [varargout{1:nargout}] = casadiMEX(1226, self, varargin{:});
    end
    function varargout = nominal(self,varargin)
    %NOMINAL Get the nominal value for several (scalar) variables.
    %
    %  [double] = NOMINAL(self, {char} name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4551
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L1043-L1050
    %
    %
      [varargout{1:nargout}] = casadiMEX(1227, self, varargin{:});
    end
    function varargout = set_nominal(self,varargin)
    %SET_NOMINAL Set the nominal value for several variables.
    %
    %  SET_NOMINAL(self, {char} name, [double] val)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4554
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L1060-L1066
    %
    %
      [varargout{1:nargout}] = casadiMEX(1228, self, varargin{:});
    end
    function varargout = start(self,varargin)
    %START Get the start attribute for several variables, concatenated.
    %
    %  [double] = START(self, {char} name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4557
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L1077-L1084
    %
    %
      [varargout{1:nargout}] = casadiMEX(1229, self, varargin{:});
    end
    function varargout = set_start(self,varargin)
    %SET_START Set the start attribute for several variables.
    %
    %  SET_START(self, {char} name, [double] val)
    %
    %
    %``val`` holds either one value per variable (broadcast over the elements) or
    %one value per element of all variables concatenated; any other length is an
    %error.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2md
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4565
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L1102-L1108
    %
    %
      [varargout{1:nargout}] = casadiMEX(1230, self, varargin{:});
    end
    function varargout = set(self,varargin)
    %SET Set the current value (string) for several string variables.
    %
    %  SET(self, {char} name, [double] val)
    %  SET(self, {char} name, {char} val)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4571
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L1142-L1149
    %
    %
    %.......
    %
    %::
    %
    %  SET(self, {char} name, [double] val)
    %
    %
    %
    %Set the current value for several variables (one per variable or one per
    %element)
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4568
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L1134-L1140
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SET(self, {char} name, {char} val)
    %
    %
    %
    %Set the current value (string) for several string variables.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4571
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L1142-L1149
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1231, self, varargin{:});
    end
    function varargout = get(self,varargin)
    %GET Evaluate the values for a set of variables at the initial time, one entry
    %
    %  {GenericType} = GET(self, {char} name)
    %
    %per name.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4574
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L1155-L1196
    %
    %
      [varargout{1:nargout}] = casadiMEX(1232, self, varargin{:});
    end
    function varargout = has(self,varargin)
    %HAS Check if a particular variable exists.
    %
    %  bool = HAS(self, char name)
    %
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x');
    %  >> dae.has('x'), dae.has('der(x)'), dae.has('time')
    %  1
    %  0
    %  1
    %  >> dae.der(x), dae.has('der(x)')
    %  der(x)
    %  1
    %  
    %
    %See also: all, var
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2me
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4616
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L254-L261
    %
    %
      [varargout{1:nargout}] = casadiMEX(1233, self, varargin{:});
    end
    function varargout = all(self,varargin)
    %ALL Get a list of all variables of a particular category.
    %
    %  {char} = ALL(self)
    %  {char} = ALL(self, char cat)
    %
    %
    %Names of the members of a category in category order; empty for an empty
    %category, an unknown category name is an error. ``x()``, ``z()``, ``u()``
    %etc. are shorthands.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4677
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L272-L279
    %
    %
    %.......
    %
    %::
    %
    %  ALL(self)
    %
    %
    %
    %Get a list of all variables.
    %
    %Names of all variables in creation order, including the hidden ``"time"``
    %variable and the internal helper variables created by ``eq``, ``when``,
    %``assign`` and ``reinit``.
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); dae.eq(dae.der(x), -x);
    %  >> dae.all()
    %  time
    %  x
    %  der(x)
    %  __assign__der(x)__
    %  >> dae.all('x'), dae.all('w'), dae.all('calculated')
    %  x
    %  der(x)
    %  __assign__der(x)__
    %  
    %
    %See also: has, x, w
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4669
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L263-L270
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  ALL(self, char cat)
    %
    %
    %
    %Get a list of all variables of a particular category.
    %
    %Names of the members of a category in category order; empty for an empty
    %category, an unknown category name is an error. ``x()``, ``z()``, ``u()``
    %etc. are shorthands.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4677
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L272-L279
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1234, self, varargin{:});
    end
    function varargout = oracle(self,varargin)
    %ORACLE Get the (cached) oracle, SX or MX.
    %
    %  Function = ORACLE(self, bool sx, bool elim_w, bool lifted_calls)
    %
    %
    %The Function behind ``create`` for a symbolic model: inputs are all input
    %categories except ``c`` (whose current values are substituted), outputs are
    %all output categories, each as one concatenated vector (empty vectors for
    %empty categories). The oracle is cached and rebuilt when variables or
    %equations change. Not available for an imported FMU.
    %
    %
    %
    %Parameters:
    %    sx: Return the SX expansion of the oracle instead of the MX graph
    %    elim_w: Substitute the dependent variables ``w`` out and drop them as input
    %    lifted_calls: Replace embedded function calls in ``wdef`` by zeros, for use with ``create`` with ``lifted_calls``; incompatible with ``elim_w``
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); w = dae.add('w');
    %  >> dae.eq(w, sin(x)); dae.eq(dae.der(x), -w);
    %  >> f = dae.oracle();
    %  >> f.name(), strjoin(cellstr(f.name_in()), ' ')
    %  mx_oracle
    %  t p d w u x z q
    %  >> strjoin(cellstr(f.name_out()), ' ')
    %  ode alg quad zero ddef wdef y
    %  >> f.size1_in('w'), f.size1_in('p')
    %  2
    %  0
    %  >> g = dae.oracle(true); disp(g.class_name())
    %  SXFunction
    %  >> g = dae.oracle(false, true); disp(strjoin(cellstr(g.name_in()), ' '))
    %  t p d u x z q
    %  
    %
    %See also: create, symbolic
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4760
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L862-L869
    %
    %
      [varargout{1:nargout}] = casadiMEX(1235, self, varargin{:});
    end
    function varargout = jac_sparsity(self,varargin)
    %JAC_SPARSITY Get Jacobian sparsity.
    %
    %  Sparsity = JAC_SPARSITY(self, {char} onames, {char} inames)
    %
    %
    %Structural dependency pattern of the variables ``onames`` with respect to
    %``inames``, one row per output name and one column per input name, taken
    %from the dependency information of the model structure. This information
    %comes from an imported model description or is computed by ``export_fmu``;
    %for a symbolically constructed model it is otherwise absent and the pattern
    %has no nonzeros.
    %
    %
    %
    %Parameters:
    %    onames: Names of (derivative or output) variables
    %    inames: Names of variables to differentiate with respect to
    %
    %
    %
    %Returns:
    %    Sparsity pattern of size ``len(onames)`` by ``len(inames)``
    %
    %::
    %
    %  >> dae = DaeBuilder('m'); x = dae.add('x'); u = dae.add('u', 'input');
    %  >> dae.eq(dae.der(x), -x*u);
    %  >> dae.jac_sparsity({'der(x)'}, {'x', 'u'})
    %  1x2,0nz
    %  
    %
    %See also: load_fmi_description, export_fmu
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_6g
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L4808
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L1207-L1215
    %
    %
      [varargout{1:nargout}] = casadiMEX(1236, self, varargin{:});
    end

    function varargout = subsref(self,s)
      if strcmp(s(1).type,'()')
        ret = paren(self, s(1).subs{:});
        if numel(s)==1
          varargout{1} = ret;
        else
          [varargout{1:nargout}] = subsref(ret, s(2:end));
        end
      else
        [varargout{1:nargout}] = builtin('subsref',self,s);
      end
    end
    function n = numArgumentsFromSubscript(self,s,context)
      % One output for e.g. fprintf('%g', dae.start_time); statements keep the default
      if ~exist('OCTAVE_VERSION', 'builtin') && context==matlab.mixin.util.IndexingContext.Statement
        n = builtin('numArgumentsFromSubscript',self,s,context);
      else
        n = 1;
      end
    end
      function self = DaeBuilder(varargin)
    %DAEBUILDER 
    %
    %  new_obj = DAEBUILDER()
    %  new_obj = DAEBUILDER(char name, char path, struct opts)
    %
    %
    %.......
    %
    %::
    %
    %  DAEBUILDER()
    %
    %
    %
    %Default constructor: a null instance, not usable until assigned.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L154
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L51-L52
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DAEBUILDER(char name, char path, struct opts)
    %
    %
    %
    %Construct a DaeBuilder instance.
    %
    %Without ``path``, the instance starts empty and the model is built
    %symbolically with ``add`` and ``eq``. With ``path``, the model description
    %is imported immediately:
    %
    %
    %
    %- a directory containing ``modelDescription.xml`` (an unzipped FMU),
    %- a ``.fmu`` archive (requires a build with ``WITH_GHC_FILESYSTEM=ON``; it is unzipped to a temporary directory that is removed once nothing references it any more),
    %- a ``.bmo`` Base Modelica file (requires the ``lacemodelica``  ModelicaParser plugin).
    %
    %
    %
    %An imported standard FMU is not symbolic (``symbolic()`` is false):
    %equations are evaluated by calling the FMU binary, so ``create`` is
    %available but ``oracle``, ``eq``, ``eliminate`` etc. are not.
    %
    %
    %
    %Parameters:
    %    name: Instance name; used as default function name prefix by ``create()``, ``transition()`` and ``export_fmu``
    %    path: Model to import, see above; empty for a symbolic model
    %    opts: Options (any other key is an error): ``"debug"`` (bool, false): print debug information during import and enable FMU logging ``"fmutol"`` (double, 0): tolerance passed to the FMU ``"ignore_time"`` (bool, false): do not expose the hidden time variable of an imported model that declares no independent variable ``"detect_quad"`` (bool, false): classify differential states that do not appear in any right-hand side as quadrature states ``q`` ``"resource_serialize_mode"`` (string): how an imported FMU is serialized with functions created from it, ``"link"`` or ``"embed"`` ``"enable_ls_dae"`` (bool, true): honour the DAE layered standard of an FMU ``"enable_ls_serialization"`` (bool, true): honour the serialization layered standard of an FMU
    %        ``"debug"`` (bool, false): print debug information during import and enable FMU logging
    %        ``"fmutol"`` (double, 0): tolerance passed to the FMU
    %        ``"ignore_time"`` (bool, false): do not expose the hidden time variable of an imported model that declares no independent variable
    %        ``"detect_quad"`` (bool, false): classify differential states that do not appear in any right-hand side as quadrature states ``q``
    %        ``"resource_serialize_mode"`` (string): how an imported FMU is serialized with functions created from it, ``"link"`` or ``"embed"``
    %        ``"enable_ls_dae"`` (bool, true): honour the DAE layered standard of an FMU
    %        ``"enable_ls_serialization"`` (bool, true): honour the serialization layered standard of an FMU
    %
    %::
    %
    %  >> dae = DaeBuilder('rocket');
    %  >> dae.name(), isempty(dae.all())
    %  rocket
    %  1
    %  >> try, DaeBuilder('m', '/nonexistent/path'); failed = false; catch e, failed = true; end
    %  >> failed
    %  1
    %  >> try, DaeBuilder('m', '', struct('foo', true)); catch e, msg = e.message; end
    %  >> contains(msg, 'No such option')
    %  1
    %  
    %
    %See also: load_fmi_description, symbolic
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ko
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.hpp#L243
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dae_builder.cpp#L54-L57
    %
    %
    %.............
    %
    %
      self@casadi.SharedObject(SwigRef.Null);
      self@casadi.PrintableCommon(SwigRef.Null);
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(1237, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1238, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
  end
end
