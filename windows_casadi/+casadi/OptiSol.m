classdef  OptiSol < casadi.PrintableCommon & SwigRef
    %OPTISOL Snapshot of an Opti problem and its solution.
    %
    %
    %
    %Returned by Opti::solve and Opti::solve_limited. It is a deep copy made at
    %that moment: later set_value/set_initial/subject_to calls on the Opti do not
    %change what value() returns, so several OptiSol objects can be kept and
    %compared. The API is guaranteed to be stable.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter();
    %  >> opti.minimize((x-p)^2);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> opti.set_value(p, 1); sol1 = opti.solve();
    %  >> opti.set_value(p, 2); sol2 = opti.solve();
    %  >> sol1.value(x), sol2.value(x)
    %  1
    %  2
    %  
    %
    %Authors: Joris Gillis, Erik Lambrechts
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1v
    %
    %
    %
  methods
    function varargout = type_name(self,varargin)
    %TYPE_NAME 
    %
    %  char = TYPE_NAME(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1449, self, varargin{:});
    end
    function varargout = disp(self,varargin)
    %DISP 
    %
    %  std::ostream & = DISP(self, bool more)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1450, self, varargin{:});
    end
    function varargout = str(self,varargin)
    %STR 
    %
    %  char = STR(self, bool more)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1451, self, varargin{:});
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
    %Evaluate an expression at the solution.
    %
    %Same as Opti::value on the snapshot: variables take their optimal values,
    %parameters the values used for the solve, dual variables the multipliers.
    %``values`` overrules individual symbols for this evaluation only, e.g.
    %opti.initial() to evaluate at the initial guess.
    %
    %
    %
    %Parameters:
    %    x: Expression (MX) in the symbols of the Opti; a DM is returned as is
    %    values: Optional list of assignments var==value
    %
    %The value is a double matrix, sparse when the expression is sparse.
    %
    %
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); y = opti.variable();
    %  >> opti.minimize((y-x^2)^2); opti.subject_to(x^2+y^2==1); opti.subject_to(x+y>=1);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve();
    %  >> sol.value(x), size(sol.value(vertcat(x, y)))
    %  0.7862
    %  2 1
    %  >> sol.value(opti.f, {y==2})
    %  1.9098
    %  >> sol.value(x^2+y, opti.initial())
    %  0
    %  >> size(sol.value(jacobian(opti.g, opti.x)))
    %  2 2
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nd
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3649
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L872-L874
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(1452, self, varargin{:});
    end
    function varargout = value_variables(self,varargin)
    %VALUE_VARIABLES Get assignment expressions for the optimal solution.
    %
    %  {MX} = VALUE_VARIABLES(self)
    %
    %
    %value_variables() gives value==var for every variable, value_parameters()
    %value==par for every parameter. Pass them to Opti::set_initial /
    %Opti::set_value to warm start the next solve.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); p = opti.parameter();
    %  >> opti.minimize((x-p)^2); opti.set_value(p, 2);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve();
    %  >> vv = sol.value_variables(); vp = sol.value_parameters(); disp(vv{1}), disp(vp{1})
    %  (2==opti..._x_1)
    %  (2==opti..._p_1)
    %  >> opti.set_initial(sol.value_variables()); sol2 = opti.solve();
    %  >> s = sol2.stats(); disp(s.iter_count)
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ne
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3711
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L882-L884
    %
    %
      [varargout{1:nargout}] = casadiMEX(1453, self, varargin{:});
    end
    function varargout = value_parameters(self,varargin)
    %VALUE_PARAMETERS 
    %
    %  {MX} = VALUE_PARAMETERS(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1454, self, varargin{:});
    end
    function varargout = stats(self,varargin)
    %STATS Get the solver statistics of this solve.
    %
    %  struct = STATS(self)
    %
    %
    %The dict returned by the nlpsol/qpsol plugin, passed as-is ("success",
    %"return_status", "iter_count", ...). No stability is guaranteed for the
    %entries.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.minimize((x-1)^2);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve(); s = sol.stats(); disp(s.success), disp(s.return_status)
    %  1
    %  Solve_Succeeded
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1w
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3755
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.cpp#L890-L892
    %
    %
      [varargout{1:nargout}] = casadiMEX(1455, self, varargin{:});
    end
    function varargout = opti(self,varargin)
    %OPTI Get the Opti copy this solution belongs to.
    %
    %  Opti = OPTI(self)
    %
    %
    %An Opti holding the state at the time of the solve; opti.debug on it gives
    %the OptiAdvanced accessors. In Python this is a read-only property.
    %
    %::
    %
    %  >> opti = Opti(); x = opti.variable(); opti.minimize((x-1)^2);
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve(); o = sol.opti;
    %  >> o.return_status(), o.debug.value(x)
    %  Solve_Succeeded
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3799
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L3799-L3799
    %
    %
      [varargout{1:nargout}] = casadiMEX(1456, self, varargin{:});
    end
    function self = OptiSol(varargin)
    %OPTISOL 
    %
    %  new_obj = OPTISOL()
    %
    %
      self@casadi.PrintableCommon(SwigRef.Null);
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(1457, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1458, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
  end
end
