classdef  GenericExpressionCommon < handle
    %GENERICEXPRESSIONCOMMON Expression interface.
    %
    %   = GENERICEXPRESSIONCOMMON()
    %
    %
    %This is a common base class for SX, MX and Matrix<>, introducing a uniform
    %syntax and implementing common functionality using the curiously recurring
    %template pattern (CRTP) idiom.
    %
    %Authors: Joel Andersson
    %
    %
    %
    %
    %
  methods
    function varargout = plus(varargin)
    %PLUS Addition: (x,y) -> x + y.
    %
    %  double = PLUS(double x, double y)
    %  DM = PLUS(DM x, DM y)
    %  SX = PLUS(SX x, SX y)
    %  MX = PLUS(MX x, MX y)
    %
    %
    %Elementwise sum. The shape rules below hold for every binary operation in
    %this group (minus, times, rdivide, the comparisons, logic_and, ...):
    %
    %- both operands have the same shape, or
    %- one operand is a scalar (1-by-1), which is combined with every element, or
    %- the operands have the same number of rows and the column count of one is a multiple of the other's; the narrower one is repeated horizontally (so a column vector can be added to every column of a matrix, but a row vector cannot be added to every row). Any other combination raises an error; there is no further broadcasting. Empty matrices follow the same rules and give an empty result.
    %
    %
    %
    %The result is sparse where both operands are structurally zero; an entry
    %that is a structural zero in only one operand becomes an explicit value.
    %Operations that map (0, y) or (x, 0) to a nonzero, such as x + 1 or cos,
    %densify the result. Numeric (DM) operands are evaluated, symbolic ones (SX,
    %MX) build an expression; DM and SX or MX can be mixed, SX and MX cannot.
    %
    %::
    %
    %  >> plus(DM([1; 2]), DM([10; 20]))
    %  [11, 22]
    %  >> DM([1; 2]) + 1
    %  [2, 3]
    %  >> DM.eye(2) + DM.eye(2)
    %  [[2, 00],
    %   [00, 2]]
    %  >> DM.eye(2) + 1
    %  [[2, 1],
    %   [1, 2]]
    %  >> SX.sym('x', 2, 2) + SX.sym('y', 2)
    %  [[(x_0+y_0), (x_2+y_0)],
    %   [(x_1+y_1), (x_3+y_1)]]
    %  >> size(MX.sym('x', 2, 0) + 1)
    %  2 0
    %  >> try, DM.ones(2, 2) + DM.ones(1, 2); catch e, disp(e.message); end
    %  ...Dimension mismatch...
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_on
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L161
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L161-L163
    %
    %
     [varargout{1:nargout}] = casadiMEX(372, varargin{:});
    end
    function varargout = minus(varargin)
    %MINUS Subtraction: (x,y) -> x - y.
    %
    %  double = MINUS(double x, double y)
    %  DM = MINUS(DM x, DM y)
    %  SX = MINUS(SX x, SX y)
    %  MX = MINUS(MX x, MX y)
    %
    %
    %Elementwise difference; shape and sparsity rules as for plus. For symbolic
    %arguments, x - x with the same node simplifies to 0.
    %
    %::
    %
    %  >> minus(DM([5; 6]), DM([1; 2]))
    %  [4, 4]
    %  >> DM.eye(2) - 1
    %  [[0, -1],
    %   [-1, 0]]
    %  >> x = SX.sym('x');
    %  >> x - x
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_oo
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L221
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L221-L223
    %
    %
     [varargout{1:nargout}] = casadiMEX(373, varargin{:});
    end
    function varargout = times(varargin)
    %TIMES Elementwise multiplication: (x,y) -> x .* y.
    %
    %  double = TIMES(double x, double y)
    %  DM = TIMES(DM x, DM y)
    %  SX = TIMES(SX x, SX y)
    %  MX = TIMES(MX x, MX y)
    %
    %
    %Elementwise (Hadamard) product, not the matrix product; use mtimes for that.
    %Shape rules as for plus. The result is structurally zero wherever either
    %operand is, so the sparsity pattern is the intersection of the patterns.
    %
    %::
    %
    %  >> times(DM([1; 2]), DM([3; 4]))
    %  [3, 8]
    %  >> DM([1 2; 3 4]) .* DM([1 2; 3 4])
    %  [[1, 4],
    %   [9, 16]]
    %  >> DM([1 2; 3 4]) * DM([1 2; 3 4])
    %  [[7, 10],
    %   [15, 22]]
    %  >> DM.eye(2) .* DM.ones(2, 2)
    %  [[1, 00],
    %   [00, 1]]
    %  
    %
    %See also: mtimes
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_op
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L289
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L289-L291
    %
    %
     [varargout{1:nargout}] = casadiMEX(374, varargin{:});
    end
    function varargout = rdivide(varargin)
    %RDIVIDE Elementwise division: (x,y) -> x ./ y.
    %
    %  double = RDIVIDE(double x, double y)
    %  DM = RDIVIDE(DM x, DM y)
    %  SX = RDIVIDE(SX x, SX y)
    %  MX = RDIVIDE(MX x, MX y)
    %
    %
    %Elementwise quotient, not a linear solve; use solve or mldivide for that.
    %Shape rules as for plus. Division by zero follows IEEE arithmetic (inf or
    %nan), no error is raised. Structural zeros of ``x`` stay structural zeros;
    %dividing by a sparse ``y`` densifies.
    %
    %::
    %
    %  >> rdivide(DM([1; 2]), 4)
    %  [0.25, 0.5]
    %  >> DM([1; 2]) ./ DM([4; 8])
    %  [0.25, 0.25]
    %  >> 1 ./ DM.eye(2)
    %  [[1, inf],
    %   [inf, 1]]
    %  >> DM.eye(2) ./ 2
    %  [[0.5, 00],
    %   [00, 0.5]]
    %  
    %
    %See also: mldivide, mrdivide, solve
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_oq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L360
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L360-L362
    %
    %
     [varargout{1:nargout}] = casadiMEX(375, varargin{:});
    end
    function varargout = ldivide(varargin)
    %LDIVIDE 
    %
    %  double = LDIVIDE(double x, double y)
    %  DM = LDIVIDE(DM x, DM y)
    %  SX = LDIVIDE(SX x, SX y)
    %  MX = LDIVIDE(MX x, MX y)
    %
    %
     [varargout{1:nargout}] = casadiMEX(376, varargin{:});
    end
    function varargout = lt(varargin)
    %LT Logical less than: (x,y) -> x < y.
    %
    %  double = LT(double x, double y)
    %  DM = LT(DM x, DM y)
    %  SX = LT(SX x, SX y)
    %  MX = LT(MX x, MX y)
    %
    %
    %Elementwise comparison; shape rules as for plus. Every comparison in this
    %group returns a matrix of the same type as the operands with entries 1
    %(true) and 0 (false): for DM a numeric 0/1 matrix, not a boolean, and for SX
    %and MX a symbolic expression that is only decided at evaluation time.
    %Comparisons with NaN are false. The result is sparse where both operands are
    %structurally zero (0 < 0 is false).
    %
    %::
    %
    %  >> lt(DM([1; 2; 3]), 2)
    %  [1, 0, 0]
    %  >> DM([1; 2; 3]) < DM([3; 2; 1])
    %  [1, 0, 0]
    %  >> SX.sym('x', 2) < SX.sym('y', 2)
    %  [(x_0<y_0), (x_1<y_1)]
    %  >> DM.eye(2) < 1
    %  [[0, 1],
    %   [1, 0]]
    %  
    %
    %See also: le, gt, ge, eq, ne, if_else
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_or
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L428
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L428-L430
    %
    %
     [varargout{1:nargout}] = casadiMEX(377, varargin{:});
    end
    function varargout = le(varargin)
    %LE Logical less or equal to: (x,y) -> x <= y.
    %
    %  double = LE(double x, double y)
    %  DM = LE(DM x, DM y)
    %  SX = LE(SX x, SX y)
    %  MX = LE(MX x, MX y)
    %
    %
    %Elementwise comparison with 0/1 result, see lt. Chained inequalities such as
    %lb <= (x <= ub) are recognised by Opti as bound constraints.
    %
    %::
    %
    %  >> le(DM([1; 2; 3]), 2)
    %  [1, 1, 0]
    %  >> x = SX.sym('x');
    %  >> x <= x
    %  1
    %  
    %
    %See also: lt
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_os
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L478
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L478-L480
    %
    %
     [varargout{1:nargout}] = casadiMEX(378, varargin{:});
    end
    function varargout = gt(varargin)
    %GT Logical greater than: (x,y) -> x > y.
    %
    %  double = GT(double x, double y)
    %  DM = GT(DM x, DM y)
    %  SX = GT(SX x, SX y)
    %  MX = GT(MX x, MX y)
    %
    %
    %Elementwise comparison with 0/1 result, see lt. Implemented as y < x, which
    %is how a symbolic expression prints.
    %
    %::
    %
    %  >> gt(DM([1; 2; 3]), 2)
    %  [0, 0, 1]
    %  >> SX.sym('x') > SX.sym('y')
    %  (y<x)
    %  
    %
    %See also: lt
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ot
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L525
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L525-L527
    %
    %
     [varargout{1:nargout}] = casadiMEX(379, varargin{:});
    end
    function varargout = ge(varargin)
    %GE Logical greater or equal to: (x,y) -> x >= y.
    %
    %  double = GE(double x, double y)
    %  DM = GE(DM x, DM y)
    %  SX = GE(SX x, SX y)
    %  MX = GE(MX x, MX y)
    %
    %
    %Elementwise comparison with 0/1 result, see lt. Implemented as y <= x.
    %
    %::
    %
    %  >> ge(DM([1; 2; 3]), 2)
    %  [0, 1, 1]
    %  >> MX.sym('x') >= MX.sym('y')
    %  (y<=x)
    %  
    %
    %See also: lt
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ou
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L571
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L571-L573
    %
    %
     [varargout{1:nargout}] = casadiMEX(380, varargin{:});
    end
    function varargout = eq(varargin)
    %EQ Logical equal to: (x,y) -> x == y.
    %
    %  double = EQ(double x, double y)
    %  DM = EQ(DM x, DM y)
    %  SX = EQ(SX x, SX y)
    %  MX = EQ(MX x, MX y)
    %
    %
    %Elementwise comparison with 0/1 result, see lt: this is value equality of
    %the entries, not identity of expressions; use is_equal to test whether two
    %symbolic expressions are the same. For symbolic operands x == x with the
    %same node simplifies to 1. NaN is not equal to anything, including itself.
    %
    %::
    %
    %  >> eq(DM([1; 2; 3]), 2)
    %  [0, 1, 0]
    %  >> DM.eye(2) == DM([1 0; 0 1])
    %  [[1, 1],
    %   [1, 1]]
    %  >> x = SX.sym('x');
    %  >> x == x, x == SX.sym('x')
    %  1
    %  (x==x)
    %  >> DM(nan) == DM(nan)
    %  0
    %  
    %
    %See also: ne, is_equal
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ov
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L641
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L641-L643
    %
    %
     [varargout{1:nargout}] = casadiMEX(381, varargin{:});
    end
    function varargout = ne(varargin)
    %NE Logical not equal to: (x,y) -> x != y.
    %
    %  double = NE(double x, double y)
    %  DM = NE(DM x, DM y)
    %  SX = NE(SX x, SX y)
    %  MX = NE(MX x, MX y)
    %
    %
    %Elementwise comparison with 0/1 result, see lt and eq. For symbolic operands
    %x != x with the same node simplifies to 0, so it cannot be used to detect
    %NaN symbolically.
    %
    %::
    %
    %  >> ne(DM([1; 2; 3]), 2)
    %  [1, 0, 1]
    %  >> x = MX.sym('x');
    %  >> x ~= x
    %  0
    %  
    %
    %See also: eq
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ow
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L691
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L691-L693
    %
    %
     [varargout{1:nargout}] = casadiMEX(382, varargin{:});
    end
    function varargout = and(varargin)
    %AND Logical ``and``
    %
    %  double = AND(double x, double y)
    %  DM = AND(DM x, DM y)
    %  SX = AND(SX x, SX y)
    %  MX = AND(MX x, MX y)
    %
    %
    %Returns (an expression evaluating to) 1 where both entries are nonzero and 0
    %otherwise, elementwise
    %
    %Any nonzero value, including NaN, counts as true. Shape rules as for plus;
    %the result is structurally zero wherever either operand is. The Python
    %keyword ``and`` does not work on matrices (it needs a single truth value);
    %use this function.
    %
    %::
    %
    %   >> DM([1; 2; 0]) & DM([3; 0; 0])
    %   [1, 0, 0]
    %   >> SX.sym('x') & SX.sym('y')
    %   (x&&y)
    %   >> and(DM.eye(2), DM.ones(2, 2))
    %   [[1, 00],
    %    [00, 1]]
    %
    %See also: logic_or, logic_not
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ox
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L753
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L753-L755
    %
    %
     [varargout{1:nargout}] = casadiMEX(383, varargin{:});
    end
    function varargout = or(varargin)
    %OR Logical ``or``
    %
    %  double = OR(double x, double y)
    %  DM = OR(DM x, DM y)
    %  SX = OR(SX x, SX y)
    %  MX = OR(MX x, MX y)
    %
    %
    %returns (an expression evaluating to) 1 where at least one entry is nonzero
    %and 0 otherwise, elementwise
    %
    %Shape rules as for plus; the result is structurally zero where both operands
    %are.
    %
    %::
    %
    %   >> DM([1; 0; 0]) | DM([0; 0; 2])
    %   [1, 0, 1]
    %   >> or(MX.sym('x'), MX.sym('y'))
    %   (x||y)
    %
    %See also: logic_and, logic_not
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_oy
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L802
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L802-L804
    %
    %
     [varargout{1:nargout}] = casadiMEX(384, varargin{:});
    end
    function varargout = not(varargin)
    %NOT Logical ``not`` x -> !x.
    %
    %  double = NOT(double x)
    %  DM = NOT(DM x)
    %  SX = NOT(SX x)
    %  MX = NOT(MX x)
    %
    %
    %Returns (an expression evaluating to) 1 where the entry is zero and 0
    %otherwise, elementwise
    %
    %Structural zeros map to 1, so a sparse input gives a dense result. The
    %Python keyword ``not`` does not work on matrices; use this function.
    %
    %::
    %
    %  >> ~DM([1; 0; -1])
    %  [0, 1, 0]
    %  >> not(DM.eye(2))
    %  [[0, 1],
    %   [1, 0]]
    %  >> ~SX.sym('x')
    %  (!x)
    %  
    %
    %See also: logic_and, logic_or
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_oz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L863
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L863-L865
    %
    %
     [varargout{1:nargout}] = casadiMEX(385, varargin{:});
    end
    function varargout = abs(varargin)
    %ABS Absolute value: x -> abs(x)
    %
    %  double = ABS(double x)
    %  DM = ABS(DM x)
    %  SX = ABS(SX x)
    %  MX = ABS(MX x)
    %
    %
    %Elementwise; structural zeros are preserved. The unary functions of this
    %group operate on every entry, keep the shape and build a symbolic expression
    %for SX and MX. Those that map 0 to 0 (abs, sqrt, sin, tan, atan, asin, sinh,
    %tanh, asinh, atanh, floor, ceil, sign, erf, erfinv, log1p, expm1) keep the
    %sparsity pattern; the others (cos, cosh, exp, log, log10, acos, acosh,
    %logic_not) return a dense result. Named fabs in Python, where the built-in
    %abs also applies.
    %
    %::
    %
    %  >> abs(DM([-1; 0; 2]))
    %  [1, 0, 2]
    %  >> abs(-DM.eye(2))
    %  [[1, 00],
    %   [00, 1]]
    %  >> abs(SX.sym('x'))
    %  fabs(x)
    %  
    %
    %See also: sign, copysign
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_p0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L925
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L925-L927
    %
    %
     [varargout{1:nargout}] = casadiMEX(386, varargin{:});
    end
    function varargout = sqrt(varargin)
    %SQRT Square root: x -> sqrt(x)
    %
    %  double = SQRT(double x)
    %  DM = SQRT(DM x)
    %  SX = SQRT(SX x)
    %  MX = SQRT(MX x)
    %
    %
    %Elementwise; sparsity preserved. A negative argument gives NaN, no error is
    %raised. A symbolic power x**0.5 simplifies to sqrt(x).
    %
    %::
    %
    %  >> sqrt(DM([4; 9]))
    %  [2, 3]
    %  >> SX.sym('x').^0.5
    %  sqrt(x)
    %  
    %
    %See also: sq, pow
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_p1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L972
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L972-L974
    %
    %
     [varargout{1:nargout}] = casadiMEX(387, varargin{:});
    end
    function varargout = sin(varargin)
    %SIN Sine: x -> sin(x)
    %
    %  double = SIN(double x)
    %  DM = SIN(DM x)
    %  SX = SIN(SX x)
    %  MX = SIN(MX x)
    %
    %
    %Elementwise; sparsity preserved (sin(0) == 0).
    %
    %::
    %
    %  >> sin(DM.eye(2))
    %  [[0.841471, 00],
    %   [00, 0.841471]]
    %  >> sin(MX.sym('x', 2))
    %  sin(x)
    %  
    %
    %See also: cos, tan, asin
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_p3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1058
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1058-L1060
    %
    %
     [varargout{1:nargout}] = casadiMEX(388, varargin{:});
    end
    function varargout = cos(varargin)
    %COS Cosine: x -> cos(x)
    %
    %  double = COS(double x)
    %  DM = COS(DM x)
    %  SX = COS(SX x)
    %  MX = COS(MX x)
    %
    %
    %Elementwise; structural zeros become 1, so the result is dense.
    %
    %::
    %
    %  >> cos(DM.eye(2))
    %  [[0.540302, 1],
    %   [1, 0.540302]]
    %  >> cos(SX.sym('s', Sparsity.diag(2)))
    %  @1=1,
    %  [[cos(s_0), @1],
    %   [@1, cos(s_1)]]
    %  
    %
    %See also: sin, tan, acos
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_p4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1112
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1112-L1114
    %
    %
     [varargout{1:nargout}] = casadiMEX(389, varargin{:});
    end
    function varargout = tan(varargin)
    %TAN Tangent: x -> tan(x)
    %
    %  double = TAN(double x)
    %  DM = TAN(DM x)
    %  SX = TAN(SX x)
    %  MX = TAN(MX x)
    %
    %
    %Elementwise; sparsity preserved.
    %
    %::
    %
    %  >> tan(DM([0; 1]))
    %  [0, 1.55741]
    %  
    %
    %See also: atan, sin, cos
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_p5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1149
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1149-L1151
    %
    %
     [varargout{1:nargout}] = casadiMEX(390, varargin{:});
    end
    function varargout = atan(varargin)
    %ATAN Arc tangent: x -> atan(x)
    %
    %  double = ATAN(double x)
    %  DM = ATAN(DM x)
    %  SX = ATAN(SX x)
    %  MX = ATAN(MX x)
    %
    %
    %Elementwise; sparsity preserved. Result in (-pi/2, pi/2); use atan2 for a
    %quadrant-aware angle.
    %
    %::
    %
    %  >> atan(DM([0; 1]))
    %  [0, 0.785398]
    %  
    %
    %See also: atan2, tan
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_p6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1187
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1187-L1189
    %
    %
     [varargout{1:nargout}] = casadiMEX(391, varargin{:});
    end
    function varargout = asin(varargin)
    %ASIN Arc sine: x -> asin(x)
    %
    %  double = ASIN(double x)
    %  DM = ASIN(DM x)
    %  SX = ASIN(SX x)
    %  MX = ASIN(MX x)
    %
    %
    %Elementwise; sparsity preserved. Arguments outside [-1, 1] give NaN.
    %
    %::
    %
    %  >> asin(DM([0; 1]))
    %  [0, 1.5708]
    %  
    %
    %See also: sin, acos
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_p7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1224
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1224-L1226
    %
    %
     [varargout{1:nargout}] = casadiMEX(392, varargin{:});
    end
    function varargout = acos(varargin)
    %ACOS Arc cosine: x -> acos(x)
    %
    %  double = ACOS(double x)
    %  DM = ACOS(DM x)
    %  SX = ACOS(SX x)
    %  MX = ACOS(MX x)
    %
    %
    %Elementwise; the result is dense (acos(0) == pi/2). Arguments outside [-1,
    %1] give NaN.
    %
    %::
    %
    %  >> acos(DM([0; 1]))
    %  [1.5708, 0]
    %  
    %
    %See also: cos, asin
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_p8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1261
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1261-L1263
    %
    %
     [varargout{1:nargout}] = casadiMEX(393, varargin{:});
    end
    function varargout = tanh(varargin)
    %TANH Hyperbolic tangent: x -> tanh(x)
    %
    %  double = TANH(double x)
    %  DM = TANH(DM x)
    %  SX = TANH(SX x)
    %  MX = TANH(MX x)
    %
    %
    %Elementwise; sparsity preserved.
    %
    %::
    %
    %  >> tanh(DM([0; 1]))
    %  [0, 0.761594]
    %  
    %
    %See also: atanh, sinh, cosh
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_p9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1298
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1298-L1300
    %
    %
     [varargout{1:nargout}] = casadiMEX(394, varargin{:});
    end
    function varargout = sinh(varargin)
    %SINH Hyperbolic sin: x -> sinh(x)
    %
    %  double = SINH(double x)
    %  DM = SINH(DM x)
    %  SX = SINH(SX x)
    %  MX = SINH(MX x)
    %
    %
    %Elementwise; sparsity preserved.
    %
    %::
    %
    %  >> sinh(DM([0; 1]))
    %  [0, 1.1752]
    %  
    %
    %See also: asinh, cosh, tanh
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pa
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1335
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1335-L1337
    %
    %
     [varargout{1:nargout}] = casadiMEX(395, varargin{:});
    end
    function varargout = cosh(varargin)
    %COSH Hyperbolic cosine: x -> cosh(x)
    %
    %  double = COSH(double x)
    %  DM = COSH(DM x)
    %  SX = COSH(SX x)
    %  MX = COSH(MX x)
    %
    %
    %Elementwise; the result is dense (cosh(0) == 1).
    %
    %::
    %
    %  >> cosh(DM([0; 1]))
    %  [1, 1.54308]
    %  
    %
    %See also: acosh, sinh, tanh
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1372
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1372-L1374
    %
    %
     [varargout{1:nargout}] = casadiMEX(396, varargin{:});
    end
    function varargout = atanh(varargin)
    %ATANH Inverse hyperbolic tangent: x -> atanh(x)
    %
    %  double = ATANH(double x)
    %  DM = ATANH(DM x)
    %  SX = ATANH(SX x)
    %  MX = ATANH(MX x)
    %
    %
    %Elementwise; sparsity preserved. Defined for |x| < 1, infinite at +-1.
    %
    %::
    %
    %  >> atanh(DM([0; 0.5]))
    %  [0, 0.549306]
    %  
    %
    %See also: tanh
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1409
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1409-L1411
    %
    %
     [varargout{1:nargout}] = casadiMEX(397, varargin{:});
    end
    function varargout = asinh(varargin)
    %ASINH Inverse hyperbolic sin: x -> asinh(x)
    %
    %  double = ASINH(double x)
    %  DM = ASINH(DM x)
    %  SX = ASINH(SX x)
    %  MX = ASINH(MX x)
    %
    %
    %Elementwise; sparsity preserved.
    %
    %::
    %
    %  >> asinh(DM([-1; 1]))
    %  [-0.881374, 0.881374]
    %  
    %
    %See also: sinh
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pd
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1446
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1446-L1448
    %
    %
     [varargout{1:nargout}] = casadiMEX(398, varargin{:});
    end
    function varargout = acosh(varargin)
    %ACOSH Inverse hyperbolic cosine: x -> acosh(x)
    %
    %  double = ACOSH(double x)
    %  DM = ACOSH(DM x)
    %  SX = ACOSH(SX x)
    %  MX = ACOSH(MX x)
    %
    %
    %Elementwise; the result is dense. Defined for x >= 1, NaN below.
    %
    %::
    %
    %  >> acosh(DM([1; 2]))
    %  [0, 1.31696]
    %  
    %
    %See also: cosh
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pe
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1483
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1483-L1485
    %
    %
     [varargout{1:nargout}] = casadiMEX(399, varargin{:});
    end
    function varargout = exp(varargin)
    %EXP Elementwise exponential: x -> exp(x)
    %
    %  double = EXP(double x)
    %  DM = EXP(DM x)
    %  SX = EXP(SX x)
    %  MX = EXP(MX x)
    %
    %
    %Elementwise; the result is dense (exp(0) == 1).
    %
    %::
    %
    %  >> exp(DM.eye(2))
    %  [[2.71828, 1],
    %   [1, 2.71828]]
    %  >> exp(MX.sym('m', Sparsity.diag(2)))
    %  exp(dense(m))
    %  
    %
    %See also: log, expm1
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1531
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1531-L1533
    %
    %
     [varargout{1:nargout}] = casadiMEX(400, varargin{:});
    end
    function varargout = log(varargin)
    %LOG Natural logarithm: x -> log(x)
    %
    %  double = LOG(double x)
    %  DM = LOG(DM x)
    %  SX = LOG(SX x)
    %  MX = LOG(MX x)
    %
    %
    %Elementwise; the result is dense with -inf at structural zeros. Negative
    %arguments give NaN; no error is raised.
    %
    %::
    %
    %  >> log(DM([1; 0]))
    %  [0, -inf]
    %  >> log(SX.sym('x'))
    %  log(x)
    %  
    %
    %See also: exp, log10, log1p
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1575
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1575-L1577
    %
    %
     [varargout{1:nargout}] = casadiMEX(401, varargin{:});
    end
    function varargout = log10(varargin)
    %LOG10 Base-10 logarithm: x -> log10(x)
    %
    %  double = LOG10(double x)
    %  DM = LOG10(DM x)
    %  SX = LOG10(SX x)
    %  MX = LOG10(MX x)
    %
    %
    %Computed as log(x) * (1 / log(10)); there is no dedicated operation, which
    %is visible in symbolic expressions. Dense result like log.
    %
    %::
    %
    %  >> log10(DM([1; 10; 1000]))
    %  [0, 1, 3]
    %  >> log10(SX.sym('x'))
    %  (0.434294*log(x))
    %  
    %
    %See also: log
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ph
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1619
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1619-L1621
    %
    %
     [varargout{1:nargout}] = casadiMEX(402, varargin{:});
    end
    function varargout = log1p(varargin)
    %LOG1P Precision variant for natural logarithm: x -> log(x+1)
    %
    %  double = LOG1P(double x)
    %  DM = LOG1P(DM x)
    %  SX = LOG1P(SX x)
    %  MX = LOG1P(MX x)
    %
    %
    %Elementwise; accurate for small x where log(1 + x) would lose digits.
    %Sparsity preserved (log1p(0) == 0).
    %
    %::
    %
    %  >> log1p(DM([0; 1e-10]))
    %  [0, 1e-10]
    %  >> log1p(SX.sym('x'))
    %  log1p(x)
    %  
    %
    %See also: log, expm1
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pi
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1663
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1663-L1665
    %
    %
     [varargout{1:nargout}] = casadiMEX(403, varargin{:});
    end
    function varargout = expm1(varargin)
    %EXPM1 Precision variant for elementwise exponential: x -> exp(x)-1.
    %
    %  double = EXPM1(double x)
    %  DM = EXPM1(DM x)
    %  SX = EXPM1(SX x)
    %  MX = EXPM1(MX x)
    %
    %
    %Elementwise; accurate for small x where exp(x) - 1 would lose digits.
    %Sparsity preserved (expm1(0) == 0).
    %
    %::
    %
    %  >> expm1(DM([0; 1e-10]))
    %  [0, 1e-10]
    %  
    %
    %See also: exp, log1p
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1701
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1701-L1703
    %
    %
     [varargout{1:nargout}] = casadiMEX(404, varargin{:});
    end
    function varargout = floor(varargin)
    %FLOOR Round down to nearest integer: x -> floor(x)
    %
    %  double = FLOOR(double x)
    %  DM = FLOOR(DM x)
    %  SX = FLOOR(SX x)
    %  MX = FLOOR(MX x)
    %
    %
    %Elementwise, towards minus infinity; sparsity preserved. The derivative is
    %zero everywhere. Floor division x // y in Python is floor(x / y).
    %
    %::
    %
    %  >> floor(DM([-1.5; 1.5]))
    %  [-2, 1]
    %  >> floor(DM([7; -7]) ./ 2)
    %  [3, -4]
    %  >> floor(SX.sym('x') / 2)
    %  floor((x/2))
    %  
    %
    %See also: ceil, sign
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1751
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1751-L1753
    %
    %
     [varargout{1:nargout}] = casadiMEX(405, varargin{:});
    end
    function varargout = ceil(varargin)
    %CEIL Round up to nearest integer: x -> ceil(x)
    %
    %  double = CEIL(double x)
    %  DM = CEIL(DM x)
    %  SX = CEIL(SX x)
    %  MX = CEIL(MX x)
    %
    %
    %Elementwise, towards plus infinity; sparsity preserved. The derivative is
    %zero everywhere.
    %
    %::
    %
    %  >> ceil(DM([-1.5; 1.5]))
    %  [-1, 2]
    %  
    %
    %See also: floor
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pl
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1789
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1789-L1791
    %
    %
     [varargout{1:nargout}] = casadiMEX(406, varargin{:});
    end
    function varargout = erf(varargin)
    %ERF Error function: x -> erf(x)
    %
    %  double = ERF(double x)
    %  DM = ERF(DM x)
    %  SX = ERF(SX x)
    %  MX = ERF(MX x)
    %
    %
    %Elementwise; sparsity preserved (erf(0) == 0). Range (-1, 1).
    %
    %::
    %
    %  >> erf(DM([0; 1]))
    %  [0, 0.842701]
    %  
    %
    %See also: erfinv
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pm
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1826
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1826-L1828
    %
    %
     [varargout{1:nargout}] = casadiMEX(407, varargin{:});
    end
    function varargout = erfinv(varargin)
    %ERFINV Inverse error function: x -> erfinv(x)
    %
    %  double = ERFINV(double x)
    %  DM = ERFINV(DM x)
    %  SX = ERFINV(SX x)
    %  MX = ERFINV(MX x)
    %
    %
    %Elementwise; sparsity preserved. Defined on [-1, 1] with erfinv(+-1)
    %infinite; arguments outside give NaN.
    %
    %::
    %
    %  >> erfinv(DM([0; 0.5; 1]))
    %  [0, 0.476936, inf]
    %  
    %
    %See also: erf
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pn
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1864
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1864-L1866
    %
    %
     [varargout{1:nargout}] = casadiMEX(408, varargin{:});
    end
    function varargout = sign(varargin)
    %SIGN Sign function:
    %
    %  double = SIGN(double x)
    %  DM = SIGN(DM x)
    %  SX = SIGN(SX x)
    %  MX = SIGN(MX x)
    %
    %
    %sign(x) := -1 for x<0 sign(x) := 1 for x>0, sign(0) := 0 sign(NaN) := NaN
    %
    %Elementwise; sparsity preserved. The derivative is zero everywhere.
    %
    %::
    %
    %  >> sign(DM([-2; 0; 3]))
    %  [-1, 0, 1]
    %  >> sign(SX.sym('x'))
    %  sign(x)
    %  
    %
    %See also: abs, copysign
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_po
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1912
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1912-L1914
    %
    %
     [varargout{1:nargout}] = casadiMEX(409, varargin{:});
    end
    function varargout = power(varargin)
    %POWER Elementwise power: (x,y) -> x.^y.
    %
    %  double = POWER(double x, double n)
    %  DM = POWER(DM x, DM n)
    %  SX = POWER(SX x, SX n)
    %  MX = POWER(MX x, MX n)
    %
    %
    %Elementwise; shape rules as for plus. Named power in Python, where the **
    %operator maps to it as well. A constant exponent is simplified symbolically:
    %integer powers become repeated squaring and multiplication, 0.5 becomes
    %sqrt, -1 a reciprocal, other constants a constpow operation. Structural
    %zeros of ``x`` stay zero for a nonzero exponent; x**0 is dense (0**0 == 1).
    %
    %::
    %
    %  >> power(DM([1; 2; 3]), 2)
    %  [1, 4, 9]
    %  >> DM([1; 2; 3]).^DM([3; 2; 1]), 2.^DM([1; 2; 3])
    %  [1, 4, 3]
    %  [2, 4, 8]
    %  >> x = SX.sym('x');
    %  >> x.^2, x.^3, x.^-1, x.^x
    %  sq(x)
    %  (x*sq(x))
    %  (1./x)
    %  pow(x,x)
    %  >> x.^2.5
    %  pow(x,2.5)
    %  
    %
    %See also: sq, sqrt, constpow, mpower
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pp
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1978
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L1978-L1980
    %
    %
     [varargout{1:nargout}] = casadiMEX(410, varargin{:});
    end
    function varargout = rem(varargin)
    %REM Remainder after division: (x,y) -> fmod(x,y)
    %
    %  double = REM(double x, double y)
    %  DM = REM(DM x, DM y)
    %  SX = REM(SX x, SX y)
    %  MX = REM(MX x, MX y)
    %
    %
    %This Function follows the convention of
    %https://en.cppreference.com/w/c/numeric/math/fmod:  the result has the sign
    %of ``x`` and magnitude below |y|.
    %
    %This is equivalent to Python's numpy.fmod and Matlab's rem. It differs from
    %the Python operator x % y on these objects, which follows the Python
    %convention x - y*floor(x/y) (result with the sign of ``y``). Elementwise,
    %shape rules as for plus; structural zeros of ``x`` stay zero. A zero divisor
    %gives NaN.
    %
    %::
    %
    %  >> x = DM([5; 5; -5; -5]); y = DM([3; -3; 3; -3]);
    %  >> fmod(x, y)
    %  [2, 2, -2, -2]
    %  >> rem(x, y)
    %  [2, 2, -2, -2]
    %  >> x - y .* floor(x ./ y)
    %  [2, -1, 1, -2]
    %  >> rem(SX.sym('x'), 2)
    %  fmod(x,2)
    %  
    %
    %See also: remainder, floor  Extra doc:
    %https://github.com/casadi/casadi/wiki/L_pq
    %
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2036
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2036-L2038
    %
    %
     [varargout{1:nargout}] = casadiMEX(411, varargin{:});
    end
    function varargout = fmod(varargin)
    %FMOD Remainder after division: (x,y) -> fmod(x,y)
    %
    %  double = FMOD(double x, double y)
    %  DM = FMOD(DM x, DM y)
    %  SX = FMOD(SX x, SX y)
    %  MX = FMOD(MX x, MX y)
    %
    %
    %This Function follows the convention of
    %https://en.cppreference.com/w/c/numeric/math/fmod:  the result has the sign
    %of ``x`` and magnitude below |y|.
    %
    %This is equivalent to Python's numpy.fmod and Matlab's rem. It differs from
    %the Python operator x % y on these objects, which follows the Python
    %convention x - y*floor(x/y) (result with the sign of ``y``). Elementwise,
    %shape rules as for plus; structural zeros of ``x`` stay zero. A zero divisor
    %gives NaN.
    %
    %::
    %
    %  >> x = DM([5; 5; -5; -5]); y = DM([3; -3; 3; -3]);
    %  >> fmod(x, y)
    %  [2, 2, -2, -2]
    %  >> rem(x, y)
    %  [2, 2, -2, -2]
    %  >> x - y .* floor(x ./ y)
    %  [2, -1, 1, -2]
    %  >> rem(SX.sym('x'), 2)
    %  fmod(x,2)
    %  
    %
    %See also: remainder, floor  Extra doc:
    %https://github.com/casadi/casadi/wiki/L_pq
    %
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2042
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2042-L2044
    %
    %
     [varargout{1:nargout}] = casadiMEX(412, varargin{:});
    end
    function varargout = remainder(varargin)
    %REMAINDER Remainder after division: (x,y) -> remainder(x,y)
    %
    %  double = REMAINDER(double x, double y)
    %  DM = REMAINDER(DM x, DM y)
    %  SX = REMAINDER(SX x, SX y)
    %  MX = REMAINDER(MX x, MX y)
    %
    %
    %This Function follows the convention of
    %https://en.cppreference.com/w/c/numeric/math/remainder:  x - n*y with n the
    %integer nearest to x/y (ties to even), so the result lies in [-|y|/2,
    %|y|/2].
    %
    %Notably:
    %
    %- remainder(5,3) -> -1
    %- remainder(5,-3) -> -1
    %- remainder(-5,3) -> 1
    %- remainder(-5,-3) -> 1
    %
    %
    %
    %This is equivalent to Python's math.remainder. There is no equivalence in
    %Matlab. Elementwise, shape rules as for plus; structural zeros of ``x`` stay
    %zero.
    %
    %::
    %
    %  >> remainder(DM([5; 5; -5; -5]), DM([3; -3; 3; -3]))
    %  [-1, -1, 1, 1]
    %  >> remainder(DM([2.5; 3.5]), 2)
    %  [0.5, -0.5]
    %  >> remainder(MX.sym('x'), 2)
    %  remainder(x,2)
    %  
    %
    %See also: fmod  Extra doc: https://github.com/casadi/casadi/wiki/L_24x
    %
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2099
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2099-L2101
    %
    %
     [varargout{1:nargout}] = casadiMEX(413, varargin{:});
    end
    function varargout = atan2(varargin)
    %ATAN2 Two argument arc tangent: (y,x) -> atan2(y,x)
    %
    %  double = ATAN2(double x, double y)
    %  DM = ATAN2(DM x, DM y)
    %  SX = ATAN2(SX x, SX y)
    %  MX = ATAN2(MX x, MX y)
    %
    %
    %theta = atan2(y,x) corresponds to x = r cos(theta), y = r sin(theta)
    %
    %Angle in (-pi, pi] of the point (x, y), taking the quadrant into account;
    %the first argument is the y coordinate, as in C and numpy. Elementwise,
    %shape rules as for plus. atan2(0, 0) is 0.
    %
    %::
    %
    %   >> atan2(DM([1; -1; 0]), DM([-1; -1; 1]))
    %   [2.35619, -2.35619, 0]
    %   >> atan2(SX.sym('y'), SX.sym('x'))
    %   atan2(y,x)
    %
    %See also: atan
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pr
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2146
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2146-L2148
    %
    %
     [varargout{1:nargout}] = casadiMEX(414, varargin{:});
    end
    function varargout = fmin(varargin)
    %FMIN Smallest of two values: (x,y) -> min(x,y)
    %
    %  double = FMIN(double x, double y)
    %  DM = FMIN(DM x, DM y)
    %  SX = FMIN(SX x, SX y)
    %  MX = FMIN(MX x, MX y)
    %
    %
    %Elementwise minimum; shape rules as for plus. Follows C fmin: when one
    %operand is NaN the other is returned, NaN results only when both are NaN.
    %The derivative is 1 with respect to the smaller operand (split evenly on
    %ties). The sparsity pattern is kept where both operands are structurally
    %zero; fmin with a negative scalar densifies. For the minimum over the
    %entries of one matrix use mmin.
    %
    %::
    %
    %  >> fmin(DM([1; 5]), DM([3; 2]))
    %  [1, 2]
    %  >> min(DM([1; 5]), DM([3; 2]))
    %  [1, 2]
    %  >> fmin(DM([1; nan]), DM([nan; 2]))
    %  [1, 2]
    %  >> fmin(DM.eye(2), 1)
    %  [[1, 00],
    %   [00, 1]]
    %  >> min(SX.sym('x'), SX.sym('y'))
    %  fmin(x,y)
    %  
    %
    %See also: fmax, mmin
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pt
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2232
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2232-L2234
    %
    %
     [varargout{1:nargout}] = casadiMEX(415, varargin{:});
    end
    function varargout = fmax(varargin)
    %FMAX Largest of two values: (x,y) -> max(x,y)
    %
    %  double = FMAX(double x, double y)
    %  DM = FMAX(DM x, DM y)
    %  SX = FMAX(SX x, SX y)
    %  MX = FMAX(MX x, MX y)
    %
    %
    %Elementwise maximum; shape rules as for plus. Follows C fmax: when one
    %operand is NaN the other is returned. The derivative is 1 with respect to
    %the larger operand (split evenly on ties). For the maximum over the entries
    %of one matrix use mmax.
    %
    %::
    %
    %  >> fmax(DM([1; 5]), DM([3; 2]))
    %  [3, 5]
    %  >> max(DM([1; 5]), 3)
    %  [3, 5]
    %  >> fmax(DM([1; nan]), DM([nan; 2]))
    %  [1, 2]
    %  >> max(MX.sym('x'), MX.sym('y'))
    %  fmax(x,y)
    %  
    %
    %See also: fmin, mmax
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pu
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2289
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2289-L2291
    %
    %
     [varargout{1:nargout}] = casadiMEX(416, varargin{:});
    end
    function varargout = hypot(varargin)
    %HYPOT Precision variant for 2 norm: (x,y) -> sqrt(x^2+y^2)
    %
    %  double = HYPOT(double x, double y)
    %  DM = HYPOT(DM x, DM y)
    %  SX = HYPOT(SX x, SX y)
    %  MX = HYPOT(MX x, MX y)
    %
    %
    %Elementwise; avoids the overflow and underflow of forming the squares, as C
    %hypot. Shape rules as for plus; the result is structurally zero where both
    %operands are.
    %
    %::
    %
    %  >> hypot(DM(3), DM(4))
    %  5
    %  >> hypot(DM(1e200), DM(1e200))
    %  1.41421e+200
    %  >> hypot(SX.sym('x'), SX.sym('y'))
    %  hypot(x,y)
    %  
    %
    %See also: norm_2
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2565
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2565-L2567
    %
    %
     [varargout{1:nargout}] = casadiMEX(417, varargin{:});
    end
    function varargout = simplify(varargin)
    %SIMPLIFY 
    %
    %  double = SIMPLIFY(double x)
    %  DM = SIMPLIFY(DM x)
    %  SX = SIMPLIFY(SX x)
    %  MX = SIMPLIFY(MX x)
    %
    %
     [varargout{1:nargout}] = casadiMEX(418, varargin{:});
    end
    function varargout = is_equal(varargin)
    %IS_EQUAL Check if two nodes are equivalent up to a given depth.
    %
    %  bool = IS_EQUAL(double x, double y, int depth)
    %  bool = IS_EQUAL(DM x, DM y, int depth)
    %  bool = IS_EQUAL(SX x, SX y, int depth)
    %  bool = IS_EQUAL(MX x, MX y, int depth)
    %
    %
    %Depth=0 checks if the expressions are identical, i.e. points to the same
    %node.
    %
    %a = x*x b = x*x
    %
    %is_equal(a,b,0) will return false, but is_equal(a,b,1) will return true
    %
    %Returns a plain boolean, unlike the elementwise comparison eq. With
    %``depth`` > 0 two different nodes are equivalent when they have the same
    %operation and their dependencies are equivalent up to depth-1. For SX and DM
    %matrices the test is applied entry by entry; matrices of different shape
    %raise an error, and for DM it is value equality. Both arguments must be of
    %the same type.
    %
    %
    %
    %Parameters:
    %    x: First expression
    %    y: Second expression
    %    depth: Number of levels of the expression graph to compare, 0 for identity
    %
    %::
    %
    %   >> x = SX.sym('x');
    %   >> is_equal(x, x), is_equal(x, SX.sym('x'))
    %   1
    %   0
    %   >> is_equal(x*x, x*x), is_equal(x*x, x*x, 1)
    %   0
    %   1
    %   >> is_equal(DM([1; 2]), DM([1; 2])), is_equal(DM([1; 2]), DM([1; 3]))
    %   1
    %   0
    %   >> y = MX.sym('y');
    %   >> is_equal(y * y, y * y), is_equal(y * y, y * y, 1)
    %   0
    %   1
    %
    %See also: eq
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2369
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2369-L2371
    %
    %
     [varargout{1:nargout}] = casadiMEX(419, varargin{:});
    end
    function varargout = copysign(varargin)
    %COPYSIGN Copy sign: (x,y) -> copysign(x,y)
    %
    %  double = COPYSIGN(double x, double y)
    %  DM = COPYSIGN(DM x, DM y)
    %  SX = COPYSIGN(SX x, SX y)
    %  MX = COPYSIGN(MX x, MX y)
    %
    %
    %Elementwise value with the magnitude of ``x`` and the sign of ``y``, as C
    %copysign; a negative zero ``y`` counts as negative. Shape rules as for plus.
    %The derivative with respect to ``y`` is zero.
    %
    %::
    %
    %  >> copysign(DM([1; -2]), DM([-1; 1]))
    %  [-1, 2]
    %  >> copysign(DM(3), DM(-0.0))
    %  -3
    %  >> copysign(SX.sym('x'), SX.sym('y'))
    %  copysign(x,y)
    %  
    %
    %See also: sign, abs
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ol
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2417
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2417-L2419
    %
    %
     [varargout{1:nargout}] = casadiMEX(420, varargin{:});
    end
    function varargout = constpow(varargin)
    %CONSTPOW Elementwise power with const power: (x,y) -> x^y with y constant.
    %
    %  double = CONSTPOW(double x, double y)
    %  DM = CONSTPOW(DM x, DM y)
    %  SX = CONSTPOW(SX x, SX y)
    %  MX = CONSTPOW(MX x, MX y)
    %
    %
    %Same value as pow, but the exponent is assumed constant: the derivative with
    %respect to ``y`` is taken as zero. pow itself produces this operation for a
    %non- integer constant exponent, so it is rarely needed directly. Passing a
    %symbolic exponent gives a wrong derivative for MX; SX falls back to pow.
    %
    %::
    %
    %  >> constpow(DM(2), 3)
    %  8
    %  >> x = MX.sym('x');
    %  >> constpow(x, 2.5), jacobian(constpow(x, 2.5), x)
    %  pow(x,2.5)
    %  (2.5*pow(x,1.5))
    %  
    %
    %See also: pow
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2om
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2467
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_expression.hpp#L2467-L2469
    %
    %
     [varargout{1:nargout}] = casadiMEX(421, varargin{:});
    end
    function self = GenericExpressionCommon(varargin)
    %GENERICEXPRESSIONCOMMON 
    %
    %  new_obj = GENERICEXPRESSIONCOMMON()
    %
    %
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(422, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
  end
  methods(Static)
  end
end
