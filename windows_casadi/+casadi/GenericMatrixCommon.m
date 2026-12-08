classdef  GenericMatrixCommon < handle
    %GENERICMATRIXCOMMON Matrix base class.
    %
    %   = GENERICMATRIXCOMMON()
    %
    %
    %This is a common base class for MX and Matrix<>, introducing a uniform
    %syntax and implementing common functionality using the curiously recurring
    %template pattern (CRTP) idiom. The class is designed with the idea that
    %"everything is a matrix", that is, also scalars and vectors. This
    %philosophy makes it easy to use and to interface in particularly with Python
    %and Matlab/Octave. The syntax tries to stay as close as possible to the
    %ublas syntax when it comes to vector/matrix operations. Index starts with 0.
    %Index vec happens as follows: (rr, cc) -> k = rr+cc*size1() Vectors are
    %column vectors. The storage format is Compressed Column Storage (CCS),
    %similar to that used for sparse matrices in Matlab, but unlike this format,
    %we do allow for elements to be structurally non-zero but numerically zero.
    %The sparsity pattern, which is reference counted and cached, can be accessed
    %with Sparsity& sparsity()
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1am
    %
    %
    %
  methods

    function varargout = spy(self,varargin)
      [varargout{1:nargout}] = spy(sparse(casadi.DM(self.sparsity(),1)),varargin{:});
    end
    function varargout = subsref(self,s)
      if strcmp(s(1).type,'()')
        ret = paren(self, s(1).subs{:});
      elseif strcmp(s(1).type,'{}')
        ret = brace(self, s(1).subs{:});
      else
        [varargout{1:nargout}] = builtin('subsref',self,s);
        return
      end
      % Remaining subscripts act on the result, e.g. x(1,:).dim()
      if numel(s)==1
        varargout{1} = ret;
      else
        [varargout{1:nargout}] = subsref(ret, s(2:end));
      end
    end
    function n = numArgumentsFromSubscript(self,s,context)
      % One output for e.g. disp(x.sparsity); statements keep the default
      if ~exist('OCTAVE_VERSION', 'builtin') && context==matlab.mixin.util.IndexingContext.Statement
        n = builtin('numArgumentsFromSubscript',self,s,context);
      else
        n = 1;
      end
    end
    function self = subsasgn(self,s,v)
      if numel(s)==1 && strcmp(s.type,'()')
        paren_asgn(self, v, s.subs{:});
      elseif numel(s)==1 && strcmp(s.type,'{}')
        brace_asgn(self, v, s.subs{:});
      else
        self = builtin('subsasgn',self,s,v);
      end
    end
    function out = norm(self,varargin)
      narginchk(1,2);
      % 2-norm by default
      if nargin==1
        ind = 2;
      else
        ind = varargin{1};
      end
      % Typecheck
      assert((isnumeric(ind) && isscalar(ind)) || ischar(ind))
      % Pick the right norm
      if isnumeric(ind)
        switch ind
          case 1
            out = norm_1(self);
          case 2
            out = norm_2(self);
          case inf
            out = norm_inf(self);
          otherwise
            error(sprintf('Unknown norm argument: %g', ind))
        end
      else
        switch ind
          case 'fro'
            out = norm_fro(self);
          case 'inf'
            out = norm_inf(self);
          otherwise
            error(sprintf('Unknown norm argument: ''%s''', ind))
        end
      end
    end
    function out = min(varargin)
      narginchk(1,2);
      if nargin==1
        out = mmin(varargin{1});
      else
        out = fmin(varargin{1}, varargin{2});
      end
    end
    function out = max(varargin)
      narginchk(1,2);
      if nargin==1
        out = mmax(varargin{1});
      else
        out = fmax(varargin{1}, varargin{2});
      end
    end
    function b = isrow(self)
      b = is_row(self);
    end
    function b = iscolumn(self)
      b = is_column(self);
    end
    function b = isvector(self)
      b = is_vector(self);
    end
    function b = isscalar(self)
      b = is_scalar(self);
    end
      function varargout = mpower(varargin)
    %MPOWER Matrix power x^n.
    %
    %  DM = MPOWER(DM x, DM n)
    %  SX = MPOWER(SX x, SX n)
    %  MX = MPOWER(MX x, MX n)
    %
    %
    %For a square matrix ``x`` and a constant integer scalar ``n``, computes the
    %repeated matrix product by squaring. n == 0 gives the (sparse) identity,
    %negative ``n`` gives the inverse of the positive power (via inv). If both
    %arguments are scalar, this is the elementwise pow. A non-integer or symbolic
    %``n`` for a matrix raises an error.
    %
    %::
    %
    %  >> A = DM([1 2; 3 4]);
    %  >> A^2
    %  [[7, 10],
    %   [15, 22]]
    %  >> A^0
    %  [[1, 00],
    %   [00, 1]]
    %  >> mpower(A, -1)
    %  [[-2, 1],
    %   [1.5, -0.5]]
    %  >> DM(2)^0.5
    %  1.41421
    %  >> try, A^0.5; catch e, disp('error'); end
    %  error
    %  
    %
    %See also: mtimes, inv, expm
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bi
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L891
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L891-L893
    %
    %
     [varargout{1:nargout}] = casadiMEX(222, varargin{:});
    end
    function varargout = mrdivide(varargin)
    %MRDIVIDE Matrix right divide, x/A (cf. slash '/' in MATLAB)
    %
    %  DM = MRDIVIDE(DM x, DM y)
    %  SX = MRDIVIDE(SX x, SX y)
    %  MX = MRDIVIDE(MX x, MX y)
    %
    %
    %Computes x*inv(A) as solve(A', x')'. If either argument is scalar, the
    %elementwise division x/A is returned instead.
    %
    %::
    %
    %  >> A = DM([1 2; 3 4]);
    %  >> DM([1 2])/A
    %  [[1, 0]]
    %  
    %
    %See also: mldivide, solve, inv
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bl
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1052
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1052-L1054
    %
    %
     [varargout{1:nargout}] = casadiMEX(223, varargin{:});
    end
    function varargout = mldivide(varargin)
    %MLDIVIDE Matrix left divide, A\\b (cf. backslash '\\' in MATLAB)
    %
    %  DM = MLDIVIDE(DM x, DM y)
    %  SX = MLDIVIDE(SX x, SX y)
    %  MX = MLDIVIDE(MX x, MX y)
    %
    %
    %Computes inv(A)*b as solve(A, b). If either argument is scalar, the
    %elementwise division b/A is returned instead.
    %
    %::
    %
    %  >> A = DM([1 2; 3 4]);
    %  >> A\\DM([1; 2])
    %  [0, 0.5]
    %  
    %
    %See also: mrdivide, solve, inv
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bm
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1088
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1088-L1090
    %
    %
     [varargout{1:nargout}] = casadiMEX(224, varargin{:});
    end
    function varargout = symvar(varargin)
    %SYMVAR Get all symbolic primitives present in an expression.
    %
    %  {DM} = SYMVAR(DM x)
    %  {SX} = SYMVAR(SX x)
    %  {MX} = SYMVAR(MX x)
    %
    %
    %Returns the symbols the expression was built from, in order of first
    %appearance, each once. For SX every scalar symbol is a separate entry; for
    %MX the entries are the symbolic matrices as created by MX.sym, even if only
    %part of such a matrix is used. Presence in the graph is a structural notion;
    %an expression like 0*x still lists x. Use depends_on for mathematical
    %dependency. Not defined for DM.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y'); z = SX.sym('z');
    %  >> v = symvar(vertcat(z*x, y));
    %  >> numel(v), vertcat(v{:})
    %  3
    %  [z, x, y]
    %  >> v = symvar(SX.sym('v', 2)*3); disp(vertcat(v{:}))
    %  [v_0, v_1]
    %  >> v = MX.sym('v', 2);
    %  >> s = symvar(v(1)*3); disp(numel(s)), disp(s{1})
    %  1
    %  v
    %  >> numel(symvar(SX(3)))
    %  0
    %  
    %
    %See also: depends_on, contains
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bn
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1157
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1157-L1159
    %
    %
     [varargout{1:nargout}] = casadiMEX(225, varargin{:});
    end
    function varargout = transform(varargin)
    %TRANSFORM Apply transformation passes to an expression.
    %
    %  DM = TRANSFORM(DM x, struct opts)
    %  {DM} = TRANSFORM({DM} x, struct opts)
    %  SX = TRANSFORM(SX x, struct opts)
    %  {SX} = TRANSFORM({SX} x, struct opts)
    %  MX = TRANSFORM(MX x, struct opts)
    %  {MX} = TRANSFORM({MX} x, struct opts)
    %  DM = TRANSFORM(DM x, {{GenericType}} passes, struct opts)
    %  {DM} = TRANSFORM({DM} x, {{GenericType}} passes, struct opts)
    %  SX = TRANSFORM(SX x, {{GenericType}} passes, struct opts)
    %  {SX} = TRANSFORM({SX} x, {{GenericType}} passes, struct opts)
    %  MX = TRANSFORM(MX x, {{GenericType}} passes, struct opts)
    %  {MX} = TRANSFORM({MX} x, {{GenericType}} passes, struct opts)
    %
    %
    %Wraps the expression in a Function of its free symbols, applies
    %Function::transform and re-evaluates it on the original symbols. Each pass
    %is a list starting with a verb: "simplify" (followed by task names),
    %"expand" or "external"; an unknown verb raises an error. Without
    %``passes`` a default set of simplification passes is applied.
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> transform(x*2*3)
    %  (6*x)
    %  
    %
    %See also: simplify, Function::transform
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mr
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4521
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4521-L4523
    %
    %
     [varargout{1:nargout}] = casadiMEX(226, varargin{:});
    end
    function varargout = bilin(varargin)
    %BILIN Calculate bilinear/quadratic form x^T A y.
    %
    %  DM = BILIN(DM A, DM x)
    %  SX = BILIN(SX A, SX x)
    %  MX = BILIN(MX A, MX x)
    %  DM = BILIN(DM A, DM x, DM y)
    %  SX = BILIN(SX A, SX x, SX y)
    %  MX = BILIN(MX A, MX x, MX y)
    %
    %
    %``x`` and ``y`` must be vectors (row vectors are transposed, sparse vectors
    %densified) with x.numel() == A.size1() and y.numel() == A.size2(); otherwise
    %an error is raised. The result is scalar. When ``y`` is omitted, the
    %quadratic form x^T A x is calculated.
    %
    %::
    %
    %  >> A = DM([1 2; 3 4]);
    %  >> bilin(A, DM([1; 1]), DM([1; 2]))
    %  16
    %  >> bilin(A, DM([1; 1]))
    %  10
    %  >> bilin(MX.sym('A', 2, 2), MX.sym('x', 2), MX.sym('y', 2))
    %  bilin(A, x, y)
    %  
    %
    %See also: rank1, dot, mtimes
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bo
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1213
    %
    %
     [varargout{1:nargout}] = casadiMEX(227, varargin{:});
    end
    function varargout = rank1(varargin)
    %RANK1 Make a rank-1 update to a matrix A.
    %
    %  DM = RANK1(DM A, DM alpha, DM x, DM y)
    %  SX = RANK1(SX A, SX alpha, SX x, SX y)
    %  MX = RANK1(MX A, MX alpha, MX x, MX y)
    %
    %
    %Calculates A + alpha * x*y'
    %
    %
    %
    %Parameters:
    %    alpha: Scalar; if it is a structural zero, ``A`` is returned unchanged
    %    x: Vector with x.numel() == A.size1() (row vectors are transposed)
    %    y: Vector with y.numel() == A.size2()
    %
    %::
    %
    %  >> A = DM([1 2; 3 4]);
    %  >> rank1(A, 2, DM([1; 0]), DM([0; 1]))
    %  [[1, 4],
    %   [3, 4]]
    %  >> rank1(MX.sym('A', 2, 2), MX.sym('a'), MX.sym('x', 2), MX.sym('y', 2))
    %  rank1(A, a, x, y)
    %  
    %
    %See also: bilin, mtimes
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bp
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1267
    %
    %
     [varargout{1:nargout}] = casadiMEX(228, varargin{:});
    end
    function varargout = sumsqr(varargin)
    %SUMSQR Calculate sum of squares: sum_ij X_ij^2.
    %
    %  DM = SUMSQR(DM X)
    %  SX = SUMSQR(SX X)
    %  MX = SUMSQR(MX X)
    %
    %
    %Defined as dot(x, x) for a matrix of any shape; structural zeros contribute
    %nothing. Prefer this over norm_2(x)**2 in objectives: it is smooth
    %everywhere.
    %
    %::
    %
    %  >> sumsqr(DM([1 2; 3 4]))
    %  30
    %  >> sumsqr(SX.sym('x', 2))
    %  (sq(x_0)+sq(x_1))
    %  >> sumsqr(MX.sym('x', 2))
    %  dot(x, x)
    %  
    %
    %See also: dot, norm_2, norm_fro
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1312
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1312-L1314
    %
    %
     [varargout{1:nargout}] = casadiMEX(229, varargin{:});
    end
    function varargout = linspace(varargin)
    %LINSPACE Matlab's ``linspace`` command.
    %
    %  DM = LINSPACE(DM a, DM b, int nsteps)
    %  SX = LINSPACE(SX a, SX b, int nsteps)
    %  MX = LINSPACE(MX a, MX b, int nsteps)
    %
    %
    %Returns the column vector [a, a + (b-a)/(nsteps-1), ..., b] with ``nsteps``
    %entries, the endpoints included. For nsteps == 1 the result is ``b``. When
    %``a`` and ``b`` are matrices, the ``nsteps`` intermediate matrices are
    %stacked vertically (vertcat). ``nsteps`` must be at least 1.
    %
    %::
    %
    %  >> linspace(DM(0), DM(1), 5)
    %  [0, 0.25, 0.5, 0.75, 1]
    %  >> linspace(SX.sym('a'), SX.sym('b'), 3)
    %  [a, (a+((b-a)/2)), b]
    %  >> linspace(DM([0; 0]), DM([1; 2]), 3)
    %  [0, 0, 0.5, 1, 1, 2]
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bt
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1447
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1447-L1449
    %
    %
     [varargout{1:nargout}] = casadiMEX(230, varargin{:});
    end
    function varargout = logsumexp(varargin)
    %LOGSUMEXP x -> log(sum_i exp(x_i))
    %
    %  DM = LOGSUMEXP(DM a)
    %  SX = LOGSUMEXP(SX a)
    %  MX = LOGSUMEXP(MX a)
    %  DM = LOGSUMEXP(DM a, DM margin)
    %  SX = LOGSUMEXP(SX a, SX margin)
    %  MX = LOGSUMEXP(MX a, MX margin)
    %
    %
    %Can be used to achieve a smooth max.
    %
    %The argument must be a dense column vector; a scalar is returned unchanged.
    %Implementations for DM/SX/MX are hardened against overflow by shifting with
    %the largest entry. Implementations for DM/MX are more accurate with log1p
    %(*).
    %
    %(*) https://nhigham.com/2021/01/05/what-is-the-log-sum-exp-function/
    %
    %::
    %
    %  >> logsumexp(DM([1; 2; 3]))
    %  3.40761
    %  >> logsumexp(DM([1000; 1000]))
    %  1000.69
    %  >> logsumexp(MX.sym('x', 3))
    %  logsumexp(x)
    %  >> try, logsumexp(DM([1; 2; 3])'); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: mmax
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1br
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1369
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1369-L1371
    %
    %
     [varargout{1:nargout}] = casadiMEX(231, varargin{:});
    end
    function varargout = interp1d(varargin)
    %INTERP1D Performs 1d linear interpolation.
    %
    %  DM = INTERP1D([double] x, DM v, [double] xq, char mode, bool equidistant)
    %  SX = INTERP1D([double] x, SX v, [double] xq, char mode, bool equidistant)
    %  MX = INTERP1D([double] x, MX v, [double] xq, char mode, bool equidistant)
    %
    %
    %The data points are (x[i], v[i, :]): row i of ``v`` holds the values at
    %abscissa x[i], so ``v`` has as many rows as ``x`` has entries and every
    %column is interpolated independently. The result has one row per query point
    %xq[j].
    %
    %Queries outside the range of ``x`` are clamped to the first or last data
    %point (no extrapolation). The result is a constant sparse matrix times
    %``v``, so for symbolic ``v`` the expression is linear in ``v``.
    %
    %
    %
    %Parameters:
    %    x: Abscissae, strictly increasing, at least two entries
    %    v: Data values, x.size()-by-m
    %    xq: Query abscissae, any order
    %    mode: "linear" (interpolate), "floor" (value at the data point at or below the query) or "ceil" (at or above); any other string raises an error
    %    equidistant: When true, ``x`` is assumed uniformly spaced and the interval is located arithmetically from x[0] and x[1] instead of by search
    %
    %
    %
    %Returns:
    %    Matrix of size xq.size()-by-m
    %
    %::
    %
    %  >> interp1d([0, 1, 2], DM([0; 10; 20]), [0.5, 1.5])
    %  [5, 15]
    %  >> interp1d([0, 1, 2], DM([0; 10; 20]), [0.5, 1.5], 'floor')
    %  [0, 10]
    %  >> interp1d([0, 1, 2], DM([0 1; 10 11; 20 21]), [0.5, 2])
    %  [[5, 6],
    %   [20, 21]]
    %  >> interp1d([0, 1, 2], DM([0; 10; 20]), [-1, 3])
    %  [0, 20]
    %  >> interp1d([0, 1, 2], SX.sym('v', 3), 0.5)
    %  @1=0.5, ((@1*v_0)+(@1*v_1))
    %  
    %
    %See also: interpolant
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L812
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L812-L815
    %
    %
     [varargout{1:nargout}] = casadiMEX(232, varargin{:});
    end
    function varargout = soc(varargin)
    %SOC Construct second-order-cone matrix.
    %
    %  DM = SOC(DM x, DM y)
    %  SX = SOC(SX x, SX y)
    %  MX = SOC(MX x, MX y)
    %
    %
    %soc(x, y) computes the (n+1)-by-(n+1) matrix [y*eye(n) x; x' y]. This matrix
    %is positive semidefinite if and only if norm_2(x) <= y, which makes it a way
    %to express a second-order cone constraint as a semidefinite constraint.
    %
    %
    %
    %Parameters:
    %    x: Vector expression of size n (row or column; sparse entries are densified)
    %    y: Scalar expression
    %
    %::
    %
    %  >> soc(DM([1; 2]), 3)
    %  [[3, 00, 1],
    %   [00, 3, 2],
    %   [1, 2, 3]]
    %  
    %
    %See also: norm_2
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L936
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L936-L938
    %
    %
     [varargout{1:nargout}] = casadiMEX(233, varargin{:});
    end
    function varargout = cross(varargin)
    %CROSS Matlab's ``cross`` command.
    %
    %  DM = CROSS(DM a, DM b, int dim)
    %  SX = CROSS(SX a, SX b, int dim)
    %  MX = CROSS(MX a, MX b, int dim)
    %
    %
    %Cross product of 3-vectors. ``a`` and ``b`` must have the same shape and one
    %of the dimensions must be 3; for 3-by-n or n-by-3 matrices the products are
    %taken per column or per row respectively.
    %
    %
    %
    %Parameters:
    %    dim: 1 to take the products along the rows (3-by-n input), 2 along the columns, -1 (default) to pick the dimension of length 3 (rows first)
    %
    %::
    %
    %  >> cross(DM([1; 0; 0]), DM([0; 1; 0]))
    %  [0, 0, 1]
    %  >> cross(DM([1 0 0; 0 1 0]), DM([0 1 0; 0 0 1]))
    %  [[0, 0, 1],
    %   [1, 0, 0]]
    %  >> cross(SX.sym('a', 3), SX.sym('b', 3))
    %  [((a_1*b_2)-(a_2*b_1)), ((a_2*b_0)-(a_0*b_2)), ((a_0*b_1)-(a_1*b_0))]
    %  
    %
    %See also: skew, dot
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bu
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1501
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1501-L1503
    %
    %
     [varargout{1:nargout}] = casadiMEX(234, varargin{:});
    end
    function varargout = skew(varargin)
    %SKEW Generate a skew symmetric matrix from a 3-vector.
    %
    %  DM = SKEW(DM a)
    %  SX = SKEW(SX a)
    %  MX = SKEW(MX a)
    %
    %
    %skew(a) is the 3-by-3 matrix S with S*b == cross(a, b).
    %
    %::
    %
    %  >> skew(DM([1; 2; 3]))
    %  [[0, -3, 2],
    %   [3, 0, -1],
    %   [-2, 1, 0]]
    %  >> inv_skew(skew(DM([1; 2; 3])))
    %  [1, 2, 3]
    %  
    %
    %See also: inv_skew, cross
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1547
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1547-L1549
    %
    %
     [varargout{1:nargout}] = casadiMEX(235, varargin{:});
    end
    function varargout = inv_skew(varargin)
    %INV_SKEW Generate the 3-vector progenitor of a skew symmetric matrix.
    %
    %  DM = INV_SKEW(DM a)
    %  SX = INV_SKEW(SX a)
    %  MX = INV_SKEW(MX a)
    %
    %
    %Inverse of skew: for a 3-by-3 matrix S, returns 0.5*[S(2,1)-S(1,2);
    %S(0,2)-S(2,0); S(1,0)-S(0,1)], which recovers ``a`` from skew(a). A
    %non-3-by-3 argument raises an error.
    %
    %
    %
    %See also: skew
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1560
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1560-L1562
    %
    %
     [varargout{1:nargout}] = casadiMEX(236, varargin{:});
    end
    function varargout = det(varargin)
    %DET Matrix determinant (experimental)
    %
    %  DM = DET(DM A)
    %  SX = DET(SX A)
    %  MX = DET(MX A)
    %  DM = DET(DM A, char lsolver, struct opts)
    %  SX = DET(SX A, char lsolver, struct opts)
    %  MX = DET(MX A, char lsolver, struct opts)
    %
    %
    %For DM and SX the determinant is formed by minor expansion along the
    %sparsest row or column (a 2-by-2 directly, a scalar is returned as is); the
    %cost grows quickly with the matrix size. For MX a determinant node is
    %created that is evaluated through the 'qr' linear solver. A non-square
    %argument raises an error.
    %
    %::
    %
    %  >> det(DM([1 2; 3 4]))
    %  -2
    %  >> det(SX.sym('A', 2, 2))
    %  ((A_0*A_3)-(A_2*A_1))
    %  >> det(MX.sym('A', 2, 2))
    %  det(A)
    %  
    %
    %See also: inv, inv_minor
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bx
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1607
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1607-L1607
    %
    %
     [varargout{1:nargout}] = casadiMEX(237, varargin{:});
    end
    function varargout = inv_minor(varargin)
    %INV_MINOR Matrix inverse by the adjugate (experimental)
    %
    %  DM = INV_MINOR(DM A)
    %  SX = INV_MINOR(SX A)
    %  MX = INV_MINOR(MX A)
    %
    %
    %Computes adj(A)/det(A) by minor expansion. Available for DM and SX; MX
    %raises "Not implemented". Use inv for the general case.
    %
    %::
    %
    %  >> inv_minor(DM([1 2; 3 4]))
    %  [[-2, 1],
    %   [1.5, -0.5]]
    %  
    %
    %See also: inv, det
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1by
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1678
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1678-L1678
    %
    %
     [varargout{1:nargout}] = casadiMEX(238, varargin{:});
    end
    function varargout = inv(varargin)
    %INV Matrix inverse.
    %
    %  DM = INV(DM A)
    %  SX = INV(SX A)
    %  MX = INV(MX A)
    %  DM = INV(DM A, char lsolver, struct opts)
    %  SX = INV(SX A, char lsolver, struct opts)
    %  MX = INV(MX A, char lsolver, struct opts)
    %
    %
    %Computed as solve(A, eye(n)), see solve for the algorithm. A non- square
    %argument raises an error. A numerically singular DM does not raise; the
    %result contains inf or nan. For MX the result is a solve node.
    %
    %::
    %
    %  >> inv(DM([1 2; 3 4]))
    %  [[-2, 1],
    %   [1.5, -0.5]]
    %  >> inv(SX.sym('A', 2, 2))
    %  @1=((A_0*A_3)-(A_2*A_1)),
    %  [[(A_3/@1), (-(A_2/@1))],
    %   [(-(A_1/@1)), (A_0/@1)]]
    %  >> inv(DM(Sparsity.diag(2), [2; 4]))
    %  [[0.5, 00],
    %   [00, 0.25]]
    %  
    %
    %See also: solve, pinv, det, mldivide
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1737
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1737-L1739
    %
    %
     [varargout{1:nargout}] = casadiMEX(239, varargin{:});
    end
    function varargout = trace(varargin)
    %TRACE Matrix trace.
    %
    %  DM = TRACE(DM a)
    %  SX = TRACE(SX a)
    %  MX = TRACE(MX a)
    %
    %
    %Sum of the diagonal entries of a square matrix (structural zeros contribute
    %nothing). A non-square argument raises an error.
    %
    %::
    %
    %  >> trace(DM([1 2; 3 4]))
    %  5
    %  >> trace(SX.sym('A', 2, 2))
    %  (A_0+A_3)
    %  
    %
    %See also: diag
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1c1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1817
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1817-L1817
    %
    %
     [varargout{1:nargout}] = casadiMEX(240, varargin{:});
    end
    function varargout = tril2symm(varargin)
    %TRIL2SYMM Convert a lower triangular matrix to a symmetric one.
    %
    %  DM = TRIL2SYMM(DM a)
    %  SX = TRIL2SYMM(SX a)
    %  MX = TRIL2SYMM(MX a)
    %
    %
    %Returns a + a' - diag(diag(a)), i.e. mirrors the strictly lower part to the
    %upper part. The argument must be square and have no structural nonzeros
    %above the diagonal (a dense matrix is rejected even if numerically lower
    %triangular).
    %
    %::
    %
    %  >> L = DM(Sparsity.lower(3), [1; 2; 3; 4; 5; 6]);
    %  >> tril2symm(L)
    %  [[1, 2, 3],
    %   [2, 4, 5],
    %   [3, 5, 6]]
    %  >> tril2symm(SX.sym('L', Sparsity.lower(2)))
    %  [[L_0, L_1],
    %   [L_1, L_2]]
    %  
    %
    %See also: triu2symm, tril, is_tril
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1c2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1871
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1871-L1871
    %
    %
     [varargout{1:nargout}] = casadiMEX(241, varargin{:});
    end
    function varargout = triu2symm(varargin)
    %TRIU2SYMM Convert a upper triangular matrix to a symmetric one.
    %
    %  DM = TRIU2SYMM(DM a)
    %  SX = TRIU2SYMM(SX a)
    %  MX = TRIU2SYMM(MX a)
    %
    %
    %Mirror image of tril2symm: the argument must be square without structural
    %nonzeros below the diagonal.
    %
    %::
    %
    %  >> U = DM(Sparsity.upper(2), [1; 2; 3]);
    %  >> triu2symm(U)
    %  [[1, 2],
    %   [2, 3]]
    %  
    %
    %See also: tril2symm, triu, is_triu
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1c3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1910
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1910-L1910
    %
    %
     [varargout{1:nargout}] = casadiMEX(242, varargin{:});
    end
    function varargout = norm_fro(varargin)
    %NORM_FRO Frobenius norm.
    %
    %  DM = NORM_FRO(DM x)
    %  SX = NORM_FRO(SX x)
    %  MX = NORM_FRO(MX x)
    %
    %
    %sqrt(sum_ij x_ij^2) over all entries, for a matrix of any shape. Not
    %differentiable at x == 0 (the derivative evaluates to nan there); use sumsqr
    %in objectives where possible.
    %
    %::
    %
    %  >> norm_fro(DM([1 -2; 3 4]))
    %  5.47723
    %  >> norm_fro(SX.sym('x', 2))
    %  sqrt((sq(x_0)+sq(x_1)))
    %  
    %
    %See also: norm_2, norm_1, norm_inf, sumsqr
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1c4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1948
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1948-L1948
    %
    %
     [varargout{1:nargout}] = casadiMEX(243, varargin{:});
    end
    function varargout = norm_2(varargin)
    %NORM_2 2-norm
    %
    %  DM = NORM_2(DM x)
    %  SX = NORM_2(SX x)
    %  MX = NORM_2(MX x)
    %
    %
    %For a vector (row or column) this is the Euclidean norm, identical to
    %norm_fro. For a matrix argument DM and SX raise an error (use norm_fro if
    %that is what you meant); MX creates a spectral-norm node that cannot be
    %evaluated. Not differentiable at x == 0; use sumsqr in objectives where
    %possible.
    %
    %::
    %
    %  >> norm_2(DM([3; 4]))
    %  5
    %  >> norm_2(MX.sym('x', 2))
    %  ||x||_F
    %  >> try, norm_2(DM([1 2; 3 4])); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: norm_fro, norm_1, norm_inf, sumsqr
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1c5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1994
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1994-L1994
    %
    %
     [varargout{1:nargout}] = casadiMEX(244, varargin{:});
    end
    function varargout = norm_1(varargin)
    %NORM_1 1-norm
    %
    %  DM = NORM_1(DM x)
    %  SX = NORM_1(SX x)
    %  MX = NORM_1(MX x)
    %
    %
    %Sum of the absolute values of all entries. For a matrix this is the
    %entrywise norm, not the induced (maximum column sum) matrix norm. Nonsmooth
    %at zero entries.
    %
    %::
    %
    %  >> norm_1(DM([1 -2; 3 4]))
    %  10
    %  >> norm_1(SX.sym('x', 2))
    %  (fabs(x_0)+fabs(x_1))
    %  
    %
    %See also: norm_inf, norm_2, norm_fro
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1c6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2031
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2031-L2031
    %
    %
     [varargout{1:nargout}] = casadiMEX(245, varargin{:});
    end
    function varargout = norm_inf(varargin)
    %NORM_INF Infinity-norm.
    %
    %  DM = NORM_INF(DM x)
    %  SX = NORM_INF(SX x)
    %  MX = NORM_INF(MX x)
    %
    %
    %Largest absolute value among all entries. For a matrix this is the entrywise
    %norm, not the induced (maximum row sum) matrix norm. Nonsmooth.
    %
    %::
    %
    %  >> norm_inf(DM([1 -2; 3 4]))
    %  4
    %  >> norm_inf(SX.sym('x', 2))
    %  fmax(fmax(0,fabs(x_0)),fabs(x_1))
    %  
    %
    %See also: norm_1, norm_2, norm_fro, mmax
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1c7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2068
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2068-L2068
    %
    %
     [varargout{1:nargout}] = casadiMEX(246, varargin{:});
    end
    function varargout = dot(varargin)
    %DOT Inner product of two matrices.
    %
    %  DM = DOT(DM x, DM y)
    %  SX = DOT(SX x, SX y)
    %  MX = DOT(MX x, MX y)
    %
    %
    %Sum of the elementwise products over all entries, with ``x`` and ``y`` of
    %the same shape (a matrix is treated as the vector of its entries). Only
    %entries that are structurally nonzero in both arguments contribute. A shape
    %mismatch raises an error.
    %
    %::
    %
    %  >> dot(DM([1; 2]), DM([3; 4]))
    %  11
    %  >> dot(DM([1 2; 3 4]), DM([1 1; 1 1]))
    %  10
    %  >> dot(DM(Sparsity.diag(2), [1; 2]), DM([1 1; 1 1]))
    %  3
    %  >> dot(SX.sym('x', 2), SX.sym('y', 2))
    %  ((x_0*y_0)+(x_1*y_1))
    %  
    %
    %See also: mtimes, sumsqr, bilin
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ca
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2242
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2242-L2244
    %
    %
     [varargout{1:nargout}] = casadiMEX(247, varargin{:});
    end
    function varargout = nullspace(varargin)
    %NULLSPACE Computes the nullspace of a matrix A.
    %
    %  DM = NULLSPACE(DM A)
    %  SX = NULLSPACE(SX A)
    %  MX = NULLSPACE(MX A)
    %
    %
    %Finds Z m-by-(m-n) such that AZ = 0 with A n-by-m with m >= n (a matrix with
    %more rows than columns raises an error).
    %
    %Assumes A is full rank. Computed with Householder reflections, dense; for MX
    %the SX algorithm is embedded as a function call node.
    %
    %Inspired by Numerical Methods in Scientific Computing by Ake Bjorck
    %
    %::
    %
    %  >> A = DM([1 2 3; 4 5 6]);
    %  >> Z = nullspace(A);
    %  >> Z.dim(), norm_1(A*Z)
    %  3x1
    %  0
    %  
    %
    %See also: qr, pinv
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2287
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2287-L2289
    %
    %
     [varargout{1:nargout}] = casadiMEX(248, varargin{:});
    end
    function varargout = polyval(varargin)
    %POLYVAL Evaluate a polynomial with coefficients p in x.
    %
    %  DM = POLYVAL(DM p, DM x)
    %  SX = POLYVAL(SX p, SX x)
    %  MX = POLYVAL(MX p, MX x)
    %
    %
    %Horner evaluation of p[0]*x^(n-1) + ... + p[n-2]*x + p[n-1]: the first
    %coefficient belongs to the highest power, as in MATLAB's polyval. The
    %polynomial is applied to every structurally nonzero entry of ``x``; the
    %result keeps the shape and sparsity of ``x`` (structural zeros stay zero
    %even when p[n-1] != 0).
    %
    %
    %
    %Parameters:
    %    p: Dense column vector of coefficients, at least one entry
    %    x: Point(s) of evaluation, any shape
    %
    %::
    %
    %  >> polyval(DM([1; 2; 3]), 2)
    %  11
    %  >> polyval(DM([1; 0; -1]), DM([0; 1; 2]))
    %  [-1, 0, 3]
    %  >> polyval(SX.sym('p', 3), SX.sym('x'))
    %  ((((p_0*x)+p_1)*x)+p_2)
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2335
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2335-L2337
    %
    %
     [varargout{1:nargout}] = casadiMEX(249, varargin{:});
    end
    function varargout = diag(varargin)
    %DIAG Get the diagonal of a matrix or construct a diagonal.
    %
    %  DM = DIAG(DM A)
    %  SX = DIAG(SX A)
    %  MX = DIAG(MX A)
    %
    %
    %If the input is a vector (row or column), a square matrix with the vector on
    %its diagonal and structural zeros elsewhere is constructed. Otherwise the
    %diagonal entries are returned as a column vector of length min(size1(),
    %size2()); only structurally nonzero entries are kept.
    %
    %::
    %
    %  >> diag(DM([1; 2]))
    %  [[1, 00],
    %   [00, 2]]
    %  >> diag(DM([1 2; 3 4]))
    %  [1, 4]
    %  >> diag(DM(Sparsity.upper(2), [1; 2; 3]))
    %  [1, 3]
    %  >> diag(DM.ones(2, 3))
    %  [1, 1]
    %  
    %
    %See also: trace, diagcat, Sparsity::diag
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cd
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2393
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2393-L2395
    %
    %
     [varargout{1:nargout}] = casadiMEX(250, varargin{:});
    end
    function varargout = unite(varargin)
    %UNITE Unite two matrices with non-overlapping sparsity patterns.
    %
    %  DM = UNITE(DM A, DM B)
    %  SX = UNITE(SX A, SX B)
    %  MX = UNITE(MX A, MX B)
    %
    %
    %The result has the union of both patterns with the nonzeros of ``A`` and
    %``B`` at their positions. Both must have the same shape; a shared structural
    %nonzero raises "Pattern intersection not empty".
    %
    %::
    %
    %  >> A = DM(Sparsity.upper(2), [1; 2; 3]);
    %  >> B = DM(Sparsity.triplet(2, 2, 1, 0), 4);
    %  >> unite(A, B)
    %  [[1, 2],
    %   [4, 3]]
    %  >> try, unite(DM.eye(2), DM.eye(2)); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: project, Sparsity::unite
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ce
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2445
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2445-L2447
    %
    %
     [varargout{1:nargout}] = casadiMEX(251, varargin{:});
    end
    function varargout = densify(varargin)
    %DENSIFY Make the matrix dense if not already.
    %
    %  DM = DENSIFY(DM x)
    %  SX = DENSIFY(SX x)
    %  MX = DENSIFY(MX x)
    %  DM = DENSIFY(DM x, DM val)
    %  SX = DENSIFY(SX x, SX val)
    %  MX = DENSIFY(MX x, MX val)
    %
    %
    %Structural zeros become stored numerical zeros; the shape and the values of
    %the existing nonzeros are unchanged. A dense input is returned as is.
    %
    %::
    %
    %  >> densify(DM.eye(2))
    %  [[1, 0],
    %   [0, 1]]
    %  >> densify(SX.sym('x', Sparsity.diag(2)))
    %  @1=0,
    %  [[x_0, @1],
    %   [@1, x_1]]
    %  >> densify(MX.sym('x', Sparsity.diag(2)))
    %  dense(x)
    %  
    %
    %See also: project, sparsify, is_dense
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2501
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2501-L2503
    %
    %
     [varargout{1:nargout}] = casadiMEX(252, varargin{:});
    end
    function varargout = project(varargin)
    %PROJECT Create a new matrix with a given sparsity pattern but with the.
    %
    %  DM = PROJECT(DM A, Sparsity sp, bool intersect)
    %  SX = PROJECT(SX A, Sparsity sp, bool intersect)
    %  MX = PROJECT(MX A, Sparsity sp, bool intersect)
    %
    %
    %nonzeros taken from an existing matrix
    %
    %Entries of ``A`` outside ``sp`` are dropped; entries of ``sp`` not present
    %in ``A`` become numerical zeros. The shape of ``sp`` must equal that of
    %``A``. With ``intersect`` true, the target pattern is the intersection of
    %``sp`` and the pattern of ``A``, so the result only ever loses entries.
    %
    %::
    %
    %  >> project(DM([1 2; 3 4]), Sparsity.diag(2))
    %  [[1, 00],
    %   [00, 4]]
    %  >> project(DM.eye(2), Sparsity.dense(2, 2))
    %  [[1, 0],
    %   [0, 1]]
    %  >> project(DM(Sparsity.diag(2), [1; 2]), Sparsity.upper(2), true)
    %  [[1, 00],
    %   [00, 2]]
    %  
    %
    %See also: densify, sparsify, unite
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ch
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2574
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2574-L2577
    %
    %
     [varargout{1:nargout}] = casadiMEX(253, varargin{:});
    end
    function varargout = if_else(varargin)
    %IF_ELSE Branching on MX nodes.
    %
    %  DM = IF_ELSE(DM cond, DM if_true, DM if_false, bool short_circuit)
    %  SX = IF_ELSE(SX cond, SX if_true, SX if_false, bool short_circuit)
    %  MX = IF_ELSE(MX cond, MX if_true, MX if_false, bool short_circuit)
    %
    %
    %Ternary operator, "cond ? if_true : if_false"
    %
    %Selects ``if_true`` where ``cond`` is nonzero and ``if_false`` elsewhere.
    %``cond`` may be a scalar or have the shape of the branches (elementwise
    %selection); a scalar branch is broadcast. By default the result is
    %if_else_zero(cond, if_true) + if_else_zero(!cond, if_false): both branches
    %are part of the expression and are evaluated, but the value of the
    %unselected branch is discarded, so a nan or inf there does not propagate.
    %With ``short_circuit`` true (MX only; ignored for SX and DM) the branches
    %are wrapped in functions and only the selected one is evaluated.
    %
    %::
    %
    %  >> if_else(DM(1), DM(10), DM(20)), if_else(DM(0), DM(10), DM(20))
    %  10
    %  20
    %  >> if_else(DM([1; 0]), DM([1; 2]), DM([3; 4]))
    %  [1, 4]
    %  >> x = SX.sym('x');
    %  >> if_else(x > 0, x, -x)
    %  @1=(0<x), ((@1?x:0)+((!@1)?(-x):0))
    %  >> f = Function('f', {x}, {if_else(x >= 0, sqrt(x), 0)});
    %  >> f(-1)
    %  0
    %  >> X = MX.sym('X');
    %  >> if_else(X > 0, X, -X, true)
    %  switch((0<X), X){0}
    %  
    %
    %See also: conditional, if_else_zero, Function::if_else
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ci
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2650
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2650-L2653
    %
    %
     [varargout{1:nargout}] = casadiMEX(254, varargin{:});
    end
    function varargout = conditional(varargin)
    %CONDITIONAL Create a switch.
    %
    %  DM = CONDITIONAL(DM ind, {DM} x, DM x_default, bool short_circuit)
    %  SX = CONDITIONAL(SX ind, {SX} x, SX x_default, bool short_circuit)
    %  MX = CONDITIONAL(MX ind, {MX} x, MX x_default, bool short_circuit)
    %
    %
    %If the scalar condition ``ind`` evaluates to the integer k, where
    %0<=k<x.size(), then x[k] is returned, otherwise ``x_default`` is returned
    %(also for negative or non-integer values). By default this is a chain of
    %if_else expressions, so all cases are evaluated. With ``short_circuit`` true
    %(MX only; SX raises an error) a Switch function evaluates only the selected
    %case.
    %
    %::
    %
    %  >> conditional(DM(1), {DM(10), DM(20)}, DM(-1))
    %  20
    %  >> conditional(DM(5), {DM(10), DM(20)}, DM(-1))
    %  -1
    %  >> x = SX.sym('x'); y = SX.sym('y'); z = SX.sym('z');
    %  >> conditional(x, {y, z}, 0)
    %  @1=(x==1), ((@1?z:0)+((!@1)?((x==0)?y:0):0))
    %  >> X = MX.sym('X'); Y = MX.sym('Y');
    %  >> conditional(X, {Y, 2*Y}, 0, true)
    %  switch(X, Y){0}
    %  
    %
    %See also: if_else, Function::conditional
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2711
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2711-L2714
    %
    %
     [varargout{1:nargout}] = casadiMEX(255, varargin{:});
    end
    function varargout = depends_on(varargin)
    %DEPENDS_ON Check if expression depends on the argument.
    %
    %  bool = DEPENDS_ON(DM f, DM arg)
    %  bool = DEPENDS_ON(SX f, SX arg)
    %  bool = DEPENDS_ON(MX f, MX arg)
    %
    %
    %The argument must be symbolic (for MX: symbolic primitives as created by
    %MX.sym, not elements of them).
    %
    %The dependency is in a mathematical way: Does the value of the argument
    %affect the value of the expression? Equivalently, will the corresponding
    %entry of the Jacobian by a non-zero? This is decided by sparsity propagation
    %through the graph, so 0*x and x-x do not depend on x.
    %
    %The symbol could still be present in the expression graph.
    %
    %To check that kind of dependency, use contains(symvar(f),arg)
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> fprintf('%d %d\\n', depends_on(x*y, x), depends_on(x*y, SX.sym('z')))
    %  1 0
    %  >> fprintf('%d %d %d\\n', depends_on(0*x, x), depends_on(x - x, x), depends_on(SX(3), x))
    %  0 0 0
    %  >> depends_on(vertcat(x, 3), vertcat(x, y))
    %  1
    %  >> v = MX.sym('v', 2);
    %  >> depends_on(v(1), v)
    %  1
    %  
    %
    %See also: which_depends, symvar, contains, jacobian_sparsity
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ck
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2779
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2779-L2781
    %
    %
     [varargout{1:nargout}] = casadiMEX(256, varargin{:});
    end
    function varargout = contains(varargin)
    %CONTAINS Check if expression n is listed in v.
    %
    %  bool = CONTAINS({DM} v, DM n)
    %  bool = CONTAINS({SX} v, SX n)
    %  bool = CONTAINS({MX} v, MX n)
    %
    %
    %This function checks for correspondence between nodes. The detection does
    %not descend into the expression graph.
    %
    %contains_all checks that every entry of n is listed in v, contains_any that
    %at least one is. For SX the entries must be scalar. Not defined for DM.
    %
    %For mathematical dependency, see depends_on
    %
    %See also: depends_on
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> e = x + y;
    %  >> fprintf('%d %d %d\\n', contains({x, y}, y), contains({e}, y), contains({e}, e))
    %  1 0 1
    %  >> contains({SX.sym('x')}, x)
    %  0
    %  >> X = MX.sym('X'); Y = MX.sym('Y');
    %  >> fprintf('%d %d\\n', contains({X, Y}, Y), contains({X + Y}, Y))
    %  1 0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2c8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2846
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2846-L2848
    %
    %
     [varargout{1:nargout}] = casadiMEX(257, varargin{:});
    end
    function varargout = contains_all(varargin)
    %CONTAINS_ALL Check if expression n is listed in v.
    %
    %  bool = CONTAINS_ALL({DM} v, {DM} n)
    %  bool = CONTAINS_ALL({SX} v, {SX} n)
    %  bool = CONTAINS_ALL({MX} v, {MX} n)
    %
    %
    %This function checks for correspondence between nodes. The detection does
    %not descend into the expression graph.
    %
    %contains_all checks that every entry of n is listed in v, contains_any that
    %at least one is. For SX the entries must be scalar. Not defined for DM.
    %
    %For mathematical dependency, see depends_on
    %
    %See also: depends_on
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> e = x + y;
    %  >> fprintf('%d %d %d\\n', contains({x, y}, y), contains({e}, y), contains({e}, e))
    %  1 0 1
    %  >> contains({SX.sym('x')}, x)
    %  0
    %  >> X = MX.sym('X'); Y = MX.sym('Y');
    %  >> fprintf('%d %d\\n', contains({X, Y}, Y), contains({X + Y}, Y))
    %  1 0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2c8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2850
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2850-L2852
    %
    %
     [varargout{1:nargout}] = casadiMEX(258, varargin{:});
    end
    function varargout = contains_any(varargin)
    %CONTAINS_ANY Check if expression n is listed in v.
    %
    %  bool = CONTAINS_ANY({DM} v, {DM} n)
    %  bool = CONTAINS_ANY({SX} v, {SX} n)
    %  bool = CONTAINS_ANY({MX} v, {MX} n)
    %
    %
    %This function checks for correspondence between nodes. The detection does
    %not descend into the expression graph.
    %
    %contains_all checks that every entry of n is listed in v, contains_any that
    %at least one is. For SX the entries must be scalar. Not defined for DM.
    %
    %For mathematical dependency, see depends_on
    %
    %See also: depends_on
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> e = x + y;
    %  >> fprintf('%d %d %d\\n', contains({x, y}, y), contains({e}, y), contains({e}, e))
    %  1 0 1
    %  >> contains({SX.sym('x')}, x)
    %  0
    %  >> X = MX.sym('X'); Y = MX.sym('Y');
    %  >> fprintf('%d %d\\n', contains({X, Y}, Y), contains({X + Y}, Y))
    %  1 0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2c8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2854
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2854-L2856
    %
    %
     [varargout{1:nargout}] = casadiMEX(259, varargin{:});
    end
    function varargout = solve(varargin)
    %SOLVE Solve a system of equations: A*x = b.
    %
    %  DM = SOLVE(DM A, DM b)
    %  SX = SOLVE(SX A, SX b)
    %  MX = SOLVE(MX A, MX b)
    %  DM = SOLVE(DM A, DM b, char lsolver, struct opts)
    %  SX = SOLVE(SX A, SX b, char lsolver, struct opts)
    %  MX = SOLVE(MX A, MX b, char lsolver, struct opts)
    %
    %
    %The solve routine works similar to Matlab's backslash when A is square and
    %nonsingular. The algorithm used is the following:
    %
    %1. A simple forward or backward substitution if A is upper or lower triangular
    %2. If the linear system is at most 3-by-3, form the inverse via minor expansion and multiply
    %3. Permute the variables and equations as to get a (structurally) nonzero diagonal, then perform a QR factorization without pivoting and solve the factorized system.
    %
    %
    %
    %Note 1: If there are entries of the linear system known to be zero, these
    %will be removed. Elements that are very small, or will evaluate to be zero,
    %can still cause numerical errors, due to the lack of pivoting (which is not
    %possible since cannot compare the size of entries)
    %
    %Note 2: When permuting the linear system, a BLT (block lower triangular)
    %transformation is formed. Only the permutation part of this is however used.
    %An improvement would be to solve block-by-block if there are multiple BLT
    %blocks.
    %
    %The description above applies to DM and SX. For MX, triangular systems give
    %dedicated solve nodes, an orthonormal pattern is inverted by transposition,
    %and everything else falls back to solve(A, b, "qr"). A scalar ``A`` gives
    %the elementwise division b/A. ``b`` may have several columns (one right-hand
    %side each). A non-square ``A`` or a row count mismatch raises an error; a
    %numerically singular DM returns nan or inf.
    %
    %::
    %
    %  >> A = DM([1 2; 3 4]);
    %  >> solve(A, DM([1; 2]))
    %  [0, 0.5]
    %  >> solve(A, DM.eye(2))
    %  [[-2, 1],
    %   [1.5, -0.5]]
    %  >> solve(SX.sym('A', 2, 2), SX.sym('b', 2))
    %  @1=((A_0*A_3)-(A_2*A_1)), [(((A_3/@1)*b_0)-((A_2/@1)*b_1)), (((A_0/@1)*b_1)-((A_1/@1)*b_0))]
    %  >> solve(MX.sym('A', 2, 2), MX.sym('b', 2))
    %  (A\\b)
    %  >> solve(DM(2), DM([1; 2]))
    %  [0.5, 1]
    %  
    %
    %See also: inv, mldivide, Linsol, qr
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3197
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3197-L3201
    %
    %
     [varargout{1:nargout}] = casadiMEX(260, varargin{:});
    end
    function varargout = pinv(varargin)
    %PINV Computes the Moore-Penrose pseudo-inverse.
    %
    %  DM = PINV(DM A)
    %  SX = PINV(SX A)
    %  MX = PINV(MX A)
    %  DM = PINV(DM A, char lsolver, struct opts)
    %  SX = PINV(SX A, char lsolver, struct opts)
    %  MX = PINV(MX A, char lsolver, struct opts)
    %
    %
    %If the matrix A is fat (size1<size2), mul(A, pinv(A)) is unity.
    %
    %pinv(A)' = (AA')^(-1) A
    %
    %If the matrix A is slender (size1>size2), mul(pinv(A), A) is unity.
    %
    %pinv(A) = (A'A)^(-1) A'
    %
    %The normal equations are solved with solve, so ``A`` is assumed to have full
    %rank. For a square matrix this is the inverse.
    %
    %::
    %
    %  >> A = DM([1 0 0; 0 2 0]);
    %  >> pinv(A)
    %  [[1, 0],
    %   [0, 0.5],
    %   [0, 0]]
    %  >> A*pinv(A)
    %  [[1, 0],
    %   [0, 1]]
    %  >> pinv(SX.sym('A', 1, 2))
    %  @1=(sq(A_0)+sq(A_1)), [(A_0/@1), (A_1/@1)]
    %  
    %
    %See also: inv, solve, nullspace
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ct
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3364
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3364-L3366
    %
    %
     [varargout{1:nargout}] = casadiMEX(261, varargin{:});
    end
    function varargout = expm_const(varargin)
    %EXPM_CONST Calculate Matrix exponential.
    %
    %  DM = EXPM_CONST(DM A, DM t)
    %  SX = EXPM_CONST(SX A, SX t)
    %  MX = EXPM_CONST(MX A, MX t)
    %
    %
    %Computes expm(A*t) with A constant, through the 'slicot' expm plugin, which
    %must be available in the build. Only defined for DM and MX (SX raises an
    %error).
    %
    %
    %
    %Parameters:
    %    A: Square matrix
    %    t: Scalar
    %
    %
    %
    %See also: expm, expmsol
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23v
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3422
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3422-L3424
    %
    %
     [varargout{1:nargout}] = casadiMEX(262, varargin{:});
    end
    function varargout = expm(varargin)
    %EXPM Calculate Matrix exponential.
    %
    %  DM = EXPM(DM A)
    %  SX = EXPM(SX A)
    %  MX = EXPM(MX A)
    %
    %
    %Computes expm(A) for a square matrix through the 'slicot' expm plugin, which
    %must be available in the build. Only defined for DM and MX (SX raises an
    %error).
    %
    %
    %
    %See also: expm_const, expmsol, mpower
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23w
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3434
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3434-L3436
    %
    %
     [varargout{1:nargout}] = casadiMEX(263, varargin{:});
    end
    function varargout = jacobian(varargin)
    %JACOBIAN Calculate Jacobian.
    %
    %  DM = JACOBIAN(DM ex, DM arg, struct opts)
    %  SX = JACOBIAN(SX ex, SX arg, struct opts)
    %  MX = JACOBIAN(MX ex, MX arg, struct opts)
    %
    %
    %The derivative of ``ex`` with respect to ``arg``, with both treated as
    %column-major vectors of their elements: the result is ex.numel()-by-
    %arg.numel(), one row per element of ``ex`` and one column per element of
    %``arg``. Entries that are structurally zero are left out of the sparsity
    %pattern.
    %
    %``arg`` must be symbolic (for MX: symbolic primitives as created by MX.sym,
    %or a concatenation of them; elements of a primitive are rejected). Not
    %defined for DM.
    %
    %
    %
    %Parameters:
    %    opts: Options: "allow_forward" and "allow_reverse" (bool, default true) restrict the AD mode; "symmetric" (bool, default false) hints that the Jacobian is symmetric; "verbose"
    %
    %
    %
    %Returns:
    %    Sparse matrix
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> J = jacobian(vertcat(x*y, x^2), vertcat(x, y));
    %  >> J
    %  [[y, x],
    %   [(2.*x), 00]]
    %  >> J.dim(true)
    %  2x2,3nz
    %  >> A = SX.sym('A', 2, 2);
    %  >> J = jacobian(2*A, A); disp(J.dim())
    %  4x4
    %  >> J = jacobian(SX(0, 1), vertcat(x, y)); disp(J.dim())
    %  0x2
    %  
    %
    %See also: gradient, hessian, jtimes, jacobian_sparsity, Function::jacobian
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3508
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3508-L3511
    %
    %
     [varargout{1:nargout}] = casadiMEX(264, varargin{:});
    end
    function varargout = jtimes(varargin)
    %JTIMES Calculate the Jacobian and multiply by a vector from the right.
    %
    %  DM = JTIMES(DM ex, DM arg, DM v, bool tr, struct opts)
    %  SX = JTIMES(SX ex, SX arg, SX v, bool tr, struct opts)
    %  MX = JTIMES(MX ex, MX arg, MX v, bool tr, struct opts)
    %
    %
    %This is equivalent to ``mul(jacobian(ex, arg), v)`` or ``mul(jacobian(ex,
    %arg).T, v)`` for tr set to false and true respectively. If contrast to these
    %expressions, it will use directional derivatives which is typically (but not
    %necessarily) more efficient if the complete Jacobian is not needed and v has
    %few rows.
    %
    %The matrix shapes of ``ex`` and ``arg`` are kept: ``v`` must have the shape
    %of ``arg`` (or of ``ex`` when ``tr`` is true), and several directions can be
    %passed at once by concatenating them horizontally, i.e. v.size2() a multiple
    %of arg.size2(). The result is ex.size1()-by-ex.size2()*n_dir
    %(arg.size1()-by-arg.size2()*n_dir when ``tr`` is true). An inconsistent
    %shape of ``v`` raises an error.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> ex = vertcat(x*y, x^2); arg = vertcat(x, y);
    %  >> jtimes(ex, arg, DM([1; 0]))
    %  [y, (2.*x)]
    %  >> jtimes(ex, arg, DM([1; 0]), true)
    %  [y, x]
    %  >> jtimes(ex, arg, DM.eye(2))
    %  [[y, x],
    %   [(2.*x), 0]]
    %  >> jtimes(ex, arg, SX.sym('v', 2))
    %  [((y*v_0)+(x*v_1)), ((2.*x)*v_0)]
    %  
    %
    %See also: jacobian, forward, reverse
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3677
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3677-L3680
    %
    %
     [varargout{1:nargout}] = casadiMEX(265, varargin{:});
    end
    function varargout = linearize(varargin)
    %LINEARIZE Linearize an expression.
    %
    %  DM = LINEARIZE(DM f, DM x, DM x0)
    %  SX = LINEARIZE(SX f, SX x, SX x0)
    %  MX = LINEARIZE(MX f, MX x, MX x0)
    %
    %
    %[DEPRECATED] confusing behaviour
    %
    %This function linearizes an expression around a point x0, using x as delta
    %around that point:
    %
    %linearize(sin(x),x,x0) -> sin(x0)+cos(x0)*x
    %
    %``x0`` must have the shape of ``x`` or be a scalar (broadcast). For a
    %variant that returns sin(x0)+cos(x0)*(x-x0), see taylor.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> linearize(sin(x), x, y)
    %  (sin(y)+(cos(y)*x))
    %  
    %
    %See also: taylor, linear_coeff
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cs
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3293
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3293-L3296
    %
    %
     [varargout{1:nargout}] = casadiMEX(266, varargin{:});
    end
    function varargout = which_depends(varargin)
    %WHICH_DEPENDS Find out which variables enter with some order.
    %
    %  [bool] = WHICH_DEPENDS(DM expr, DM var, int order, bool tr)
    %  [bool] = WHICH_DEPENDS(SX expr, SX var, int order, bool tr)
    %  [bool] = WHICH_DEPENDS(MX expr, MX var, int order, bool tr)
    %
    %
    %Structural dependency check by sparsity propagation, without forming
    %derivatives. With ``order`` 1, an entry depends if the corresponding
    %Jacobian entry is structurally nonzero; with ``order`` 2, if it enters
    %nonlinearly (second derivative structurally nonzero). Operations whose
    %derivative is structurally zero, such as floor or sign, count as not
    %depending.
    %
    %
    %
    %Parameters:
    %    expr: Expression
    %    var: Symbolic expression
    %    order: 1 or 2; other values raise an error
    %    tr: When false, the result has one entry per element of ``var:`` does any element of ``expr`` depend on it. When true, one entry per element of ``expr:`` does it depend on any element of ``var``.
    %
    %
    %
    %Returns:
    %    List of booleans
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> e = vertcat(x*y, x^2, 3*x);
    %  >> which_depends(e, vertcat(x, y), 1, false)
    %  1 1
    %  >> which_depends(e, vertcat(x, y), 1, true)
    %  1 1 1
    %  >> which_depends(e, vertcat(x, y), 2, true)
    %  1 1 0
    %  
    %
    %See also: depends_on, is_linear, jacobian_sparsity
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3927
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3927-L3930
    %
    %
     [varargout{1:nargout}] = casadiMEX(267, varargin{:});
    end
    function varargout = jacobian_sparsity(varargin)
    %JACOBIAN_SPARSITY Get the sparsity pattern of a jacobian.
    %
    %  Sparsity = JACOBIAN_SPARSITY(DM f, DM x)
    %  Sparsity = JACOBIAN_SPARSITY(SX f, SX x)
    %  Sparsity = JACOBIAN_SPARSITY(MX f, MX x)
    %
    %
    %Equivalent to, but cheaper to compute than, jacobian(f,x).sparsity()
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> jacobian_sparsity(vertcat(x*y, x^2, 3), vertcat(x, y))
    %  3x2,3nz
    %  
    %
    %See also: jacobian, which_depends
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_259
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3963
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3963-L3965
    %
    %
     [varargout{1:nargout}] = casadiMEX(268, varargin{:});
    end
    function varargout = is_linear(varargin)
    %IS_LINEAR Is expr linear in var?
    %
    %  bool = IS_LINEAR(DM expr, DM var)
    %  bool = IS_LINEAR(SX expr, SX var)
    %  bool = IS_LINEAR(MX expr, MX var)
    %
    %
    %Defined as: no entry of ``expr`` depends on ``var`` with order 2 (see
    %which_depends). Only the structure of the graph is inspected, not the
    %values: false negatives are possible (an expression may not be recognised as
    %linear while it really is, e.g. x*x/x). Operations whose derivative is
    %structurally zero, such as floor, sign or comparisons, are treated as
    %linear. A constant expression counts as linear.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> fprintf('%d %d\\n', is_linear(2*x + y, vertcat(x, y)), is_linear(x*y, vertcat(x, y)))
    %  1 0
    %  >> fprintf('%d %d\\n', is_linear(sin(y)*x, x), is_linear(x*x/x, x))
    %  1 0
    %  
    %
    %See also: is_quadratic, linear_coeff, which_depends
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1d0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4010
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4010-L4012
    %
    %
     [varargout{1:nargout}] = casadiMEX(269, varargin{:});
    end
    function varargout = is_quadratic(varargin)
    %IS_QUADRATIC Is expr quadratic in var?
    %
    %  bool = IS_QUADRATIC(DM expr, DM var)
    %  bool = IS_QUADRATIC(SX expr, SX var)
    %  bool = IS_QUADRATIC(MX expr, MX var)
    %
    %
    %Defined as: gradient(expr, var) is linear in ``var``; hence ``expr`` must be
    %scalar. False negatives are possible (an expression may not be recognised as
    %quadratic while it really is), see is_linear for the structural nature of
    %the check. Linear and constant expressions count as quadratic.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> fprintf('%d %d\\n', is_quadratic(x*y + x^2, vertcat(x, y)), is_quadratic(x^3, x))
    %  1 0
    %  >> is_quadratic(x, x)
    %  1
    %  
    %
    %See also: is_linear, quadratic_coeff
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1d1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4055
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4055-L4057
    %
    %
     [varargout{1:nargout}] = casadiMEX(270, varargin{:});
    end
    function varargout = gradient(varargin)
    %GRADIENT Calculate the gradient of an expression.
    %
    %  DM = GRADIENT(DM ex, DM arg, struct opts)
    %  SX = GRADIENT(SX ex, SX arg, struct opts)
    %  MX = GRADIENT(MX ex, MX arg, struct opts)
    %
    %
    %Computed with one reverse-mode sweep (jtimes with tr true) and projected
    %onto the sparsity of ``arg:`` the result has the shape and pattern of
    %``arg``, also for a matrix ``arg``. A non-scalar ``ex`` raises an error (use
    %jacobian).
    %
    %
    %
    %Parameters:
    %    ex: Scalar expression to take the gradient of
    %    arg: Symbolic expression (any shape)
    %    opts: Options, see jacobian
    %
    %
    %
    %Returns:
    %    Matrix with the sparsity of ``arg``
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> gradient(x*y + x^2, vertcat(x, y))
    %  [((2.*x)+y), x]
    %  >> gradient(x^2, vertcat(x, y))
    %  [(2.*x), 0]
    %  >> A = SX.sym('A', 2, 2);
    %  >> gradient(sumsqr(A), A)
    %  [[(2.*A_0), (2.*A_2)],
    %   [(2.*A_1), (2.*A_3)]]
    %  
    %
    %See also: jacobian, hessian, jtimes
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23x
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3570
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3570-L3572
    %
    %
     [varargout{1:nargout}] = casadiMEX(271, varargin{:});
    end
    function varargout = tangent(varargin)
    %TANGENT Calculate the tangent of an expression.
    %
    %  DM = TANGENT(DM ex, DM arg, struct opts)
    %  SX = TANGENT(SX ex, SX arg, struct opts)
    %  MX = TANGENT(MX ex, MX arg, struct opts)
    %
    %
    %Derivative of ``ex`` with respect to a scalar ``arg``, computed with one
    %forward-mode sweep and projected onto the sparsity of ``ex:`` the result has
    %the shape and pattern of ``ex``. A non-scalar ``arg`` raises an error (use
    %jacobian).
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> tangent(vertcat(x^2, 3*x), x)
    %  [(2.*x), 3]
    %  
    %
    %See also: gradient, jacobian, jtimes
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23y
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3606
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3606-L3608
    %
    %
     [varargout{1:nargout}] = casadiMEX(272, varargin{:});
    end
    function varargout = hessian(varargin)
    %HESSIAN Hessian and (optionally) gradient.
    %
    %  [DM , DM OUTPUT1] = HESSIAN(DM ex, DM arg, struct opts)
    %  [SX , SX OUTPUT1] = HESSIAN(SX ex, SX arg, struct opts)
    %  [MX , MX OUTPUT1] = HESSIAN(MX ex, MX arg, struct opts)
    %
    %
    %Computes the gradient g = gradient(ex, arg) and the Hessian jacobian(g,
    %arg), an arg.numel()-by-arg.numel() symmetric matrix; the "symmetric"
    %option is set unless given in ``opts``. ``ex`` must be scalar. The overload
    %with ``output_g`` also returns the gradient; in Python, MATLAB and Julia
    %this is the variant that is exposed, so the result is always the pair (H,
    %g). Not defined for DM.
    %
    %
    %
    %Parameters:
    %    opts: Options, see jacobian
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> [H, g] = hessian(x^2*y, vertcat(x, y));
    %  >> H
    %  @1=(2.*x),
    %  [[(2.*y), @1],
    %   [@1, 00]]
    %  >> g
    %  [((2.*x)*y), sq(x)]
    %  
    %
    %See also: gradient, jacobian, Function::hessian
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23z
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3851
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3851-L3854
    %
    %
     [varargout{1:nargout}] = casadiMEX(273, varargin{:});
    end
    function varargout = quadratic_coeff(varargin)
    %QUADRATIC_COEFF Recognizes quadratic form in scalar expression.
    %
    %  [DM OUTPUT1, DM OUTPUT2, DM OUTPUT3] = QUADRATIC_COEFF(DM ex, DM arg, bool check)
    %  [SX OUTPUT1, SX OUTPUT2, SX OUTPUT3] = QUADRATIC_COEFF(SX ex, SX arg, bool check)
    %  [MX OUTPUT1, MX OUTPUT2, MX OUTPUT3] = QUADRATIC_COEFF(MX ex, MX arg, bool check)
    %
    %
    %1/2*x' A x + b' x + c
    %
    %e = 0.5*bilin(A,x,x)+dot(b,x)+c
    %
    %Returns A = hessian(expr, var), b = jacobian(expr, var) at var = 0 as a
    %column, and c = expr at var = 0. A non-scalar ``expr`` raises an error.
    %
    %
    %
    %Parameters:
    %    check[in]: When true (default), A is checked to be independent of x and an error is raised otherwise ("called on non-quadratic expression"). Provided to deal with false positive dependency checks.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> [A, b, c] = quadratic_coeff(x^2 + 2*x*y + 3*x + 4, vertcat(x, y));
    %  >> A
    %  @1=2,
    %  [[@1, @1],
    %   [@1, 00]]
    %  >> b, c
    %  [3, 0]
    %  4
    %  >> try, [A, b, c] = quadratic_coeff(x^3, x); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: linear_coeff, is_quadratic, hessian
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1d2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4122
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4122-L4125
    %
    %
     [varargout{1:nargout}] = casadiMEX(274, varargin{:});
    end
    function varargout = linear_coeff(varargin)
    %LINEAR_COEFF Recognizes linear form in vector expression.
    %
    %  [DM OUTPUT1, DM OUTPUT2] = LINEAR_COEFF(DM ex, DM arg, bool check)
    %  [SX OUTPUT1, SX OUTPUT2] = LINEAR_COEFF(SX ex, SX arg, bool check)
    %  [MX OUTPUT1, MX OUTPUT2] = LINEAR_COEFF(MX ex, MX arg, bool check)
    %
    %
    %A x + b
    %
    %Returns A = jacobian(expr, var) at var = 0 and b = vec(expr) at var = 0.
    %``expr`` must be a vector (a matrix raises an error).
    %
    %
    %
    %Parameters:
    %    check[in]: When true (default), ``expr`` is checked to be linear in ``var`` (is_linear) and an error is raised otherwise. Provided to deal with false positive dependency checks.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> [A, b] = linear_coeff(vertcat(2*x + y + 1, 3*y), vertcat(x, y));
    %  >> A
    %  [[2, 1],
    %   [00, 3]]
    %  >> b
    %  [1, 0]
    %  
    %
    %See also: quadratic_coeff, is_linear, jacobian
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1d3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4179
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4179-L4182
    %
    %
     [varargout{1:nargout}] = casadiMEX(275, varargin{:});
    end
    function varargout = n_nodes(varargin)
    %N_NODES Count the number of nodes in an expression graph.
    %
    %  int = N_NODES(DM A)
    %  int = N_NODES(SX A)
    %  int = N_NODES(MX A)
    %
    %
    %The number of nodes of the Function that evaluates the expression, which for
    %SX includes symbols and constants and for MX also output nodes. Shared
    %subexpressions are counted once; identical subexpressions built separately
    %are counted separately (use cse to merge them). Not defined for DM.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> fprintf('%d %d %d\\n', n_nodes(x), n_nodes(x + y), n_nodes(vertcat(x + y, x + y)))
    %  1 3 4
    %  >> n_nodes(SX(0, 1))
    %  0
    %  
    %
    %See also: cse, Function::n_nodes
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mp
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4445
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4445-L4447
    %
    %
     [varargout{1:nargout}] = casadiMEX(276, varargin{:});
    end
    function varargout = print_operator(varargin)
    %PRINT_OPERATOR Get a string representation for a binary MatType, using custom arguments.
    %
    %  char = PRINT_OPERATOR(DM xb, {char} args)
    %  char = PRINT_OPERATOR(SX xb, {char} args)
    %  char = PRINT_OPERATOR(MX xb, {char} args)
    %
    %
    %Prints the operation at the root of a scalar expression with the given
    %strings in place of its operands. ``xb`` must be a unary or binary operation
    %(a symbol or constant raises an error for SX) and ``args`` must have one
    %entry per operand.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> print_operator(x + y, {'a', 'b'}), print_operator(sin(x), {'a'})
    %  (a+b)
    %  sin(a)
    %  >> X = MX.sym('X'); Y = MX.sym('Y');
    %  >> print_operator(vertcat(X, Y), {'a', 'b'})
    %  vertcat(a, b)
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1d4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4580
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4580-L4582
    %
    %
     [varargout{1:nargout}] = casadiMEX(277, varargin{:});
    end
    function varargout = repsum(varargin)
    %REPSUM Given a repeated matrix, computes the sum of repeated parts.
    %
    %  DM = REPSUM(DM A, int n, int m)
    %  SX = REPSUM(SX A, int n, int m)
    %  MX = REPSUM(MX A, int n, int m)
    %
    %
    %Splits ``A`` into an n-by-m grid of equally sized blocks and returns their
    %sum, a matrix of size A.size1()/n by A.size2()/m. The inverse of repmat(x,
    %n, m) in the sense that repsum(repmat(x, n, m), n, m) == n*m*x. The
    %dimensions of ``A`` must be multiples of ``n`` and ``m``.
    %
    %::
    %
    %  >> repsum(DM([1 2 3 4; 5 6 7 8]), 1, 2)
    %  [[4, 6],
    %   [12, 14]]
    %  >> repsum(SX.sym('x', 4), 2)
    %  [(x_0+x_2), (x_1+x_3)]
    %  
    %
    %See also: repmat, blocksplit
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1d7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4771
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4771-L4773
    %
    %
     [varargout{1:nargout}] = casadiMEX(278, varargin{:});
    end
    function varargout = diff(varargin)
    %DIFF Returns difference (n-th order) along given axis (MATLAB convention)
    %
    %  DM = DIFF(DM A, int n, index axis)
    %  SX = DIFF(SX A, int n, index axis)
    %  MX = DIFF(MX A, int n, index axis)
    %
    %
    %Each pass subtracts neighbouring rows (axis 0) or columns (axis 1),
    %shrinking that dimension by one; ``n`` passes are applied. With axis -1 the
    %first non-singleton dimension is used (columns for a row vector, rows
    %otherwise) and, as in MATLAB, a scalar gives an empty 0-by-0 result.
    %
    %
    %
    %Parameters:
    %    n: Order, at least 1
    %    axis: 0 (rows), 1 (columns) or -1 (automatic); 1 and 2 in MATLAB
    %
    %::
    %
    %  >> diff(DM([1; 4; 9; 16]))
    %  [3, 5, 7]
    %  >> diff(DM([1; 4; 9; 16]), 2)
    %  [2, 2]
    %  >> diff(DM([1 2; 4 8; 9 10]), 1, 2)
    %  [1, 4, 1]
    %  >> diff(SX.sym('x', 3))
    %  [(x_1-x_0), (x_2-x_1)]
    %  >> d = diff(DM(3)); disp(d.dim())
    %  0x0
    %  
    %
    %See also: cumsum
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1c8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2128
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2128-L2130
    %
    %
     [varargout{1:nargout}] = casadiMEX(279, varargin{:});
    end
    function varargout = cumsum(varargin)
    %CUMSUM Returns cumulative sum along given axis (MATLAB convention)
    %
    %  DM = CUMSUM(DM A, index axis)
    %  SX = CUMSUM(SX A, index axis)
    %  MX = CUMSUM(MX A, index axis)
    %
    %
    %Running sum down the rows (axis 0) or along the columns (axis 1); the shape
    %is preserved. With axis -1, the columns are summed for a row vector and the
    %rows otherwise. MATLAB numbers the axes 1 (rows) and 2 (columns).
    %
    %::
    %
    %  >> cumsum(DM([1; 2; 3]))
    %  [1, 3, 6]
    %  >> cumsum(DM([1 2; 3 4]))
    %  [[1, 2],
    %   [4, 6]]
    %  >> cumsum(DM([1 2; 3 4]), 2)
    %  [[1, 3],
    %   [3, 7]]
    %  >> cumsum(SX.sym('x', 3))
    %  @1=(x_1+x_0), [x_0, @1, (x_2+@1)]
    %  
    %
    %See also: diff, sum1, sum2
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1c9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2190
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2190-L2192
    %
    %
     [varargout{1:nargout}] = casadiMEX(280, varargin{:});
    end
    function varargout = einstein(varargin)
    %EINSTEIN Compute any contraction of two dense tensors, using index/einstein notation.
    %
    %  DM = EINSTEIN(DM A, DM B, [int] dim_a, [int] dim_b, [int] dim_c, [int] a, [int] b, [int] c)
    %  SX = EINSTEIN(SX A, SX B, [int] dim_a, [int] dim_b, [int] dim_c, [int] a, [int] b, [int] c)
    %  MX = EINSTEIN(MX A, MX B, [int] dim_a, [int] dim_b, [int] dim_c, [int] a, [int] b, [int] c)
    %  DM = EINSTEIN(DM A, DM B, DM C, [int] dim_a, [int] dim_b, [int] dim_c, [int] a, [int] b, [int] c)
    %  SX = EINSTEIN(SX A, SX B, SX C, [int] dim_a, [int] dim_b, [int] dim_c, [int] a, [int] b, [int] c)
    %  MX = EINSTEIN(MX A, MX B, MX C, [int] dim_a, [int] dim_b, [int] dim_c, [int] a, [int] b, [int] c)
    %
    %
    %Given two tensors, A and B, computes a third tensor C such that:
    %
    %C_c = A_a * B_b
    %
    %With a, b, c representing einstein indices. Instead of the classical index
    %labels i,j,k,... we employ -1,-2,-3,... An index that appears in a or b but
    %not in c is summed over.
    %
    %A, B, C are represented as CasADi column vectors (column-major flattening),
    %with dim_a, dim_b, dim_c indicating their tensorial dimensions. The product
    %of dim_a must equal the number of elements of A, and likewise for B and C.
    %
    %In the overload with an explicit ``C`` argument, the contraction is added to
    %``C``.
    %
    %::
    %
    %  >> A = DM([1; 2; 3; 4]);
    %  >> einstein(A, A, [2, 2], [2, 2], [2, 2], [-1, -2], [-2, -3], [-1, -3])
    %  [7, 10, 15, 22]
    %  >> DM([1 3; 2 4])*DM([1 3; 2 4])
    %  [[7, 15],
    %   [10, 22]]
    %  >> einstein(DM([1; 2; 3]), DM([4; 5; 6]), 3, 3, [], -1, -1, [])
    %  32
    %  
    %
    %See also: mtimes, dot
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1bk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1002
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L1002-L1008
    %
    %
     [varargout{1:nargout}] = casadiMEX(281, varargin{:});
    end
    function varargout = mmin(varargin)
    %MMIN Smallest element in a matrix.
    %
    %  DM = MMIN(DM x)
    %  SX = MMIN(SX x)
    %  MX = MMIN(MX x)
    %
    %
    %Over all entries, structural zeros included (so a sparse matrix with only
    %positive nonzeros has minimum 0). An empty matrix gives an empty 0-by-0
    %result. For SX a chain of fmin operations is built; for MX a single node.
    %
    %::
    %
    %  >> mmin(DM([3 -1; 2 5])), mmax(DM([3 -1; 2 5]))
    %  -1
    %  5
    %  >> mmin(DM(Sparsity.diag(2), [3; 4]))
    %  0
    %  >> mmin(SX.sym('x', 3))
    %  fmin(fmin(x_0,x_1),x_2)
    %  
    %
    %See also: mmax, fmin, norm_inf
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1d8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4821
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4821-L4823
    %
    %
     [varargout{1:nargout}] = casadiMEX(282, varargin{:});
    end
    function varargout = mmax(varargin)
    %MMAX Largest element in a matrix.
    %
    %  DM = MMAX(DM x)
    %  SX = MMAX(SX x)
    %  MX = MMAX(MX x)
    %
    %
    %Over all entries, structural zeros included. See mmin.
    %
    %::
    %
    %  >> mmax(DM(Sparsity.diag(2), [-3; -4]))
    %  0
    %  >> mmax(MX.sym('x', 3))
    %  max(x)
    %  
    %
    %See also: mmin, fmax, logsumexp
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1d9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4861
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4861-L4863
    %
    %
     [varargout{1:nargout}] = casadiMEX(283, varargin{:});
    end
    function varargout = evalf(varargin)
    %EVALF 
    %
    %  DM = EVALF(DM x)
    %  DM = EVALF(SX x)
    %  DM = EVALF(MX x)
    %
    %
     [varargout{1:nargout}] = casadiMEX(284, varargin{:});
    end
    function varargout = separate_linear(varargin)
    %SEPARATE_LINEAR Separate an expression into subexpressions that are constant, linear and
    %
    %  [DM OUTPUT1, DM OUTPUT2, DM OUTPUT3] = SEPARATE_LINEAR(DM expr, DM sym_lin, DM sym_const)
    %  [DM OUTPUT1, DM OUTPUT2, DM OUTPUT3] = SEPARATE_LINEAR(DM expr, {DM} sym_lin, {DM} sym_const)
    %  [SX OUTPUT1, SX OUTPUT2, SX OUTPUT3] = SEPARATE_LINEAR(SX expr, SX sym_lin, SX sym_const)
    %  [SX OUTPUT1, SX OUTPUT2, SX OUTPUT3] = SEPARATE_LINEAR(SX expr, {SX} sym_lin, {SX} sym_const)
    %  [MX OUTPUT1, MX OUTPUT2, MX OUTPUT3] = SEPARATE_LINEAR(MX expr, MX sym_lin, MX sym_const)
    %  [MX OUTPUT1, MX OUTPUT2, MX OUTPUT3] = SEPARATE_LINEAR(MX expr, {MX} sym_lin, {MX} sym_const)
    %
    %nonlinear.
    %
    %
    %
    %Parameters:
    %    expr[in]: The expression to be separated
    %    sym_lin[in]: The symbolic variables w.r.t. which linearity should be checked
    %    sym_const[in]: The symbolic variables that are deemed constant
    %    expr_const[out]: The constant part of the expression
    %    expr_lin[out]: The linear part of the expression
    %    expr_nonlin[out]: The nonlinear part of the expression
    %
    %Every symbol in ``expr`` must be listed in ``sym_lin`` or ``sym_const``;
    %otherwise an error about free variables is raised.
    %
    %A post condition is that the following holds: expr = expr_const + expr_lin +
    %expr_nonlin
    %
    %Here, expr_const is only dependant on sym_const, expr_lin is linear in
    %sym_lin (with coefficients that may depend on sym_const)
    %
    %Example:
    %
    %[expr_const,expr_lin,expr_nonlin] = separate_linear(cos(p)+7*x+x*y,
    %vertcat(x,y), p)
    %
    %expr_const: cos(p) expr_lin: 7*x expr_nonlin: x*y
    %
    %``sym_lin`` and ``sym_const`` may also be lists of symbols. Not defined for
    %DM.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y'); p = SX.sym('p');
    %  >> [c, l, n] = separate_linear(cos(p) + 7*x + x*y, vertcat(x, y), p);
    %  >> c, l, n
    %  cos(p)
    %  (7*x)
    %  (x*y)
    %  >> [c, l, n] = separate_linear(p*x, x, p);
    %  >> c, l, n
    %  0
    %  (p*x)
    %  0
    %  
    %
    %See also: extract_parametric, linear_coeff
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mo
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4392
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4392-L4396
    %
    %
     [varargout{1:nargout}] = casadiMEX(285, varargin{:});
    end
    function self = GenericMatrixCommon(varargin)
    %GENERICMATRIXCOMMON 
    %
    %  new_obj = GENERICMATRIXCOMMON()
    %
    %
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(286, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
  end
  methods(Static)
  end
end
