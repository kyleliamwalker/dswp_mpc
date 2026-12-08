classdef  MatrixCommon < handle
    %MATRIXCOMMON Sparse matrix class. SX and DM are specializations.
    %
    %   = MATRIXCOMMON()
    %
    %
    %General sparse matrix class that is designed with the idea that "everything
    %is a matrix", that is, also scalars and vectors. This philosophy makes it
    %easy to use and to interface in particularly with Python and Matlab/Octave.
    %Index starts with 0. Index vec happens as follows: (rr, cc) -> k =
    %rr+cc*size1() Vectors are column vectors. The storage format is Compressed
    %Column Storage (CCS), similar to that used for sparse matrices in Matlab,
    %but unlike this format, we do allow for elements to be structurally non-zero
    %but numerically zero. Matrix<Scalar> is polymorphic with a
    %std::vector<Scalar> that contain all non-identical-zero elements. The
    %sparsity can be accessed with Sparsity& sparsity() SX holds symbolic scalar
    %entries (SXElem), DM holds doubles. A structural zero prints as 00, a
    %numerical zero as 0. The structural nonzeros are available as a flat column-
    %major vector with nonzeros().
    %
    %::
    %
    %  >> A = DM([1 2; 3 4]);
    %  >> A.sparsity().dim(), A.nonzeros()
    %  2x2
    %  1 3 2 4
    %  >> S = DM(Sparsity.diag(2));
    %  >> S
    %  [[1, 00],
    %   [00, 1]]
    %  >> fprintf('%d %d\\n', S.nnz(), S.numel())
    %  2 4
    %  
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18e
    %
    %
    %
  methods
    function varargout = all(varargin)
    %ALL True if every entry equals one.
    %
    %  DM = ALL(DM x)
    %  SX = ALL(SX x)
    %
    %
    %Returns a 1-by-1 matrix. A matrix with structural zeros gives false. Not
    %available in Python (shadowed by the builtin); use logic_all.
    %
    %::
    %
    %  >> all(DM([1; 1])), all(DM([0; 1]))
    %  1
    %  0
    %  >> all(DM(Sparsity.diag(2)))
    %  0
    %  
    %
    %See also: any, logic_all
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18z
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1916
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1916-L1918
    %
    %
     [varargout{1:nargout}] = casadiMEX(423, varargin{:});
    end
    function varargout = any(varargin)
    %ANY True if any entry equals one.
    %
    %  DM = ANY(DM x)
    %  SX = ANY(SX x)
    %
    %
    %Returns a 1-by-1 matrix. A matrix with structural zeros gives false. Not
    %available in Python (shadowed by the builtin); use logic_any or sum1/sum2.
    %
    %::
    %
    %  >> any(DM([0; 1])), any(DM([0; 0]))
    %  1
    %  0
    %  >> any(DM(Sparsity.diag(2)))
    %  0
    %  
    %
    %See also: all, logic_any
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18y
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1894
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1894-L1896
    %
    %
     [varargout{1:nargout}] = casadiMEX(424, varargin{:});
    end
    function varargout = adj(varargin)
    %ADJ Adjugate (classical adjoint) of a square matrix.
    %
    %  DM = ADJ(DM A)
    %  SX = ADJ(SX A)
    %
    %
    %Transpose of the cofactor matrix, computed by Laplace expansion. For an
    %invertible matrix inv(A) == adj(A)/det(A). Cost grows factorially with the
    %size; intended for small (symbolic) matrices. A structural zero cofactor
    %stays structurally zero. A non-square input raises an error.
    %
    %::
    %
    %  >> adj(DM([1 2; 3 4]))
    %  [[4, -2],
    %   [-3, 1]]
    %  >> X = SX.sym('X', 2, 2);
    %  >> adj(X)
    %  [[X_3, (-X_2)],
    %   [(-X_1), X_0]]
    %  >> adj(DM(5)), adj(DM(Sparsity.diag(3))).nnz()
    %  1
    %  3
    %  
    %
    %See also: inv_minor, cofactor, det
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18p
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1423
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1423-L1425
    %
    %
     [varargout{1:nargout}] = casadiMEX(425, varargin{:});
    end
    function varargout = minor(varargin)
    %MINOR Minor of a square matrix: determinant with one column and one row removed.
    %
    %  DM = MINOR(DM x, int i, int j)
    %  SX = MINOR(SX x, int i, int j)
    %
    %
    %Note the argument order: ``i`` is the column that is removed, ``j`` the row.
    %The input must be square; a 1-by-1 input gives 1.
    %
    %
    %
    %Parameters:
    %    x: Square matrix
    %    i: Column index to remove (zero-based)
    %    j: Row index to remove (zero-based)
    %
    %::
    %
    %  >> A = DM([1 2 3; 0 1 4; 5 6 0]);
    %  >> minor(A, 0, 1)
    %  -18
    %  >> X = SX.sym('X', 2, 2);
    %  >> minor(X, 0, 1)
    %  X_2
    %  
    %
    %See also: cofactor, adj, det
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18q
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1472
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1472-L1474
    %
    %
     [varargout{1:nargout}] = casadiMEX(426, varargin{:});
    end
    function varargout = cofactor(varargin)
    %COFACTOR Cofactor of a square matrix: (-1)^(i+j) times minor(x, i, j)
    %
    %  DM = COFACTOR(DM x, int i, int j)
    %  SX = COFACTOR(SX x, int i, int j)
    %
    %
    %Same argument convention as minor: ``i`` is a column index, ``j`` a row
    %index.
    %
    %::
    %
    %  >> A = DM([1 2 3; 0 1 4; 5 6 0]);
    %  >> cofactor(A, 0, 1), cofactor(A, 0, 0)
    %  18
    %  -24
    %  
    %
    %See also: minor, adj
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18r
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1508
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1508-L1510
    %
    %
     [varargout{1:nargout}] = casadiMEX(427, varargin{:});
    end
    function varargout = qr(varargin)
    %QR Dense QR factorization using the modified Gram-Schmidt algorithm.
    %
    %  [DM OUTPUT1, DM OUTPUT2] = QR(DM A)
    %  [SX OUTPUT1, SX OUTPUT2] = QR(SX A)
    %
    %
    %Factorizes A = Q*R with Q of the same shape as A (orthonormal columns) and R
    %square upper triangular. More stable than classical Gram- Schmidt, but
    %breaks down (nan entries, no error) when the columns of A are (nearly)
    %linearly dependent. A must have at least as many rows as columns. Works
    %symbolically on SX. See J. Demmel: Applied Numerical Linear Algebra
    %(algorithm 3.1). In Python and MATLAB, Q and R are returned as a tuple.
    %
    %::
    %
    %  >> [Q, R] = qr(DM([3 1; 4 2]));
    %  >> Q
    %  [[0.6, -0.8],
    %   [0.8, 0.6]]
    %  >> R
    %  [[5, 2.2],
    %   [00, 0.4]]
    %  >> Q*R
    %  [[3, 1],
    %   [4, 2]]
    %  >> try, [Q, R] = qr(DM([1 2 3])); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: qr_sparse, chol, ldl
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18s
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1582
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1582-L1584
    %
    %
     [varargout{1:nargout}] = casadiMEX(428, varargin{:});
    end
    function varargout = qr_sparse(varargin)
    %QR_SPARSE Sparse direct QR factorization with Householder reflections.
    %
    %  [DM OUTPUT1, DM OUTPUT2, DM OUTPUT3, [int] OUTPUT4, [int] OUTPUT5] = QR_SPARSE(DM A, bool amd)
    %  [SX OUTPUT1, SX OUTPUT2, SX OUTPUT3, [int] OUTPUT4, [int] OUTPUT5] = QR_SPARSE(SX A, bool amd)
    %
    %
    %Computes a compact representation of Q (Householder vectors ``V`` and
    %scaling factors ``beta``), the upper triangular factor ``R`` and the row and
    %column permutations ``prinv`` and ``pc`` that were applied, so that the
    %factors can be reused by qr_solve. See T. Davis: Direct Methods for Sparse
    %Linear Systems. Works symbolically on SX.
    %
    %
    %
    %Parameters:
    %    A: Matrix to factorize
    %    amd: Use an approximate minimum degree column ordering to reduce fill-in
    %
    %
    %
    %Returns:
    %    V, R, beta, prinv, pc (a tuple in Python)
    %
    %::
    %
    %  >> A = DM([3 1; 4 2]);
    %  >> [V, R, beta, prinv, pc] = qr_sparse(A);
    %  >> R
    %  [[5, 2.2],
    %   [00, 0.4]]
    %  >> qr_solve(DM([1; 2]), V, R, beta, prinv, pc)
    %  [0, 1]
    %  
    %
    %See also: qr_solve, Sparsity::qr_sparse, qr
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18t
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1638
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1638-L1642
    %
    %
     [varargout{1:nargout}] = casadiMEX(429, varargin{:});
    end
    function varargout = qr_solve(varargin)
    %QR_SOLVE Solve A*x = b (or A^T*x = b) with the factors returned by qr_sparse.
    %
    %  DM = QR_SOLVE(DM b, DM v, DM r, DM beta, [int] prinv, [int] pc, bool tr)
    %  SX = QR_SOLVE(SX b, SX v, SX r, SX beta, [int] prinv, [int] pc, bool tr)
    %
    %
    %
    %
    %Parameters:
    %    b: Right-hand side, one column per system; a sparse ``b`` is densified
    %    v, r, beta, prinv, pc: Output of qr_sparse(A)
    %    tr: Solve with the transpose of A instead
    %
    %
    %
    %Returns:
    %    Dense solution with the shape of ``b``
    %
    %::
    %
    %  >> A = DM([3 1; 4 2]);
    %  >> [V, R, beta, prinv, pc] = qr_sparse(A);
    %  >> qr_solve(DM([1; 2]), V, R, beta, prinv, pc, true)
    %  [-3, 2.5]
    %  >> solve(A', DM([1; 2]))
    %  [-3, 2.5]
    %  
    %
    %See also: qr_sparse, solve
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18u
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1688
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1688-L1693
    %
    %
     [varargout{1:nargout}] = casadiMEX(430, varargin{:});
    end
    function varargout = ldl(varargin)
    %LDL Sparse LDL^T factorization of a symmetric matrix.
    %
    %  [DM OUTPUT1, DM OUTPUT2, [int] OUTPUT3] = LDL(DM A, bool amd)
    %  [SX OUTPUT1, SX OUTPUT2, [int] OUTPUT3] = LDL(SX A, bool amd)
    %
    %
    %Computes A(p, p) = L*diag(D)*L^T with L unit lower triangular. Returns ``D``
    %as a vector, ``LT`` holding the strictly upper triangular entries of L^T
    %(the unit diagonal is omitted), and the permutation ``p``. Only the upper
    %triangle of A is referenced. The sparsity pattern of A must be symmetric.
    %Only guaranteed to work for positive definite matrices (no pivoting). Works
    %symbolically on SX.
    %
    %
    %
    %Parameters:
    %    A: Square matrix with symmetric sparsity pattern
    %    amd: Use an approximate minimum degree ordering to reduce fill-in
    %
    %
    %
    %Returns:
    %    D, LT, p (a tuple in Python)
    %
    %::
    %
    %  >> [D, LT, p] = ldl(DM([4 2; 2 3]));
    %  >> D, p
    %  [4, 2]
    %  0 1
    %  >> LT
    %  [[00, 0.5],
    %   [00, 00]]
    %  >> L = DM.eye(2) + LT';
    %  >> L*diag(D)*L'
    %  [[4, 2],
    %   [2, 3]]
    %  
    %
    %See also: ldl_solve, chol, Sparsity::ldl
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18w
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1823
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1823-L1826
    %
    %
     [varargout{1:nargout}] = casadiMEX(431, varargin{:});
    end
    function varargout = ldl_solve(varargin)
    %LDL_SOLVE Solve A*x = b with the factors returned by ldl.
    %
    %  DM = LDL_SOLVE(DM b, DM D, DM LT, [int] p)
    %  SX = LDL_SOLVE(SX b, SX D, SX LT, [int] p)
    %
    %
    %
    %
    %Parameters:
    %    b: Right-hand side, one column per system; a sparse ``b`` is densified
    %    D, LT, p: Output of ldl(A)
    %
    %
    %
    %Returns:
    %    Dense solution with the shape of ``b``
    %
    %::
    %
    %  >> A = DM([4 2; 2 3]);
    %  >> [D, LT, p] = ldl(A);
    %  >> ldl_solve(DM([1; 2]), D, LT, p)
    %  [-0.125, 0.75]
    %  >> solve(A, DM([1; 2]))
    %  [-0.125, 0.75]
    %  
    %
    %See also: ldl, solve
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18x
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1871
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1871-L1874
    %
    %
     [varargout{1:nargout}] = casadiMEX(432, varargin{:});
    end
    function varargout = chol(varargin)
    %CHOL Cholesky factorization of a symmetric positive definite matrix.
    %
    %  DM = CHOL(DM A)
    %  SX = CHOL(SX A)
    %
    %
    %Returns the upper triangular factor R with R^T*R == A, obtained from the
    %sparse LDL^T factorization (without fill-reducing permutation) as
    %diag(sqrt(D))*L^T. The sparsity pattern of A must be symmetric; otherwise an
    %error is raised. An indefinite A gives nan entries without an error. Works
    %symbolically on SX.
    %
    %::
    %
    %  >> R = chol(DM([4 2; 2 3]));
    %  >> R
    %  [[2, 1],
    %   [00, 1.41421]]
    %  >> R'*R
    %  [[4, 2],
    %   [2, 3]]
    %  >> chol(DM(Sparsity.diag(3)) * 4).nnz()
    %  3
    %  
    %
    %See also: ldl, qr
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18v
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1750
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1750-L1752
    %
    %
     [varargout{1:nargout}] = casadiMEX(433, varargin{:});
    end
    function varargout = norm_inf_mul(varargin)
    %NORM_INF_MUL Infinity norm of a matrix product, without forming the product.
    %
    %  DM = NORM_INF_MUL(DM x, DM y)
    %  SX = NORM_INF_MUL(SX x, SX y)
    %
    %
    %Equals norm_inf(mtimes(x, y)): the largest absolute entry of x*y. Exploits
    %sparsity; a shape mismatch raises an error. Works symbolically on SX.
    %
    %::
    %
    %  >> A = DM([1 2; 3 4]);
    %  >> norm_inf_mul(A, A), norm_inf(A*A)
    %  22
    %  22
    %  
    %
    %See also: norm_inf, mtimes
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_190
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1954
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1954-L1956
    %
    %
     [varargout{1:nargout}] = casadiMEX(434, varargin{:});
    end
    function varargout = sparsify(varargin)
    %SPARSIFY Make a matrix sparse by turning numerical zeros into structural zeros.
    %
    %  DM = SPARSIFY(DM A, double tol)
    %  SX = SPARSIFY(SX A, double tol)
    %
    %
    %Every stored entry with absolute value at most ``tol`` is dropped from the
    %sparsity pattern. With the default tol=0 only exact zeros are removed; SX
    %entries that the symbolic simplifications already reduced to the constant 0
    %count as zeros. Returns a new matrix; the input is unchanged.
    %
    %
    %
    %Parameters:
    %    A: Matrix to compact
    %    tol: Absolute threshold below which an entry counts as zero
    %
    %::
    %
    %  >> sparsify(DM([1 0; 0 2]))
    %  [[1, 00],
    %   [00, 2]]
    %  >> A = DM([1 0; 1e-9 2]);
    %  >> fprintf('%d %d\\n', sparsify(A).nnz(), sparsify(A, 1e-6).nnz())
    %  3 2
    %  >> x = SX.sym('x');
    %  >> sparsify([x; 0; x * 0])
    %  [x, 00, 00]
    %  
    %
    %See also: densify, has_zeros
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_191
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2016
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2016-L2018
    %
    %
     [varargout{1:nargout}] = casadiMEX(435, varargin{:});
    end
    function varargout = expand(varargin)
    %EXPAND Expand a scalar SX expression as a weighted sum of terms with constant
    %
    %  [DM OUTPUT1, DM OUTPUT2] = EXPAND(DM ex)
    %  [SX OUTPUT1, SX OUTPUT2] = EXPAND(SX ex)
    %
    %weights.
    %
    %Collects additions, subtractions and multiplications by constants so that ex
    %== dot(weights, terms), merging repeated terms. Any other operation (a
    %product of two non-constant factors, a function call, ...) is kept as a
    %single term with weight 1. The input must be a scalar SX; DM is not
    %supported.
    %
    %
    %
    %Returns:
    %    weights and terms, both column vectors (a tuple in Python)
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> [w, t] = expand(3*x - x + 5*y);
    %  >> w, t
    %  [2, 5]
    %  [x, y]
    %  >> [w, t] = expand(3*(x + y) + 1);
    %  >> t
    %  [x, y, 1]
    %  
    %
    %See also: linear_coeff
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_192
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2071
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2071-L2074
    %
    %
     [varargout{1:nargout}] = casadiMEX(436, varargin{:});
    end
    function varargout = pw_const(varargin)
    %PW_CONST Piecewise constant function of a scalar symbolic variable.
    %
    %  DM = PW_CONST(DM t, DM tval, DM val)
    %  SX = PW_CONST(SX t, SX tval, SX val)
    %
    %
    %Builds an SX expression that equals val[0] for t < tval[0], val[k] for
    %tval[k-1] <= t < tval[k] and val[n-1] for t >= tval[n-2], with n =
    %val.numel(). ``tval`` must be increasing. The result is a sum of step
    %functions, so it is not smooth; its derivative with respect to ``t`` is zero
    %almost everywhere. Only defined for SX.
    %
    %
    %
    %Parameters:
    %    t: Scalar SX variable (e.g. time)
    %    tval: Breakpoints, length n-1; a length mismatch raises an error
    %    val: Function value on each interval, length n
    %
    %::
    %
    %  >> t = SX.sym('t');
    %  >> e = pw_const(t, [0 2], [7 1 3]);
    %  >> f = Function('f', {t}, {e});
    %  >> f([-1; 0; 1; 2; 5])
    %  [7, 1, 1, 3, 3]
    %  >> try, pw_const(t, 0, [7 1 3]); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: pw_lin, if_else, interpolant
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_193
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2133
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2133-L2137
    %
    %
     [varargout{1:nargout}] = casadiMEX(437, varargin{:});
    end
    function varargout = pw_lin(varargin)
    %PW_LIN Piecewise linear function of a scalar symbolic variable.
    %
    %  DM = PW_LIN(DM t, DM tval, DM val)
    %  SX = PW_LIN(SX t, SX tval, SX val)
    %
    %
    %Builds an SX expression that interpolates linearly between the points
    %(tval[k], val[k]). Outside [tval[0], tval[N-1]] the first and last segments
    %are extrapolated. Only defined for SX.
    %
    %
    %
    %Parameters:
    %    t: Scalar SX variable (e.g. time)
    %    tval: Breakpoints, increasing, at least two
    %    val: Function values at the breakpoints, same length as ``tval``
    %
    %::
    %
    %  >> t = SX.sym('t');
    %  >> f = Function('f', {t}, {pw_lin(t, [0 1 3], [0 2 1])});
    %  >> f([-1; 0; 0.5; 1; 2; 3; 4])
    %  [-2, 0, 1, 2, 1.5, 1, 0.5]
    %  >> try, pw_lin(t, 0, 7); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: pw_const, interpolant
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_194
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2194
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2194-L2197
    %
    %
     [varargout{1:nargout}] = casadiMEX(438, varargin{:});
    end
    function varargout = heaviside(varargin)
    %HEAVISIDE Heaviside step function, elementwise.
    %
    %  DM = HEAVISIDE(DM x)
    %  SX = HEAVISIDE(SX x)
    %
    %
    %H(x) = 0 for x < 0, 1/2 for x == 0 and 1 for x > 0, computed as (1 +
    %sign(x))/2. Structural zeros of a sparse input become 1/2. Not defined for
    %MX.
    %
    %::
    %
    %  >> heaviside(DM([-1; 0; 1]))
    %  [0, 0.5, 1]
    %  >> heaviside(SX.sym('x'))
    %  ((1+sign(x))/2)
    %  
    %
    %See also: ramp, rectangle, sign
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_195
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2234
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2234-L2236
    %
    %
     [varargout{1:nargout}] = casadiMEX(439, varargin{:});
    end
    function varargout = rectangle(varargin)
    %RECTANGLE Rectangle (gate, pulse, window) function, elementwise.
    %
    %  DM = RECTANGLE(DM x)
    %  SX = RECTANGLE(SX x)
    %
    %
    %1 for |x| < 1/2, 1/2 for |x| == 1/2 and 0 for |x| > 1/2, built from sign.
    %Not defined for MX.
    %
    %::
    %
    %  >> rectangle(DM([-1; -0.5; 0; 0.5; 1]))
    %  [0, 0.5, 1, 0.5, 0]
    %  
    %
    %See also: triangle, heaviside
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23n
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2267
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2267-L2269
    %
    %
     [varargout{1:nargout}] = casadiMEX(440, varargin{:});
    end
    function varargout = triangle(varargin)
    %TRIANGLE Triangle (hat) function, elementwise.
    %
    %  DM = TRIANGLE(DM x)
    %  SX = TRIANGLE(SX x)
    %
    %
    %1 - |x| for |x| < 1 and 0 otherwise, built from rectangle and fabs. Not
    %defined for MX.
    %
    %::
    %
    %  >> triangle(DM([-1; -0.5; 0; 0.5; 1]))
    %  [0, 0.5, 1, 0.5, 0]
    %  
    %
    %See also: rectangle, ramp
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23o
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2299
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2299-L2301
    %
    %
     [varargout{1:nargout}] = casadiMEX(441, varargin{:});
    end
    function varargout = ramp(varargin)
    %RAMP Ramp function, elementwise.
    %
    %  DM = RAMP(DM x)
    %  SX = RAMP(SX x)
    %
    %
    %x for x > 0 and 0 for x <= 0, computed as x*heaviside(x). Also called the
    %slope function or relu. Not defined for MX; use fmax(x, 0) for an MX-
    %compatible alternative.
    %
    %::
    %
    %  >> ramp(DM([0; 0.5; 3]))
    %  [0, 0.5, 3]
    %  >> ramp(SX.sym('x'))
    %  (x*((1+sign(x))/2))
    %  
    %
    %See also: heaviside, fmax
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23p
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2338
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2338-L2340
    %
    %
     [varargout{1:nargout}] = casadiMEX(442, varargin{:});
    end
    function varargout = gauss_quadrature(varargin)
    %GAUSS_QUADRATURE Integrate a scalar SX expression over [a, b] with 5-point Gauss- Legendre
    %
    %  DM = GAUSS_QUADRATURE(DM f, DM x, DM a, DM b, int order)
    %  SX = GAUSS_QUADRATURE(SX f, SX x, SX a, SX b, int order)
    %  DM = GAUSS_QUADRATURE(DM f, DM x, DM a, DM b, int order, DM w)
    %  SX = GAUSS_QUADRATURE(SX f, SX x, SX a, SX b, int order, SX w)
    %
    %quadrature.
    %
    %Evaluates ``f`` at the five Gauss points of [a, b] and returns the weighted
    %sum, which is exact for polynomials in ``x`` up to degree 9. Only defined
    %for SX.
    %
    %
    %
    %Parameters:
    %    f: Scalar expression to integrate; it may depend only on ``x``
    %    x: Scalar symbolic integration variable
    %    a: Lower bound, a numeric constant
    %    b: Upper bound, a numeric constant
    %    order: Must be 5; any other value raises an error
    %    w: Reserved; must be empty
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> try, gauss_quadrature(x^2, x, 0, 1, 3); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: integrator
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_196
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2384
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2384-L2388
    %
    %
     [varargout{1:nargout}] = casadiMEX(443, varargin{:});
    end
    function varargout = taylor(varargin)
    %TAYLOR Univariate Taylor series expansion.
    %
    %  DM = TAYLOR(DM ex, DM x, DM a, int order)
    %  SX = TAYLOR(SX ex, SX x, SX a, int order)
    %
    %
    %Expands ``ex`` around ``a`` with respect to the scalar symbol ``x`` up to
    %the given order: ex(a) + ex'(a)*(x-a) + ex''(a)*(x-a)^2/2! + ... +
    %ex^(order)(a)*(x-a)^order/order! The expansion is done entrywise for a dense
    %matrix ``ex``; sparse ``ex`` raises an error. ``a`` may itself be symbolic.
    %The two-argument form expands around 0 to first order. Only defined for SX.
    %
    %
    %
    %Parameters:
    %    ex: Dense SX expression to expand
    %    x: Scalar SX symbol
    %    a: Scalar expansion point, default 0
    %    order: Highest power of (x-a) kept, default 1; 0 gives ex(a)
    %
    %::
    %
    %  >> x = SX.sym('x'); a = SX.sym('a');
    %  >> taylor(sin(x), x)
    %  x
    %  >> taylor(sin(x), x, a, 1)
    %  (sin(a)+(cos(a)*(x-a)))
    %  >> taylor(exp(x), x, 0, 3)
    %  @1=sq(x), (((1+x)+(0.5*@1))+(0.166667*(@1*x)))
    %  >> taylor([sin(x); cos(x)], x, 0, 2)
    %  [x, (1+(-0.5*sq(x)))]
    %  
    %
    %See also: mtaylor, linearize, linear_coeff
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23q
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2457
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2457-L2460
    %
    %
     [varargout{1:nargout}] = casadiMEX(444, varargin{:});
    end
    function varargout = mtaylor(varargin)
    %MTAYLOR Multivariate Taylor series expansion.
    %
    %  DM = MTAYLOR(DM ex, DM x, DM a, int order)
    %  SX = MTAYLOR(SX ex, SX x, SX a, int order)
    %  DM = MTAYLOR(DM ex, DM x, DM a, int order, [int] order_contributions)
    %  SX = MTAYLOR(SX ex, SX x, SX a, int order, [int] order_contributions)
    %
    %
    %Expands ``ex`` around the point ``a`` with respect to the symbols in ``x``,
    %keeping all terms whose total degree is at most ``order``. The total degree
    %of x^n*y^m is n+m. ``ex`` and ``x`` must be dense; ``a`` must have the same
    %number of entries as ``x``. Only defined for SX.
    %
    %
    %
    %Parameters:
    %    ex: Dense SX expression to expand
    %    x: Vector of SX symbols
    %    a: Expansion point, a vector of the same length as ``x``
    %    order: Maximum total degree, default 1 (linearization)
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y'); a = SX.sym('a'); b = SX.sym('b');
    %  >> mtaylor(sin(x + y), [x; y], [a; b], 1)
    %  ((sin((a+b))+(cos((a+b))*(x-a)))+(cos((a+b))*(y-b)))
    %  >> mtaylor(exp(x * y), [x; y], DM([0; 0]), 2)
    %  @1=2, ((1+((x*y)/@1))+((y*x)/@1))
    %  
    %
    %See also: taylor
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23r
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2511
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2511-L2514
    %
    %
     [varargout{1:nargout}] = casadiMEX(445, varargin{:});
    end
    function varargout = poly_coeff(varargin)
    %POLY_COEFF Extract the polynomial coefficients of a scalar expression in one symbol.
    %
    %  DM = POLY_COEFF(DM ex, DM x)
    %  SX = POLY_COEFF(SX ex, SX x)
    %
    %
    %Returns the coefficients in decreasing power order (highest degree first),
    %as a column vector; the constant term is last. Coefficients may be symbolic
    %in other variables. Found by repeated differentiation, so an expression that
    %is not polynomial in ``x`` raises an error. Only defined for SX.
    %
    %
    %
    %Parameters:
    %    ex: Scalar SX expression that is a polynomial in ``x``
    %    x: Scalar SX symbol
    %
    %::
    %
    %  >> x = SX.sym('x'); a = SX.sym('a');
    %  >> poly_coeff(3*x^2 + 2*x + 1, x)
    %  [3, 2, 1]
    %  >> poly_coeff((x - a)*(x + a), x)
    %  [1, 0, (-sq(a))]
    %  >> try, poly_coeff(sin(x), x); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: poly_roots, polyval
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_197
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2605
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2605-L2608
    %
    %
     [varargout{1:nargout}] = casadiMEX(446, varargin{:});
    end
    function varargout = poly_roots(varargin)
    %POLY_ROOTS Roots of a polynomial given by its coefficients, in closed form.
    %
    %  DM = POLY_ROOTS(DM p)
    %  SX = POLY_ROOTS(SX p)
    %
    %
    %``p`` is a dense column vector of coefficients in decreasing power order, as
    %returned by poly_coeff. Closed-form formulas are used for degrees 1 to 4; a
    %zero constant term is split off as a root 0 first. Higher degrees raise an
    %error. All roots are assumed real: complex roots give nan. The result stays
    %symbolic for symbolic coefficients. Only defined for SX; pass SX(p) for
    %numeric coefficients.
    %
    %::
    %
    %  >> poly_roots(SX([1; -3; 2]))
    %  [1, 2]
    %  >> evalf(poly_roots(SX([1; -6; 11; -6])))
    %  [3, 1, 2]
    %  >> a = SX.sym('a');
    %  >> poly_roots([a; 2])
    %  (-2/a)
    %  >> try, poly_roots(SX([1; 1; 1; 1; 1; 1])); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: poly_coeff, eig_symbolic
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_198
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2664
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2664-L2666
    %
    %
     [varargout{1:nargout}] = casadiMEX(447, varargin{:});
    end
    function varargout = eig_symbolic(varargin)
    %EIG_SYMBOLIC Eigenvalues of a square SX matrix in closed form.
    %
    %  DM = EIG_SYMBOLIC(DM m)
    %  SX = EIG_SYMBOLIC(SX m)
    %
    %
    %Splits the matrix into its strongly connected (block diagonal) components
    %and solves the characteristic polynomial of each block with poly_roots, so
    %every block may be at most 4-by-4. Larger blocks raise an error. Eigenvalues
    %are assumed real. Returns a column vector; the order follows the block
    %structure, not the magnitude. Only defined for SX; pass SX(m) for a numeric
    %matrix.
    %
    %::
    %
    %  >> evalf(eig_symbolic(SX([2 1; 1 2])))
    %  [1, 3]
    %  >> a = SX.sym('a'); b = SX.sym('b'); c = SX.sym('c'); d = SX.sym('d');
    %  >> eig_symbolic([a b; c d])
    %  @1=(d+a), @2=sqrt((sq(@1)-(4*((a*d)-(b*c))))), @3=2, [((@1-@2)/@3), ((@1+@2)/@3)]
    %  >> evalf(eig_symbolic(SX.eye(5) * 3))'
    %  [[3, 3, 3, 3, 3]]
    %  
    %
    %See also: poly_roots, Sparsity::scc
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_199
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2720
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2720-L2722
    %
    %
     [varargout{1:nargout}] = casadiMEX(448, varargin{:});
    end
    function self = MatrixCommon(varargin)
    %MATRIXCOMMON 
    %
    %  new_obj = MATRIXCOMMON()
    %
    %
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(449, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
  end
  methods(Static)
  end
end
