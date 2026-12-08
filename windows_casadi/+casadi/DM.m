classdef  DM < casadi.MatrixCommon & casadi.GenericExpressionCommon & casadi.GenDM & casadi.PrintableCommon
    %DM 
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function varargout = has_nz(self,varargin)
    %HAS_NZ Check whether element (rr, cc) is a structural nonzero.
    %
    %  bool = HAS_NZ(self, int rr, int cc)
    %
    %
    %Looks only at the sparsity pattern; a stored numerical zero still counts as
    %a nonzero. Negative indices count from the end. An index past the end raises
    %an error.
    %
    %::
    %
    %  >> S = DM(Sparsity.diag(2));
    %  >> fprintf('%d %d %d\\n', S.has_nz(0, 0), S.has_nz(0, 1), DM([0; 1]).has_nz(0, 0))
    %  1 0 1
    %  
    %
    %See also: has_zeros, Sparsity::has_nz
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2op
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L542
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L75-L77
    %
    %
      [varargout{1:nargout}] = casadiMEX(450, self, varargin{:});
    end
    function varargout = nonzero(self,varargin)
    %NONZERO Truth value of a 1-by-1 matrix (Python: bool(x))
    %
    %  bool = NONZERO(self)
    %
    %
    %Only defined for 1-by-1 matrices; other shapes raise an error. A
    %structurally empty 1-by-1 matrix is false. A symbolic SX entry raises an
    %error unless the on-the-fly simplifications already decided its value (x==x
    %is true).
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2oq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L576
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L80-L86
    %
    %
      [varargout{1:nargout}] = casadiMEX(451, self, varargin{:});
    end
    function varargout = get(self,varargin)
    %GET 
    %
    %  DM = GET(self, bool ind1, Sparsity sp)
    %  DM = GET(self, bool ind1, Slice rr)
    %  DM = GET(self, bool ind1, IM rr)
    %  DM = GET(self, bool ind1, Slice rr, Slice cc)
    %  DM = GET(self, bool ind1, Slice rr, IM cc)
    %  DM = GET(self, bool ind1, IM rr, Slice cc)
    %  DM = GET(self, bool ind1, IM rr, IM cc)
    %
    %
    %.......
    %
    %::
    %
    %  GET(self, bool ind1, Sparsity sp)
    %  GET(self, bool ind1, IM rr)
    %  GET(self, bool ind1, Slice rr, IM cc)
    %  GET(self, bool ind1, IM rr, Slice cc)
    %  GET(self, bool ind1, IM rr, IM cc)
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
    %  GET(self, bool ind1, Slice rr)
    %
    %
    %
    %Get elements by a single (linear) index.
    %
    %Backs the Python expressions x[k] and x[sp]. The index addresses elements,
    %not nonzeros, in column-major order: element (i, j) has linear index i +
    %j*size1(). Negative indices count from the end; out- of-range indices raise
    %an error.
    %
    %
    %
    %- A scalar index returns a 1-by-1 matrix. If that element is a structural zero, the result is structurally empty (prints 00).
    %- A Slice (Python slice) or a list of indices returns a column vector, except that indexing a row vector gives a row vector.
    %- A matrix of indices (IM) returns a matrix of the same shape.
    %- A Sparsity pattern must have the same shape as the matrix; the result is the projection of the matrix onto that pattern (entries outside it are dropped).
    %
    %
    %
    %Note that the result of a comparison such as A > 2 is a DM of zeros and
    %ones, not a boolean mask: indexing with it uses those values as linear
    %indices. Use a Sparsity pattern or the nz accessor for masking.
    %
    %
    %
    %Parameters:
    %    ind1: True for one-based indices (MATLAB); Python always passes false
    %    rr: Linear index, Slice or list/matrix of indices
    %    sp: Sparsity pattern of the same shape as the matrix
    %
    %::
    %
    %  >> A = DM([1 2 3; 4 5 6]);
    %  >> A(2), A(3), A(end)
    %  4
    %  2
    %  6
    %  >> A([1 6])
    %  [[1, 6]]
    %  >> A(Sparsity.diag(2, 3))
    %  [[1, 00, 00],
    %   [00, 5, 00]]
    %  >> S = DM(Sparsity.diag(2));
    %  >> S(2)
    %  00
    %  >> A.get(true, [1; 2])
    %  [1, 4]
    %  >> try, A(7); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: set, get_nz, Sparsity::sub
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2or
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L663
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L144-L159
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  GET(self, bool ind1, Slice rr, Slice cc)
    %
    %
    %
    %Get a submatrix by row and column indices.
    %
    %Backs the Python expression x[i, j]. Each of ``rr`` and ``cc`` is a scalar,
    %a Slice or a list/vector of indices (any order, repetitions allowed,
    %negative counts from the end). The result has len(rr) rows and len(cc)
    %columns and keeps the sparsity of the selected entries. Two scalar indices
    %give a 1-by-1 matrix (structurally empty when the entry is a structural
    %zero). Out-of-range indices raise an error.
    %
    %
    %
    %Parameters:
    %    ind1: True for one-based indices (MATLAB); Python always passes false
    %    rr: Row index, Slice or list/matrix of row indices
    %    cc: Column index, Slice or list/matrix of column indices
    %
    %::
    %
    %  >> A = DM([1 2 3; 4 5 6]);
    %  >> A(1, 2), A(2, end)
    %  2
    %  6
    %  >> A(:, 2)
    %  [2, 5]
    %  >> A([2 1], [1 3])
    %  [[4, 6],
    %   [1, 3]]
    %  >> B = A(2:1, :); disp(B.dim())
    %  0x3
    %  >> x = SX.sym('x', 2, 2);
    %  >> x(1, :)
    %  [[x_0, x_2]]
    %  >> S = DM(Sparsity.diag(2));
    %  >> S(2, 1)
    %  00
    %  >> try, A(3, 1); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: set
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2os
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L755
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L89-L104
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(452, self, varargin{:});
    end
    function varargout = set(self,varargin)
    %SET 
    %
    %  SET(self, DM m, bool ind1, Sparsity sp)
    %  SET(self, DM m, bool ind1, Slice rr)
    %  SET(self, DM m, bool ind1, IM rr)
    %  SET(self, DM m, bool ind1, Slice rr, Slice cc)
    %  SET(self, DM m, bool ind1, Slice rr, IM cc)
    %  SET(self, DM m, bool ind1, IM rr, Slice cc)
    %  SET(self, DM m, bool ind1, IM rr, IM cc)
    %
    %
    %.......
    %
    %::
    %
    %  SET(self, DM m, bool ind1, Sparsity sp)
    %  SET(self, DM m, bool ind1, IM rr)
    %  SET(self, DM m, bool ind1, Slice rr, IM cc)
    %  SET(self, DM m, bool ind1, IM rr, Slice cc)
    %  SET(self, DM m, bool ind1, IM rr, IM cc)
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
    %  SET(self, DM m, bool ind1, Slice rr)
    %
    %
    %
    %Assign elements by a single (linear) index.
    %
    %Backs the Python statements x[k] = v and x[sp] = v. Indices are linear,
    %column-major and zero-based (see get). The matrix is modified in place.
    %
    %
    %
    %- ``m`` must be a scalar (assigned to every selected element) or have as many entries as there are indices (a vector of the other orientation is transposed). Any other shape raises an error.
    %- Assigning to a structural zero inserts a new nonzero; the sparsity pattern grows. Assigning a structurally empty value (e.g. DM(1, 1)) removes the entry instead.
    %- With a Sparsity index of the same shape, the entries at the pattern's positions receive ``m`` (a scalar) or the corresponding entries of ``m`` (a matrix).
    %
    %
    %
    %
    %
    %Parameters:
    %    m: Value(s) to assign
    %    ind1: True for one-based indices (MATLAB); Python always passes false
    %    rr: Linear index, Slice or list/matrix of indices
    %    sp: Sparsity pattern of the same shape as the matrix
    %
    %::
    %
    %  >> A = DM([1 2; 3 4]);
    %  >> A(2) = 10; A([1 4]) = [7 8];
    %  >> A
    %  [[7, 2],
    %   [10, 8]]
    %  >> A(Sparsity.diag(2)) = 0;
    %  >> A
    %  [[0, 2],
    %   [10, 0]]
    %  >> S = DM(Sparsity.diag(2));
    %  >> S(2) = 5;
    %  >> S.nnz(), S(1, 2)
    %  3
    %  00
    %  >> try, A([1 2]) = [1 2 3]; catch e, disp('error'); end
    %  error
    %  
    %
    %See also: get, set_nz, erase
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ot
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L848
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L295-L311
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SET(self, DM m, bool ind1, Slice rr, Slice cc)
    %
    %
    %
    %Assign a submatrix by row and column indices.
    %
    %Backs the Python statement x[i, j] = v. The matrix is modified in place.
    %``m`` must be len(rr)-by-len(cc), a scalar (broadcast to all selected
    %entries) or a vector of the transposed orientation (transposed
    %automatically); other shapes raise an error. Assigning into structural zeros
    %inserts nonzeros; assigning a sparse ``m`` first erases the selected block,
    %so its structural zeros become structural zeros.
    %
    %
    %
    %Parameters:
    %    m: Value(s) to assign
    %    ind1: True for one-based indices (MATLAB); Python always passes false
    %    rr: Row index, Slice or list/matrix of row indices
    %    cc: Column index, Slice or list/matrix of column indices
    %
    %::
    %
    %  >> A = DM([1 2 3; 4 5 6]);
    %  >> A(1, 2) = 9; A(2, :) = 0;
    %  >> A
    %  [[1, 9, 3],
    %   [0, 0, 0]]
    %  >> A(1, :) = DM([7; 8; 9]);
    %  >> A(1, :)
    %  [[7, 8, 9]]
    %  >> A(:, 1) = DM(2, 1);
    %  >> A.nnz()
    %  4
    %  >> x = SX.sym('x', 2, 2);
    %  >> x(1, 1) = 0;
    %  >> x
    %  [[0, x_2],
    %   [x_1, x_3]]
    %  >> try, A(1, :) = [1 2]; catch e, disp('error'); end
    %  error
    %  
    %
    %See also: get
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ou
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L944
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L195-L211
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(453, self, varargin{:});
    end
    function varargout = get_nz(self,varargin)
    %GET_NZ 
    %
    %  DM = GET_NZ(self, bool ind1, Slice k)
    %  DM = GET_NZ(self, bool ind1, IM k)
    %
    %
    %.......
    %
    %::
    %
    %  GET_NZ(self, bool ind1, Slice k)
    %
    %
    %
    %Get structural nonzeros by their position in the nonzero storage.
    %
    %Backs the Python expression x.nz[k]. Index k runs over the nonzeros in
    %column-major order, 0 <= k < nnz(); negative values count from the end and
    %out-of-range values raise an error. Structural zeros are skipped, so for a
    %dense matrix this coincides with linear indexing. The result is a column
    %vector shaped like the index (a row vector when indexing a row vector; a
    %matrix for a matrix index). Iterating over x.nz in Python yields the
    %nonzeros one by one.
    %
    %
    %
    %Parameters:
    %    ind1: True for one-based indices (MATLAB); Python always passes false
    %    k: Nonzero index, Slice or list/matrix of indices
    %
    %::
    %
    %  >> S = DM(Sparsity.diag(3)); S(1, 3) = 7;
    %  >> S.get_nz(true, Slice())
    %  [1, 1, 7, 1]
    %  >> S.get_nz(true, 3), S.get_nz(true, [1; 3])
    %  7
    %  [1, 7]
    %  >> x = SX.sym('x', Sparsity.lower(2));
    %  >> x.get_nz(true, [1; 3])
    %  [x_0, x_2]
    %  >> SX.sym('e', 2, 0).get_nz(true, Slice()).dim()
    %  0x1
    %  >> try, S.get_nz(true, 5); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: set_nz, get, nonzeros
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ov
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1020
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L404-L413
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  GET_NZ(self, bool ind1, IM k)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(454, self, varargin{:});
    end
    function varargout = set_nz(self,varargin)
    %SET_NZ 
    %
    %  SET_NZ(self, DM m, bool ind1, Slice k)
    %  SET_NZ(self, DM m, bool ind1, IM k)
    %
    %
    %.......
    %
    %::
    %
    %  SET_NZ(self, DM m, bool ind1, Slice k)
    %
    %
    %
    %Assign structural nonzeros by their position in the nonzero storage.
    %
    %Backs the Python statement x.nz[k] = v. The sparsity pattern never changes:
    %only stored values are overwritten (writing 0 keeps the entry as a
    %structural nonzero). ``m`` must be a scalar (assigned to every selected
    %nonzero) or have as many entries as there are indices; a mismatch raises an
    %error.
    %
    %
    %
    %Parameters:
    %    m: Value(s) to assign
    %    ind1: True for one-based indices (MATLAB); Python always passes false
    %    k: Nonzero index, Slice or list/matrix of indices
    %
    %::
    %
    %  >> S = DM(Sparsity.diag(3));
    %  >> S.set_nz([4 5 6], true, 1:3); S.set_nz(0, true, 1);
    %  >> S
    %  [[0, 00, 00],
    %   [00, 5, 00],
    %   [00, 00, 6]]
    %  >> S.nnz()
    %  3
    %  >> try, S.set_nz([1 2 3], true, [1 2]); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: get_nz, set
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ow
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1087
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L445-L454
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SET_NZ(self, DM m, bool ind1, IM k)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(455, self, varargin{:});
    end
    function varargout = uplus(self,varargin)
    %UPLUS 
    %
    %  DM = UPLUS(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(456, self, varargin{:});
    end
    function varargout = uminus(self,varargin)
    %UMINUS 
    %
    %  DM = UMINUS(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(457, self, varargin{:});
    end
    function varargout = printme(self,varargin)
    %PRINTME 
    %
    %  DM = PRINTME(self, DM y)
    %
    %
      [varargout{1:nargout}] = casadiMEX(464, self, varargin{:});
    end
    function varargout = T(self,varargin)
    %T Transpose the matrix.
    %
    %  DM = T(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L1359
    %
    %
      [varargout{1:nargout}] = casadiMEX(465, self, varargin{:});
    end
    function varargout = print_split(self,varargin)
    %PRINT_SPLIT String representation of each nonzero and of the shared subexpressions.
    %
    %  [{char} OUTPUT, {char} OUTPUT] = PRINT_SPLIT(self)
    %
    %
    %Returns two lists: one string per nonzero (in storage order) and the
    %definitions of the intermediate expressions "@1", "@2", ... that the
    %nonzero strings refer to (always empty for DM).
    %
    %::
    %
    %  >> [nz, inter] = DM([1 2; 3 4]).print_split();
    %  >> disp(strjoin(cellstr(nz)', ' ')), disp(isempty(inter))
    %  1 3 2 4
    %  1
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> e = x * y;
    %  >> [nz, inter] = vertcat(e + 1, e - 1).print_split();
    %  >> disp(strjoin(cellstr(nz)', ' ')), disp(strjoin(cellstr(inter)', ' '))
    %  (@1+@2) (@1-@2)
    %  (x*y) 1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2oy
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2984
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L701-L705
    %
    %
      [varargout{1:nargout}] = casadiMEX(471, self, varargin{:});
    end
    function varargout = disp(self,varargin)
    %DISP Print a representation of the object to a stream.
    %
    %  std::ostream & = DISP(self, bool more)
    %
    %
    %Picks the layout automatically: scalar, vector, dense matrix (small or at
    %least half full) or sparse coordinate list. This is what str() and print()
    %use. ``more`` has no effect for matrices.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2oz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2994
    %
    %
      [varargout{1:nargout}] = casadiMEX(472, self, varargin{:});
    end
    function varargout = str(self,varargin)
    %STR Get the string representation that disp prints.
    %
    %  char = STR(self, bool more)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2997
    %
    %
      [varargout{1:nargout}] = casadiMEX(473, self, varargin{:});
    end
    function varargout = print_scalar(self,varargin)
    %PRINT_SCALAR Print a 1-by-1 matrix as a bare number or expression.
    %
    %  std::ostream & = PRINT_SCALAR(self)
    %
    %
    %A structurally empty 1-by-1 matrix prints as 00; other shapes raise an
    %error.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2p0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3022
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L619-L638
    %
    %
      [varargout{1:nargout}] = casadiMEX(474, self, varargin{:});
    end
    function varargout = print_vector(self,varargin)
    %PRINT_VECTOR Print a column vector as [a, b, ...], structural zeros as 00.
    %
    %  std::ostream & = PRINT_VECTOR(self, bool truncate)
    %
    %
    %Only column vectors are accepted; a row vector raises an error.
    %
    %
    %
    %Parameters:
    %    truncate: Print only the first and last 3 entries of vectors longer than 1000
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2p1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3045
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L641-L643
    %
    %
      [varargout{1:nargout}] = casadiMEX(475, self, varargin{:});
    end
    function varargout = print_dense(self,varargin)
    %PRINT_DENSE Print as a dense matrix, one row per line, structural zeros as 00.
    %
    %  std::ostream & = PRINT_DENSE(self, bool truncate)
    %
    %
    %Shared SX subexpressions are printed first as @1=..., @2=....
    %
    %
    %
    %Parameters:
    %    truncate: Print only 3 leading and trailing rows and columns when the matrix has more than 1000 elements and at least 7 rows or columns
    %
    %See also: print_sparse
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2p2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3073
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L691-L693
    %
    %
      [varargout{1:nargout}] = casadiMEX(476, self, varargin{:});
    end
    function varargout = print_sparse(self,varargin)
    %PRINT_SPARSE Print as a list of (row, col) -> value triplets, column-major order.
    %
    %  std::ostream & = PRINT_SPARSE(self, bool truncate)
    %
    %
    %
    %
    %Parameters:
    %    truncate: Print only the first and last 3 nonzeros when there are more than 1000
    %
    %See also: print_dense
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2p3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3104
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L696-L698
    %
    %
      [varargout{1:nargout}] = casadiMEX(477, self, varargin{:});
    end
    function varargout = clear(self,varargin)
    %CLEAR Reset to an empty 0-by-0 matrix, in place.
    %
    %  CLEAR(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3136
    %
    %
      [varargout{1:nargout}] = casadiMEX(478, self, varargin{:});
    end
    function varargout = resize(self,varargin)
    %RESIZE Change the shape in place, keeping nonzeros that remain inside the new
    %
    %  RESIZE(self, int nrow, int ncol)
    %
    %bounds.
    %
    %Growing appends structural zeros; shrinking drops the entries outside the
    %new shape.
    %
    %::
    %
    %  >> A = DM([1 2; 3 4]);
    %  >> A.resize(3, 3);
    %  >> A
    %  [[1, 2, 00],
    %   [3, 4, 00],
    %   [00, 00, 00]]
    %  >> A.resize(1, 1);
    %  >> A
    %  1
    %  
    %
    %See also: enlarge, reshape
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2p4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3189
    %
    %
      [varargout{1:nargout}] = casadiMEX(479, self, varargin{:});
    end
    function varargout = reserve(self,varargin)
    %RESERVE 
    %
    %  RESERVE(self, int nnz)
    %  RESERVE(self, int nnz, int ncol)
    %
    %
    %.......
    %
    %::
    %
    %  RESERVE(self, int nnz)
    %
    %
    %
    %Reserve storage for the given number of nonzeros (performance hint, no
    %visible effect)
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3192
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  RESERVE(self, int nnz, int ncol)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(480, self, varargin{:});
    end
    function varargout = erase(self,varargin)
    %ERASE Erase the elements at the given linear indices, leaving structural zeros.
    %
    %  ERASE(self, [int] rr, bool ind1)
    %  ERASE(self, [int] rr, [int] cc, bool ind1)
    %
    %
    %Column-major linear indices, as in get. The shape is unchanged.
    %
    %::
    %
    %  >> A = DM([1 2 3; 4 5 6]);
    %  >> A.erase([1 6], true);
    %  >> A
    %  [[00, 2, 3],
    %   [4, 5, 00]]
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19g
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3286
    %
    %
    %.......
    %
    %::
    %
    %  ERASE(self, [int] rr, bool ind1)
    %
    %
    %
    %Erase the elements at the given linear indices, leaving structural zeros.
    %
    %Column-major linear indices, as in get. The shape is unchanged.
    %
    %::
    %
    %  >> A = DM([1 2 3; 4 5 6]);
    %  >> A.erase([1 6], true);
    %  >> A
    %  [[00, 2, 3],
    %   [4, 5, 00]]
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19g
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3286
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  ERASE(self, [int] rr, [int] cc, bool ind1)
    %
    %
    %
    %Erase the block at the given rows and columns, leaving structural zeros.
    %
    %The shape is unchanged; the entries of the submatrix rr x cc are removed
    %from the sparsity pattern. Negative indices count from the end; out-of-range
    %indices raise an error.
    %
    %
    %
    %Parameters:
    %    rr: Row indices
    %    cc: Column indices
    %    ind1: True for one-based indices
    %
    %::
    %
    %  >> A = DM([1 2 3; 4 5 6]);
    %  >> A.erase(1, 2, true);
    %  >> A
    %  [[1, 00, 3],
    %   [4, 5, 6]]
    %  >> fprintf('%s %d\\n', A.dim(), A.nnz())
    %  2x3 5
    %  
    %
    %See also: remove, sparsify
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19f
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3246
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(481, self, varargin{:});
    end
    function varargout = remove(self,varargin)
    %REMOVE Delete rows and columns, shrinking the matrix in place.
    %
    %  REMOVE(self, [int] rr, [int] cc)
    %
    %
    %Both lists may be empty; duplicates are ignored, out-of-range indices raise
    %an error.
    %
    %::
    %
    %  >> A = DM([1 2 3; 4 5 6]);
    %  >> A.remove(0, 1);
    %  >> A
    %  [[4, 6]]
    %  
    %
    %See also: erase
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19h
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3322
    %
    %
      [varargout{1:nargout}] = casadiMEX(482, self, varargin{:});
    end
    function varargout = enlarge(self,varargin)
    %ENLARGE Enlarge the matrix in place, moving the existing rows and columns to new
    %
    %  ENLARGE(self, int nrow, int ncol, [int] rr, [int] cc, bool ind1)
    %
    %positions.
    %
    %The new shape is nrow-by-ncol. ``rr`` lists, for every existing row, its
    %index in the enlarged matrix; ``cc`` does the same for the columns. Both
    %must have exactly size1() and size2() entries. All other rows and columns
    %are structurally zero.
    %
    %
    %
    %Parameters:
    %    nrow: New number of rows
    %    ncol: New number of columns
    %    rr: New position of each existing row, length size1()
    %    cc: New position of each existing column, length size2()
    %    ind1: True for one-based indices
    %
    %::
    %
    %  >> A = DM([1 2; 3 4]);
    %  >> A.enlarge(3, 4, [1 3], [1 2], true);
    %  >> A
    %  [[1, 2, 00, 00],
    %   [00, 00, 00, 00],
    %   [3, 4, 00, 00]]
    %  >> try, A.enlarge(4, 4, [1 2], [1 2], true); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: resize, Sparsity::enlarge
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19i
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3381
    %
    %
      [varargout{1:nargout}] = casadiMEX(483, self, varargin{:});
    end
    function varargout = sparsity(self,varargin)
    %SPARSITY Get the sparsity pattern (Python: sparsity())
    %
    %  Sparsity = SPARSITY(self)
    %
    %
    %Returns a copy of the Sparsity object; patterns are reference counted, so
    %this is cheap.
    %
    %::
    %
    %  >> DM(Sparsity.diag(2)).sparsity()
    %  2x2,2nz
    %  
    %
    %See also: nonzeros
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19j
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3433
    %
    %
      [varargout{1:nargout}] = casadiMEX(484, self, varargin{:});
    end
    function varargout = get_output(self,varargin)
    %GET_OUTPUT Get an output.
    %
    %  DM = GET_OUTPUT(self, int oind)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_28i
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3438
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L167-L169
    %
    %
      [varargout{1:nargout}] = casadiMEX(485, self, varargin{:});
    end
    function varargout = element_hash(self,varargin)
    %ELEMENT_HASH Hash of the node of a 1-by-1 SX expression.
    %
    %  int = ELEMENT_HASH(self)
    %
    %
    %Equal expressions (same node) have the same hash. Only defined for a scalar
    %SX; a vector or a DM raises an error.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> h = x.element_hash();
    %  >> fprintf('%d %d\\n', h == x.element_hash(), h == y.element_hash())
    %  1 0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19n
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3686
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L128-L130
    %
    %
      [varargout{1:nargout}] = casadiMEX(490, self, varargin{:});
    end
    function varargout = is_regular(self,varargin)
    %IS_REGULAR Check that no entry is nan, inf or -inf.
    %
    %  bool = IS_REGULAR(self)
    %
    %
    %Structural zeros are ignored. For SX, every entry must be a constant: the
    %check raises an error when it reaches a symbolic entry (an infinite constant
    %found before it still gives false).
    %
    %::
    %
    %  >> fprintf('%d %d\\n', DM([1; 2]).is_regular(), DM([1; inf]).is_regular())
    %  1 0
    %  >> fprintf('%d %d\\n', DM.nan(2, 2).is_regular(), DM(2, 2).is_regular())
    %  0 1
    %  >> SX([1; 2]).is_regular()
    %  1
    %  >> try, SX.sym('x').is_regular(); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: nan, inf
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2p5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3735
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L102-L115
    %
    %
      [varargout{1:nargout}] = casadiMEX(491, self, varargin{:});
    end
    function varargout = is_smooth(self,varargin)
    %IS_SMOOTH Check whether an SX expression contains only smooth operations.
    %
    %  bool = IS_SMOOTH(self)
    %
    %
    %False when any node is a non-smooth operation such as floor, ceil, sign, a
    %comparison or if_else. Operations such as fabs, fmin and fmax count as
    %smooth. Always true for DM.
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> fprintf('%d %d %d\\n', sin(x).is_smooth(), abs(x).is_smooth(), floor(x).is_smooth())
    %  1 1 0
    %  >> c = x > 0; b = if_else(c, x, 0);
    %  >> fprintf('%d %d %d\\n', b.is_smooth(), c.is_smooth(), DM(1).is_smooth())
    %  0 0 1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19o
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3774
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L118-L125
    %
    %
      [varargout{1:nargout}] = casadiMEX(492, self, varargin{:});
    end
    function varargout = is_leaf(self,varargin)
    %IS_LEAF Check if SX is a leaf of the SX graph.
    %
    %  bool = IS_LEAF(self)
    %
    %
    %Only defined if symbolic scalar.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19p
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3781
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L133-L135
    %
    %
      [varargout{1:nargout}] = casadiMEX(493, self, varargin{:});
    end
    function varargout = is_commutative(self,varargin)
    %IS_COMMUTATIVE Check whether a binary SX is commutative.
    %
    %  bool = IS_COMMUTATIVE(self)
    %
    %
    %Only defined if symbolic scalar.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19q
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3788
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L138-L140
    %
    %
      [varargout{1:nargout}] = casadiMEX(494, self, varargin{:});
    end
    function varargout = is_symbolic(self,varargin)
    %IS_SYMBOLIC Check if symbolic (Dense)
    %
    %  bool = IS_SYMBOLIC(self)
    %
    %
    %Check if an expression is a pure symbol. Pure means that no operations
    %should happen on the symbol (not even vec, transpose, index, concatenation,
    %...) By consequence, a slice of a vector-shaped MX symbol is not a symbol.
    %However, the SX type is really a container format with scalar entries.
    %Therefore, a slice of a vector-shaped SX symbol is still a symbol.
    %
    %Sparse matrices invariable return false
    %
    %\\seealso is_valid_input
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19r
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3804
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L182-L188
    %
    %
      [varargout{1:nargout}] = casadiMEX(495, self, varargin{:});
    end
    function varargout = is_valid_input(self,varargin)
    %IS_VALID_INPUT Check if matrix can be used to define function inputs.
    %
    %  bool = IS_VALID_INPUT(self)
    %
    %
    %is_valid_input is more forgiving than is_symbolic. Some compositions are
    %allowed: vec, vertcat.
    %
    %Sparse matrices can return true if all non-zero elements are symbolic
    %
    %\\seealso is_symbolic
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19s
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3817
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L143-L149
    %
    %
      [varargout{1:nargout}] = casadiMEX(496, self, varargin{:});
    end
    function varargout = has_duplicates(self,varargin)
    %HAS_DUPLICATES 
    %
    %  bool = HAS_DUPLICATES(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(497, self, varargin{:});
    end
    function varargout = reset_input(self,varargin)
    %RESET_INPUT 
    %
    %  RESET_INPUT(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(498, self, varargin{:});
    end
    function varargout = is_constant(self,varargin)
    %IS_CONSTANT Check if every entry is a numerical constant (no symbols)
    %
    %  bool = IS_CONSTANT(self)
    %
    %
    %Always true for DM. For SX, true when no entry depends on a symbol; the
    %simplifications make x*0 and x-x constant. A false negative is possible for
    %expressions that are constant only in value, e.g. x - x after other
    %operations.
    %
    %::
    %
    %  >> x = SX.sym('x'); z = x * 0;
    %  >> fprintf('%d %d %d\\n', SX([1; 2]).is_constant(), x.is_constant(), z.is_constant())
    %  1 0 1
    %  >> fprintf('%d %d\\n', vertcat(x, 1).is_constant(), SX.sym('e', 2, 0).is_constant())
    %  0 1
    %  
    %
    %See also: is_symbolic, evalf
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19v
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3914
    %
    %
      [varargout{1:nargout}] = casadiMEX(499, self, varargin{:});
    end
    function varargout = is_call(self,varargin)
    %IS_CALL Check if function call.
    %
    %  bool = IS_CALL(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_28j
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3919
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L152-L154
    %
    %
      [varargout{1:nargout}] = casadiMEX(500, self, varargin{:});
    end
    function varargout = is_output(self,varargin)
    %IS_OUTPUT Check if evaluation output.
    %
    %  bool = IS_OUTPUT(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_28k
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3924
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L157-L159
    %
    %
      [varargout{1:nargout}] = casadiMEX(501, self, varargin{:});
    end
    function varargout = has_output(self,varargin)
    %HAS_OUTPUT Check if a multiple output node.
    %
    %  bool = HAS_OUTPUT(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_28l
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3929
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L162-L164
    %
    %
      [varargout{1:nargout}] = casadiMEX(502, self, varargin{:});
    end
    function varargout = which_output(self,varargin)
    %WHICH_OUTPUT Get the index of evaluation output - only valid when is_output() is true.
    %
    %  int = WHICH_OUTPUT(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_28m
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3934
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L177-L179
    %
    %
      [varargout{1:nargout}] = casadiMEX(503, self, varargin{:});
    end
    function varargout = which_function(self,varargin)
    %WHICH_FUNCTION Get function - only valid when is_call() is true.
    %
    %  Function = WHICH_FUNCTION(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_28n
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3939
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L172-L174
    %
    %
      [varargout{1:nargout}] = casadiMEX(504, self, varargin{:});
    end
    function varargout = is_integer(self,varargin)
    %IS_INTEGER Check if the matrix is integer-valued.
    %
    %  bool = IS_INTEGER(self)
    %
    %
    %(note that false negative answers are possible)
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19w
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3946
    %
    %
      [varargout{1:nargout}] = casadiMEX(505, self, varargin{:});
    end
    function varargout = is_zero(self,varargin)
    %IS_ZERO check if the matrix is 0 (note that false negative answers are possible)
    %
    %  bool = IS_ZERO(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19x
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3951
    %
    %
      [varargout{1:nargout}] = casadiMEX(506, self, varargin{:});
    end
    function varargout = is_one(self,varargin)
    %IS_ONE check if the matrix is 1 (note that false negative answers are possible)
    %
    %  bool = IS_ONE(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19y
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3956
    %
    %
      [varargout{1:nargout}] = casadiMEX(507, self, varargin{:});
    end
    function varargout = is_minus_one(self,varargin)
    %IS_MINUS_ONE check if the matrix is -1 (note that false negative answers are possible)
    %
    %  bool = IS_MINUS_ONE(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19z
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3961
    %
    %
      [varargout{1:nargout}] = casadiMEX(508, self, varargin{:});
    end
    function varargout = is_half(self,varargin)
    %IS_HALF check if the matrix is 0.5 (note that false negative answers are possible)
    %
    %  bool = IS_HALF(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2en
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3966
    %
    %
      [varargout{1:nargout}] = casadiMEX(509, self, varargin{:});
    end
    function varargout = is_value(self,varargin)
    %IS_VALUE check if the matrix is value
    %
    %  bool = IS_VALUE(self, double val)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2eo
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3971
    %
    %
      [varargout{1:nargout}] = casadiMEX(510, self, varargin{:});
    end
    function varargout = is_inf(self,varargin)
    %IS_INF check if the matrix is inf (note that false negative answers are possible)
    %
    %  bool = IS_INF(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2e9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3976
    %
    %
      [varargout{1:nargout}] = casadiMEX(511, self, varargin{:});
    end
    function varargout = is_minus_inf(self,varargin)
    %IS_MINUS_INF check if the matrix is -inf (note that false negative answers are possible)
    %
    %  bool = IS_MINUS_INF(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ea
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3981
    %
    %
      [varargout{1:nargout}] = casadiMEX(512, self, varargin{:});
    end
    function varargout = is_nonnegative(self,varargin)
    %IS_NONNEGATIVE check if the matrix is not negative
    %
    %  bool = IS_NONNEGATIVE(self)
    %
    %
    %(note that false negative answers are possible)
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2eb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3988
    %
    %
      [varargout{1:nargout}] = casadiMEX(513, self, varargin{:});
    end
    function varargout = is_eye(self,varargin)
    %IS_EYE check if the matrix is an identity matrix (note that false negative answers
    %
    %  bool = IS_EYE(self)
    %
    %
    %are possible)
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1a0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3995
    %
    %
      [varargout{1:nargout}] = casadiMEX(514, self, varargin{:});
    end
    function varargout = op(self,varargin)
    %OP Get operation type.
    %
    %  int = OP(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3998
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L191-L193
    %
    %
      [varargout{1:nargout}] = casadiMEX(515, self, varargin{:});
    end
    function varargout = is_op(self,varargin)
    %IS_OP Is it a certain operation.
    %
    %  bool = IS_OP(self, int op)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4001
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L196-L198
    %
    %
      [varargout{1:nargout}] = casadiMEX(516, self, varargin{:});
    end
    function varargout = has_zeros(self,varargin)
    %HAS_ZEROS Check if any structural nonzero is known to be numerically zero.
    %
    %  bool = HAS_ZEROS(self)
    %
    %
    %For SX only entries that are the constant 0 count. Use sparsify to remove
    %them.
    %
    %::
    %
    %  >> fprintf('%d %d\\n', DM([1; 0]).has_zeros(), DM([1; 2]).has_zeros())
    %  1 0
    %  >> DM(2, 2).has_zeros()
    %  0
    %  >> x = SX.sym('x');
    %  >> fprintf('%d %d\\n', vertcat(x, 0).has_zeros(), vertcat(x, x * 0).has_zeros())
    %  1 1
    %  
    %
    %See also: sparsify, has_nz
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1a1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4042
    %
    %
      [varargout{1:nargout}] = casadiMEX(517, self, varargin{:});
    end
    function varargout = nonzeros(self,varargin)
    %NONZEROS Get all nonzeros.
    %
    %  [double] = NONZEROS(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1a4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4130
    %
    %
      [varargout{1:nargout}] = casadiMEX(518, self, varargin{:});
    end
    function varargout = elements(self,varargin)
    %ELEMENTS Get all elements as a flat list in column-major order (Python: elements())
    %
    %  [double] = ELEMENTS(self)
    %
    %
    %Like nonzeros, but structural zeros are included as 0, so the list has
    %numel() entries.
    %
    %::
    %
    %  >> DM(Sparsity.diag(2)).elements()
    %  1 0 0 1
    %  
    %
    %See also: nonzeros, densify
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1a3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4123
    %
    %
      [varargout{1:nargout}] = casadiMEX(519, self, varargin{:});
    end
    function varargout = to_double(self,varargin)
    %TO_DOUBLE 
    %
    %  double = TO_DOUBLE(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(520, self, varargin{:});
    end
    function varargout = to_int(self,varargin)
    %TO_INT 
    %
    %  int = TO_INT(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(521, self, varargin{:});
    end
    function varargout = name(self,varargin)
    %NAME Name of a 1-by-1 symbolic SX primitive.
    %
    %  char = NAME(self)
    %
    %
    %Raises an error for a non-scalar, for an expression that is not a pure
    %symbol, and for DM.
    %
    %::
    %
    %  >> v = SX.sym('v', 2); v2 = v(2);
    %  >> fprintf('%s %s\\n', SX.sym('x').name(), v2.name())
    %  x v_1
    %  
    %
    %See also: is_symbolic
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1a8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4231
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L220-L222
    %
    %
      [varargout{1:nargout}] = casadiMEX(522, self, varargin{:});
    end
    function varargout = dep(self,varargin)
    %DEP Get operand ch of a 1-by-1 SX expression.
    %
    %  DM = DEP(self, int ch)
    %
    %
    %Only defined for a scalar SX that is the result of an operation; a symbol, a
    %constant or a DM raises an error.
    %
    %
    %
    %Parameters:
    %    ch: Operand index, 0 or 1
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> e = x * y;
    %  >> e.dep(0), e.dep(1), e.n_dep()
    %  x
    %  y
    %  2
    %  
    %
    %See also: n_dep, op
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1a9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4272
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L225-L227
    %
    %
      [varargout{1:nargout}] = casadiMEX(523, self, varargin{:});
    end
    function varargout = n_dep(self,varargin)
    %N_DEP Number of operands of a 1-by-1 SX expression (0 for symbols and constants)
    %
    %  int = N_DEP(self)
    %
    %
    %
    %
    %See also: dep
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1aa
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4279
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L230-L232
    %
    %
      [varargout{1:nargout}] = casadiMEX(524, self, varargin{:});
    end
    function varargout = export_code(self,varargin)
    %EXPORT_CODE Export matrix in specific language.
    %
    %  std::ostream & = EXPORT_CODE(self, char lang, struct options)
    %
    %
    %lang: only 'matlab' supported for now
    %
    %::
    %
    %  options:
    %    inline: Indicates if you want everything on a single line (default: False)
    %    name: Name of exported variable (default: 'm')
    %    indent_level: Level of indentation (default: 0)
    %    spoof_zero: Replace numerical zero by a 1e-200 (default: false)
    %                might be needed for matlab sparse construct,
    %                which doesn't allow numerical zero
    %  
    %
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ac
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4435
    %
    %
      [varargout{1:nargout}] = casadiMEX(533, self, varargin{:});
    end
    function varargout = info(self,varargin)
    %INFO Dictionary with the sparsity pattern and the nonzeros (DM only)
    %
    %  struct = INFO(self)
    %
    %
    %::
    %
    %  >> s = DM([1; 2]).info();
    %  >> strjoin(sort(fieldnames(s))', ' ')
    %  data sparsity
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2p8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4465
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/im_instantiator.cpp#L39-L41
    %
    %
      [varargout{1:nargout}] = casadiMEX(534, self, varargin{:});
    end
    function varargout = serialize(self,varargin)
    %SERIALIZE Serialize an object.
    %
    %  char = SERIALIZE(self)
    %  SERIALIZE(self, casadi::SerializingStream & s)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ah
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4538
    %
    %
    %.......
    %
    %::
    %
    %  SERIALIZE(self)
    %
    %
    %
    %Serialize to a string.
    %
    %The string can be restored with deserialize of the same class (DM or SX).
    %For SX the whole expression graph is stored, symbols included.
    %
    %::
    %
    %  >> s = DM([1 2; 3 4]).serialize();
    %  >> DM.deserialize(s)
    %  [[1, 2],
    %   [3, 4]]
    %  >> x = SX.sym('x'); e = sin(x) + x;
    %  >> SX.deserialize(e.serialize())
    %  (sin(x)+x)
    %  
    %
    %See also: deserialize, StringSerializer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ae
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4519
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SERIALIZE(self, casadi::SerializingStream & s)
    %
    %
    %
    %Serialize an object.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ah
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4538
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(535, self, varargin{:});
    end
    function varargout = to_file(self,varargin)
    %TO_FILE Write a numerical matrix to a text file (DM only)
    %
    %  TO_FILE(self, char filename, char format)
    %
    %
    %Supported formats, selected by the file extension unless ``format`` is
    %given:
    %
    %- mtx: Matrix Market coordinate format (sparse, one-based row/col/value triplets)
    %- txt: one line per row, whitespace separated, aligned columns, full precision, structural zeros written as 00. Does not scale to large sparse matrices. Values are written with the C locale; nan and inf round-trip. An unknown extension or format raises an error. SX is not supported.
    %
    %
    %
    %
    %
    %Parameters:
    %    filename: Output path
    %    format: "mtx" or "txt"; empty means deduce from the extension
    %
    %::
    %
    %  >> fn = [tempname '.txt'];
    %  >> A = DM(Sparsity.diag(2)) * 2.5;
    %  >> A.to_file(fn);
    %  >> DM.from_file(fn)
    %  [[2.5, 00],
    %   [00, 2.5]]
    %  >> delete(fn);
    %  
    %
    %See also: from_file, Sparsity::to_file
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2p9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4597
    %
    %
      [varargout{1:nargout}] = casadiMEX(537, self, varargin{:});
    end
    function self = DM(varargin)
    %DM Create a matrix from another matrix with a different entry type.
    %
    %  new_obj = DM()
    %  new_obj = DM(Sparsity sp)
    %  new_obj = DM(double val)
    %  new_obj = DM(DM m)
    %  new_obj = DM(int nrow, int ncol)
    %  new_obj = DM(Sparsity sp, DM d)
    %
    %
    %The sparsity pattern is kept and every nonzero is converted. SX(DM) always
    %works. DM(SX) requires constant entries: a symbolic entry is converted to
    %nan without an error. Use evalf to get an error instead.
    %
    %::
    %
    %  >> SX(DM(Sparsity.diag(2))).dim()
    %  2x2
    %  >> DM(SX([1; 2]))
    %  [1, 2]
    %  >> DM(SX.sym('x'))
    %  nan
    %  
    %
    %See also: evalf
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18n
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L459
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L459-L462
    %
    %
    %.......
    %
    %::
    %
    %  DM()
    %
    %
    %
    %Empty 0-by-0 matrix.
    %
    %::
    %
    %  >> fprintf('%s %d\\n', DM().dim(), SX().is_empty())
    %  0x0 1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18f
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L174
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L586-L587
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DM(Sparsity sp)
    %
    %
    %
    %Create a matrix with the given sparsity pattern and all nonzeros equal to
    %one.
    %
    %Same as ones(sp).
    %
    %::
    %
    %  >> DM(Sparsity.diag(2))
    %  [[1, 00],
    %   [00, 1]]
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18k
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L283
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DM(double val)
    %
    %
    %
    %Dense 1-by-1 matrix holding a number; enables implicit conversion from a
    %numeric type.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L351
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DM(DM m)
    %
    %
    %
    %Copy constructor: the copy has its own sparsity pattern and nonzeros.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L177
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L590-L591
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DM(int nrow, int ncol)
    %
    %
    %
    %Create a matrix of the given shape with all structural zeros (no nonzeros)
    %
    %The result has nnz()==0. Use zeros(nrow, ncol) for a dense matrix of
    %numerical zeros. Structural zeros print as 00.
    %
    %
    %
    %Parameters:
    %    nrow: Number of rows, nonnegative
    %    ncol: Number of columns, nonnegative
    %
    %::
    %
    %  >> DM(2, 3)
    %  [[00, 00, 00],
    %   [00, 00, 00]]
    %  >> fprintf('%d %d\\n', DM(2, 3).nnz(), DM.zeros(2, 3).nnz())
    %  0 6
    %  >> SX(2, 0).dim()
    %  2x0
    %  
    %
    %See also: zeros, ones
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18g
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L233
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DM(Sparsity sp, DM d)
    %
    %
    %
    %Create a matrix with a given sparsity pattern and given nonzeros.
    %
    %
    %
    %Parameters:
    %    sp: Sparsity pattern of the result
    %    d: Either a scalar, which is used for every structural nonzero, or a dense vector (row or column) with exactly sp.nnz() entries, in column-major order of the pattern. Anything else raises an error.
    %
    %::
    %
    %  >> DM(Sparsity.diag(2), [5; 6])
    %  [[5, 00],
    %   [00, 6]]
    %  >> DM(Sparsity.diag(2), 5)
    %  [[5, 00],
    %   [00, 5]]
    %  >> SX(Sparsity.lower(2), SX.sym('v', 3))
    %  [[v_0, 00],
    %   [v_1, v_2]]
    %  >> try, DM(Sparsity.diag(3), [1; 2]); catch e, disp('error'); end
    %  error
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_18l
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L348
    %
    %
    %.............
    %
    %
      self@casadi.MatrixCommon(SwigRef.Null);
      self@casadi.GenericExpressionCommon(SwigRef.Null);
      self@casadi.GenDM(SwigRef.Null);
      self@casadi.PrintableCommon(SwigRef.Null);
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(539, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function varargout = assign(self,varargin)
    %ASSIGN 
    %
    %  ASSIGN(self, DM rhs)
    %
    %
      [varargout{1:nargout}] = casadiMEX(540, self, varargin{:});
    end
    function varargout = paren(self,varargin)
    %PAREN 
    %
    %  DM = PAREN(self, Sparsity sp)
    %  DM = PAREN(self, IM rr)
    %  DM = PAREN(self, char rr)
    %  DM = PAREN(self, IM rr, IM cc)
    %  DM = PAREN(self, IM rr, char cc)
    %  DM = PAREN(self, char rr, IM cc)
    %  DM = PAREN(self, char rr, char cc)
    %
    %
      [varargout{1:nargout}] = casadiMEX(541, self, varargin{:});
    end
    function varargout = paren_asgn(self,varargin)
    %PAREN_ASGN 
    %
    %  PAREN_ASGN(self, DM m, Sparsity sp)
    %  PAREN_ASGN(self, DM m, IM rr)
    %  PAREN_ASGN(self, DM m, char rr)
    %  PAREN_ASGN(self, DM m, IM rr, IM cc)
    %  PAREN_ASGN(self, DM m, IM rr, char cc)
    %  PAREN_ASGN(self, DM m, char rr, IM cc)
    %  PAREN_ASGN(self, DM m, char rr, char cc)
    %
    %
      [varargout{1:nargout}] = casadiMEX(542, self, varargin{:});
    end
    function varargout = brace(self,varargin)
    %BRACE 
    %
    %  DM = BRACE(self, IM rr)
    %  DM = BRACE(self, char rr)
    %
    %
      [varargout{1:nargout}] = casadiMEX(543, self, varargin{:});
    end
    function varargout = setbrace(self,varargin)
    %SETBRACE 
    %
    %  SETBRACE(self, DM m, IM rr)
    %  SETBRACE(self, DM m, char rr)
    %
    %
      [varargout{1:nargout}] = casadiMEX(544, self, varargin{:});
    end
    function varargout = end(self,varargin)
    %END 
    %
    %  int = END(self, int i, int n)
    %
    %
      [varargout{1:nargout}] = casadiMEX(545, self, varargin{:});
    end
    function varargout = numel(self,varargin)
    %NUMEL Get the number of elements, size1()*size2()
    %
    %  int = NUMEL(self)
    %  int = NUMEL(self, int k)
    %  int = NUMEL(self, [int] k)
    %  int = NUMEL(self, char rr)
    %
    %
    %Counts all entries, structural zeros included.
    %
    %::
    %
    %  >> fprintf('%d %d %d\\n', DM.eye(3).numel(), MX.sym('x', 2, 0).numel(), SX.sym('x').numel())
    %  9 0 1
    %  
    %
    %See also: nnz, size
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ar
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L247
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5249-L5251
    %
    %
    %.......
    %
    %::
    %
    %  NUMEL(self)
    %
    %
    %
    %Get the number of elements, size1()*size2()
    %
    %Counts all entries, structural zeros included.
    %
    %::
    %
    %  >> fprintf('%d %d %d\\n', DM.eye(3).numel(), MX.sym('x', 2, 0).numel(), SX.sym('x').numel())
    %  9 0 1
    %  
    %
    %See also: nnz, size
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ar
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L247
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5249-L5251
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  NUMEL(self, int k)
    %  NUMEL(self, [int] k)
    %  NUMEL(self, char rr)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(546, self, varargin{:});
    end
    function varargout = ctranspose(self,varargin)
    %CTRANSPOSE 
    %
    %  DM = CTRANSPOSE(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(547, self, varargin{:});
    end
    function varargout = full(self,varargin)
    %FULL 
    %
    %  mxArray * = FULL(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(548, self, varargin{:});
    end
    function varargout = sparse(self,varargin)
    %SPARSE 
    %
    %  mxArray * = SPARSE(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(549, self, varargin{:});
    end

     function s = saveobj(obj)
        try
            s.serialization = obj.serialize();
        catch exception
            warning(['Serializing of CasADi DM failed:' getReport(exception) ]);
            s = struct;
        end
     end
      function delete(self)
        if self.swigPtr
          casadiMEX(550, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
    function varargout = binary(varargin)
    %BINARY 
    %
    %  DM = BINARY(int op, DM x, DM y)
    %
    %
     [varargout{1:nargout}] = casadiMEX(458, varargin{:});
    end
    function varargout = unary(varargin)
    %UNARY 
    %
    %  DM = UNARY(int op, DM x)
    %
    %
     [varargout{1:nargout}] = casadiMEX(459, varargin{:});
    end
    function varargout = scalar_matrix(varargin)
    %SCALAR_MATRIX 
    %
    %  DM = SCALAR_MATRIX(int op, DM x, DM y)
    %
    %
     [varargout{1:nargout}] = casadiMEX(460, varargin{:});
    end
    function varargout = matrix_scalar(varargin)
    %MATRIX_SCALAR 
    %
    %  DM = MATRIX_SCALAR(int op, DM x, DM y)
    %
    %
     [varargout{1:nargout}] = casadiMEX(461, varargin{:});
    end
    function varargout = matrix_matrix(varargin)
    %MATRIX_MATRIX 
    %
    %  DM = MATRIX_MATRIX(int op, DM x, DM y)
    %
    %
     [varargout{1:nargout}] = casadiMEX(462, varargin{:});
    end
    function varargout = call(varargin)
    %CALL 
    %
    %  [double] = CALL(Function f, [double] x)
    %  {DM} = CALL(Function f, {DM} x)
    %
    %
     [varargout{1:nargout}] = casadiMEX(463, varargin{:});
    end
    function varargout = set_max_depth(varargin)
    %SET_MAX_DEPTH Set the depth to which SX subexpressions are compared during simplification.
    %
    %  SET_MAX_DEPTH(int eq_depth)
    %
    %
    %The on-the-fly simplifications (x - x -> 0, x/x -> 1, x == x -> 1, ...)
    %recognise two operands as equal when they are the same node, or, up to this
    %depth, when they are the same operation applied to equal operands. Depth 1
    %(the default) recognises (x+y) - (x+y); depth 2 also sin(x+y) - sin(x+y).
    %Depth 0 compares nodes only. Global setting, SX only; calling without an
    %argument restores the default.
    %
    %
    %
    %Parameters:
    %    eq_depth: Comparison depth, default 1
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> sin(x + y) - sin(x + y)
    %  (sin((x+y))-sin((x+y)))
    %  >> SX.set_max_depth(2);
    %  >> sin(x + y) - sin(x + y)
    %  0
    %  >> SX.set_max_depth();
    %  >> SX.get_max_depth()
    %  1
    %  
    %
    %See also: get_max_depth, is_equal
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19b
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2834
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L44-L46
    %
    %
     [varargout{1:nargout}] = casadiMEX(466, varargin{:});
    end
    function varargout = get_max_depth(varargin)
    %GET_MAX_DEPTH Get the depth to which SX subexpressions are compared during simplification.
    %
    %  int = GET_MAX_DEPTH()
    %
    %
    %
    %
    %See also: set_max_depth
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19c
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2841
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L49-L51
    %
    %
     [varargout{1:nargout}] = casadiMEX(467, varargin{:});
    end
    function varargout = get_input(varargin)
    %GET_INPUT Get the symbolic input expressions of an SX Function.
    %
    %  {DM} = GET_INPUT(Function f)
    %
    %
    %Same as Function::sx_in. Only defined for SX.
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> v = SX.get_input(Function('f', {x}, {x + 1}));
    %  >> numel(v), v{1}
    %  1
    %  x
    %  
    %
    %See also: Function::sx_in, get_free
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19d
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2877
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L1640-L1642
    %
    %
     [varargout{1:nargout}] = casadiMEX(468, varargin{:});
    end
    function varargout = get_free(varargin)
    %GET_FREE Get the free symbols of an SX Function.
    %
    %  {DM} = GET_FREE(Function f)
    %
    %
    %Same as Function::free_sx. Only defined for SX.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> v = SX.get_free(Function('f', {x}, {x + y}, struct('allow_free', true)));
    %  >> v{1}
    %  y
    %  
    %
    %See also: Function::free_sx, get_input
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19e
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2912
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sx_instantiator.cpp#L1644-L1646
    %
    %
     [varargout{1:nargout}] = casadiMEX(469, varargin{:});
    end
    function varargout = type_name(varargin)
    %TYPE_NAME Name of the class: "DM" or "SX".
    %
    %  char = TYPE_NAME()
    %
    %
    %::
    %
    %  >> fprintf('%s %s\\n', DM.type_name(), SX.type_name())
    %  DM SX
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ox
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L2938
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L616-L616
    %
    %
     [varargout{1:nargout}] = casadiMEX(470, varargin{:});
    end
    function varargout = triplet(varargin)
    %TRIPLET 
    %
    %  DM = TRIPLET([int] row, [int] col, DM d)
    %  DM = TRIPLET([int] row, [int] col, DM d, [int,int] rc)
    %  DM = TRIPLET([int] row, [int] col, DM d, int nrow, int ncol)
    %
    %
    %.......
    %
    %::
    %
    %  TRIPLET([int] row, [int] col, DM d)
    %
    %
    %
    %Construct a sparse matrix from triplet form (row indices, column indices,
    %values)
    %
    %Entry k of the result is at (row[k], col[k]) with value d[k]. The three
    %lists must have the same length; indices are zero-based and must be within
    %the matrix bounds. The nonzeros are reordered into column- major order. When
    %the same (row, col) pair appears more than once, only the first value is
    %kept; duplicates are not summed.
    %
    %
    %
    %Parameters:
    %    row: Row index of each entry
    %    col: Column index of each entry
    %    d: Dense vector of values, one per entry
    %    nrow: Number of rows of the result [default: largest row index plus one]
    %    ncol: Number of columns of the result [default: largest column index plus one]
    %
    %::
    %
    %  >> DM.triplet([0 1], [1 0], [5 6], 3, 3)
    %  [[00, 5, 00],
    %   [6, 00, 00],
    %   [00, 00, 00]]
    %  >> DM.triplet([0 1], [1 0], [5 6], [3 3]).nonzeros()
    %  6 5
    %  >> SX.triplet([0 1], [0 1], SX.sym('v', 2), 2, 2)
    %  [[v_0, 00],
    %   [00, v_1]]
    %  >> DM.triplet([], [], [], 2, 2).nnz()
    %  0
    %  >> try, DM.triplet([0 1], [1 0], 5, 3, 3); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: Sparsity::triplet
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23t
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3514
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  TRIPLET([int] row, [int] col, DM d, [int,int] rc)
    %  TRIPLET([int] row, [int] col, DM d, int nrow, int ncol)
    %
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(486, varargin{:});
    end
    function varargout = inf(varargin)
    %INF 
    %
    %  DM = INF(int nrow, int ncol)
    %  DM = INF([int,int] rc)
    %  DM = INF(Sparsity sp)
    %
    %
    %.......
    %
    %::
    %
    %  INF(int nrow, int ncol)
    %  INF([int,int] rc)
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
    %  INF(Sparsity sp)
    %
    %
    %
    %Create a matrix with every nonzero equal to +inf.
    %
    %Takes a shape (dense result, default 1-by-1) or a sparsity pattern.
    %
    %::
    %
    %  >> DM.inf(), DM.inf(2, 1).is_inf()
    %  inf
    %  1
    %  >> DM.inf(Sparsity.diag(2))
    %  [[inf, 00],
    %   [00, inf]]
    %  
    %
    %See also: nan, is_inf
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19k
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3567
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(487, varargin{:});
    end
    function varargout = nan(varargin)
    %NAN 
    %
    %  DM = NAN(int nrow, int ncol)
    %  DM = NAN([int,int] rc)
    %  DM = NAN(Sparsity sp)
    %
    %
    %.......
    %
    %::
    %
    %  NAN(int nrow, int ncol)
    %  NAN([int,int] rc)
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
    %  NAN(Sparsity sp)
    %
    %
    %
    %Create a matrix with every nonzero equal to nan.
    %
    %Takes a shape (dense result, default 1-by-1) or a sparsity pattern. Useful
    %as a placeholder that is easy to detect with is_regular.
    %
    %::
    %
    %  >> DM.nan(), DM.nan([2 1]).dim()
    %  nan
    %  2x1
    %  >> DM.nan(2, 2).is_regular()
    %  0
    %  
    %
    %See also: inf, is_regular
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19l
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3609
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(488, varargin{:});
    end
    function varargout = eye(varargin)
    %EYE Create an n-by-n identity matrix.
    %
    %  DM = EYE(int n)
    %
    %
    %The result is sparse: only the n diagonal entries are structural nonzeros.
    %
    %::
    %
    %  >> DM.eye(2)
    %  [[1, 00],
    %   [00, 1]]
    %  >> fprintf('%d %s\\n', DM.eye(3).nnz(), DM.eye(0).dim())
    %  3 0x0
    %  
    %
    %See also: is_eye, Sparsity::diag
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_19m
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L3653
    %
    %
     [varargout{1:nargout}] = casadiMEX(489, varargin{:});
    end
    function varargout = set_precision(varargin)
    %SET_PRECISION Set the precision, field width and scientific flag used when printing
    %
    %  SET_PRECISION(int precision)
    %
    %nonzeros.
    %
    %Global settings per class (DM and SX each keep their own), applied by str(),
    %print() and the print_* methods. Defaults: precision 6, width 0, scientific
    %false.
    %
    %::
    %
    %  >> DM.set_precision(3);
    %  >> DM(1/3)
    %  0.333
    %  >> DM.set_precision(6);
    %  >> DM(1/3)
    %  0.333333
    %  
    %
    %See also: get_precision
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2p6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4323
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L40-L40
    %
    %
     [varargout{1:nargout}] = casadiMEX(525, varargin{:});
    end
    function varargout = set_width(varargin)
    %SET_WIDTH 
    %
    %  SET_WIDTH(int width)
    %
    %
     [varargout{1:nargout}] = casadiMEX(526, varargin{:});
    end
    function varargout = set_scientific(varargin)
    %SET_SCIENTIFIC 
    %
    %  SET_SCIENTIFIC(bool scientific)
    %
    %
     [varargout{1:nargout}] = casadiMEX(527, varargin{:});
    end
    function varargout = get_precision(varargin)
    %GET_PRECISION Get the precision, field width and scientific flag used when printing
    %
    %  int = GET_PRECISION()
    %
    %nonzeros.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4330
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L49-L49
    %
    %
     [varargout{1:nargout}] = casadiMEX(528, varargin{:});
    end
    function varargout = get_width(varargin)
    %GET_WIDTH 
    %
    %  int = GET_WIDTH()
    %
    %
     [varargout{1:nargout}] = casadiMEX(529, varargin{:});
    end
    function varargout = get_scientific(varargin)
    %GET_SCIENTIFIC 
    %
    %  bool = GET_SCIENTIFIC()
    %
    %
     [varargout{1:nargout}] = casadiMEX(530, varargin{:});
    end
    function varargout = rng(varargin)
    %RNG Seed the random number generator used by rand.
    %
    %  RNG(int seed)
    %
    %
    %The generator is global to the class and is seeded from the clock at
    %startup; seeding it makes subsequent rand calls reproducible.
    %
    %::
    %
    %  >> DM.rng(1); a = DM.rand(2, 2);
    %  >> DM.rng(1); b = DM.rand(2, 2);
    %  >> norm_inf(a - b)
    %  0
    %  
    %
    %See also: rand
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2p7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4370
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_impl.hpp#L70-L72
    %
    %
     [varargout{1:nargout}] = casadiMEX(531, varargin{:});
    end
    function varargout = rand(varargin)
    %RAND 
    %
    %  DM = RAND(int nrow, int ncol)
    %  DM = RAND([int,int] rc)
    %  DM = RAND(Sparsity sp)
    %
    %
    %.......
    %
    %::
    %
    %  RAND(int nrow, int ncol)
    %
    %
    %
    %Create a matrix with uniformly distributed random numbers in [0, 1)
    %
    %Takes a shape (dense result, default 1-by-1) or a sparsity pattern, in which
    %case only the structural nonzeros get a random value. Only available for DM.
    %
    %::
    %
    %  >> fprintf('%s %s\\n', DM.rand(2, 3).dim(), DM.rand().dim())
    %  2x3 1x1
    %  >> DM.rand(Sparsity.diag(3)).nnz()
    %  3
    %  >> try, SX.rand(2); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: rng
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ab
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4413
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  RAND([int,int] rc)
    %  RAND(Sparsity sp)
    %
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(532, varargin{:});
    end
    function varargout = deserialize(varargin)
    %DESERIALIZE 
    %
    %  DM = DESERIALIZE(std::istream & stream)
    %  DM = DESERIALIZE(casadi::DeserializingStream & s)
    %  DM = DESERIALIZE(char s)
    %
    %
    %.......
    %
    %::
    %
    %  DESERIALIZE(std::istream & stream)
    %
    %
    %
    %Build a matrix from a serialization stream.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1af
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4524
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DESERIALIZE(casadi::DeserializingStream & s)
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
    %  DESERIALIZE(char s)
    %
    %
    %
    %Build a matrix from a string produced by serialize.
    %
    %A string that is not a CasADi serialization raises an error.
    %
    %
    %
    %See also: serialize
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ag
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4533
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(536, varargin{:});
    end
    function varargout = from_file(varargin)
    %FROM_FILE Read a numerical matrix from a text file written by to_file (DM only)
    %
    %  DM = FROM_FILE(char filename, char format_hint)
    %
    %
    %Same formats as to_file. In txt format, lines starting with #, % or / and
    %empty lines are skipped, 00 marks a structural zero and a plain 0 a stored
    %zero; every row must have the same number of columns, otherwise an error is
    %raised. An empty file gives a 0-by-0 matrix. A missing file raises an error.
    %
    %
    %
    %Parameters:
    %    filename: Input path
    %    format_hint: "mtx" or "txt"; empty means deduce from the extension
    %
    %::
    %
    %  >> fn = [tempname '.txt'];
    %  >> fid = fopen(fn, 'w'); fprintf(fid, '# comment\\n1 00\\n0 2\\n'); fclose(fid);
    %  >> A = DM.from_file(fn);
    %  >> A
    %  [[1, 00],
    %   [0, 2]]
    %  >> A.nnz()
    %  3
    %  >> delete(fn);
    %  
    %
    %See also: to_file
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pa
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/matrix_decl.hpp#L4660
    %
    %
     [varargout{1:nargout}] = casadiMEX(538, varargin{:});
    end

     function obj = loadobj(s)
        try
          if isstruct(s)
             obj = casadi.DM.deserialize(s.serialization);
          else
             obj = s;
          end
        catch exception
            warning(['Serializing of CasADi DM failed:' getReport(exception) ]);
            s = struct;
        end
     end
    end
end
