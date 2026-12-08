classdef  Sparsity < casadi.SharedObject & casadi.SparsityInterfaceCommon & casadi.PrintableCommon & SwigRef
    %SPARSITY General sparsity class.
    %
    %
    %
    %The storage format is a compressed column storage (CCS) format. In this
    %format, the structural non-zero elements are stored in column-major order,
    %starting from the upper left corner of the matrix and ending in the lower
    %right corner.
    %
    %In addition to the dimension (size1(), size2()), (i.e. the number of rows
    %and the number of columns respectively), there are also two vectors of
    %integers:
    %
    %
    %
    %1. "colind" [length size2() +1], which contains the index to the first non-zero element on or after the corresponding column. All the non-zero elements of a particular column i are thus the elements with index el that fulfills: colind[i] <= el < colind[i+1].
    %2. "row" [same length as the number of non-zero elements, nnz()] The rows for each of the structural non-zeros.
    %
    %
    %
    %Note that with this format, it is cheap to loop over all the non-zero
    %elements of a particular column, at constant time per element, but expensive
    %to jump to access a location (i, j).
    %
    %If the matrix is dense, i.e. length(row) == size1()*size2(), the format
    %reduces to standard dense column major format, which allows access to an
    %arbitrary element in constant time.
    %
    %Since the object is reference counted (it inherits from SharedObject),
    %several matrices are allowed to share the same sparsity pattern.
    %
    %The implementations of methods marked as such in this class has been taken
    %from the CSparse package and modified to fit CasADi data structures and
    %separation of sparsity pattern calculation and numerical evaluation. These
    %functions are Copyright(c) Timothy A. Davis, 2006-2009 and licensed as a
    %derivative work under the GNU LGPL
    %
    %Every DM, SX and MX carries a pattern, obtained with sparsity(), and a
    %symbolic or numeric matrix can be created from one, e.g. SX.sym("x", sp)
    %or DM(sp, 1). Entries outside the pattern are structural zeros: they are
    %never stored and never computed with. The row indices within a column are
    %strictly increasing.
    %
    %Patterns are immutable and cached: constructing a pattern that already
    %exists returns a reference to the cached object, so equal patterns are cheap
    %to compare. The in-place methods (resize, enlarge, erase, append, add_nz,
    %...) rebind the object to a new pattern rather than modify the shared one.
    %Use is_equal or the == operator to compare patterns; object identity is not
    %meaningful in the target languages.
    %
    %A default-constructed Sparsity is a null object (is_null() is true): it
    %carries no pattern and most methods raise an error on it. It is used as "no
    %pattern" sentinel, e.g. as the result of a coloring that exceeds its
    %cutoff. Empty patterns are allowed: a 0-by-n or n-by-0 pattern has no
    %nonzeros, is dense, and is_empty() is true for it.
    %
    %::
    %
    %     >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %     >> DM(sp, 1)
    %     [[1, 00, 00, 1],
    %      [00, 00, 1, 00],
    %      [1, 00, 00, 00]]
    %     >> sp
    %     3x4,4nz
    %     >> fprintf('%d %d %d %d\\n', sp.size1(), sp.size2(), sp.nnz(), sp.numel())
    %     3 4 4 12
    %     >> sp.colind(), sp.row()
    %     0 2 2 3 4
    %     0 2 1 0
    %     >> sp == Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3])
    %     1
    %     >> SX.sym('x', sp)
    %     [[x_0, 00, 00, x_3],
    %      [00, 00, x_2, 00],
    %      [x_1, 00, 00, 00]]
    %     >> Sparsity.dense(0, 3), Sparsity().is_null()
    %     0x3
    %     1
    %
    %See also: Matrix
    %
    %
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_b9
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function varargout = permutation_vector(self,varargin)
    %PERMUTATION_VECTOR Recover the permutation vector p from the pattern of a permutation matrix.
    %
    %  [int] = PERMUTATION_VECTOR(self, bool invert)
    %
    %
    %Inverse of permutation(): Sparsity.permutation(p).permutation_vector()
    %returns p. Raises an error if is_permutation() is false.
    %
    %
    %
    %Parameters:
    %    invert: If true, return the inverse permutation instead
    %
    %::
    %
    %  >> Sparsity.permutation([2, 0, 1]).permutation_vector()
    %  2 0 1
    %  >> Sparsity.permutation([2, 0, 1]).permutation_vector(true)
    %  1 2 0
    %  >> try, Sparsity.dense(2, 2).permutation_vector(); catch e, disp('not a permutation'); end
    %  not a permutation
    %  
    %
    %See also: permutation, is_permutation
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_245
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1256
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1407-L1414
    %
    %
      [varargout{1:nargout}] = casadiMEX(92, self, varargin{:});
    end
    function varargout = get_diag(self,varargin)
    %GET_DIAG Pattern of the diagonal of a matrix, or of the diagonal matrix built from a
    %
    %  [Sparsity , [int] OUTPUT] = GET_DIAG(self)
    %
    %vector.
    %
    %If the pattern is not a vector, the result is the min(nrow, ncol)-by-1
    %pattern of the main diagonal: it has a nonzero for every diagonal entry (i,
    %i) present in the pattern. If the pattern is a row or column vector of
    %length n, the result is the n-by-n pattern with the vector entries on the
    %diagonal.
    %
    %
    %
    %Returns:
    %    The pattern and a mapping: mapping[k] is the nonzero index in the original pattern of nonzero k of the result
    %
    %::
    %
    %  >> [sp, mapping] = Sparsity.banded(3, 1).get_diag(); disp(sp), disp(mapping)
    %  3x1
    %  0 3 6
    %  >> [sp, mapping] = Sparsity.unit(3, 1).get_diag(); disp(DM(sp, 1)), disp(mapping)
    %  [[00, 00, 00],
    %   [00, 1, 00],
    %   [00, 00, 00]]
    %  0
    %  >> [sp, mapping] = Sparsity(2, 3).get_diag(); disp(sp), disp(isempty(mapping))
    %  2x1,0nz
    %  1
    %  
    %
    %See also: diag, nnz_diag
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nm
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1315
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L621-L623
    %
    %
      [varargout{1:nargout}] = casadiMEX(93, self, varargin{:});
    end
    function varargout = compress(self,varargin)
    %COMPRESS Compact single-vector representation of the pattern.
    %
    %  [int] = COMPRESS(self, bool canonical)
    %
    %
    %Returns [nrow, ncol, colind..., row...], the layout accepted by compressed()
    %and used for sparsity patterns in generated C code. With ``canonical``
    %false, a dense pattern is abbreviated to [nrow, ncol, 1] (an abbreviation
    %that compressed() given a vector does not accept).
    %
    %::
    %
    %  >> Sparsity.diag(2).compress()
    %  2 2 0 1 2 0 1
    %  >> Sparsity.dense(2, 2).compress()
    %  2 2 0 2 4 0 1 0 1
    %  >> Sparsity.dense(2, 2).compress(false)
    %  2 2 1
    %  >> Sparsity(0, 2).compress()
    %  0 2 0 0 0
    %  
    %
    %See also: compressed, get_ccs
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nn
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1366
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1335-L1342
    %
    %
      [varargout{1:nargout}] = casadiMEX(94, self, varargin{:});
    end
    function varargout = is_equal(self,varargin)
    %IS_EQUAL 
    %
    %  bool = IS_EQUAL(self, Sparsity y)
    %  bool = IS_EQUAL(self, int nrow, int ncol, [int] colind, [int] row)
    %
    %
    %.......
    %
    %::
    %
    %  IS_EQUAL(self, Sparsity y)
    %
    %
    %
    %Check whether two sparsity patterns are identical.
    %
    %True when the dimensions and the nonzero positions coincide. This is the
    %comparison behind the == operator. Shared (cached) patterns are detected in
    %constant time; otherwise colind and row are compared. The second overload
    %compares against a pattern given in compressed column storage vectors.
    %
    %::
    %
    %  >> a = Sparsity.diag(2);
    %  >> a.is_equal(Sparsity.diag(2)), a == Sparsity.diag(2)
    %  1
    %  1
    %  >> a ~= Sparsity.dense(2, 2)
    %  1
    %  >> a.is_equal(2, 2, [0, 1, 2], [0, 1])
    %  1
    %  >> Sparsity.dense(2, 2) == Sparsity.dense(2, 3)
    %  0
    %  >> Sparsity(2, 2) == Sparsity.dense(2, 2)
    %  0
    %  
    %
    %See also: is_subset, is_transpose, is_reshape, hash
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2no
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1431
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L446-L448
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  IS_EQUAL(self, int nrow, int ncol, [int] colind, [int] row)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(95, self, varargin{:});
    end
    function varargout = eq(self,varargin)
    %EQ 
    %
    %  bool = EQ(self, Sparsity y)
    %
    %
      [varargout{1:nargout}] = casadiMEX(96, self, varargin{:});
    end
    function varargout = ne(self,varargin)
    %NE 
    %
    %  bool = NE(self, Sparsity y)
    %
    %
      [varargout{1:nargout}] = casadiMEX(97, self, varargin{:});
    end
    function varargout = is_stacked(self,varargin)
    %IS_STACKED Check whether the pattern is ``n`` copies of ``y`` placed side by side.
    %
    %  bool = IS_STACKED(self, Sparsity y, int n)
    %
    %
    %True when this pattern equals horzcat(y, ..., y) with ``n`` repetitions,
    %i.e. the pattern of repmat(y, 1, n). The patterns are compared structurally,
    %so a dense pattern of the right shape does not count as a stack of a sparse
    %one.
    %
    %::
    %
    %  >> sp = [Sparsity.diag(2), Sparsity.diag(2), Sparsity.diag(2)];
    %  >> sp.is_stacked(Sparsity.diag(2), 3), sp.is_stacked(Sparsity.diag(2), 2)
    %  1
    %  0
    %  >> Sparsity.dense(2, 6).is_stacked(Sparsity.diag(2), 3)
    %  0
    %  
    %
    %See also: is_equal, horzcat
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2np
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1486
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L442-L444
    %
    %
      [varargout{1:nargout}] = casadiMEX(98, self, varargin{:});
    end
    function varargout = size1(self,varargin)
    %SIZE1 Number of rows.
    %
    %  int = SIZE1(self)
    %
    %
    %::
    %
    %  >> sp = Sparsity.diag(2, 3);
    %  >> fprintf('%d %d %d %d\\n', sp.size1(), sp.rows(), sp.size2(), sp.columns())
    %  2 2 3 3
    %  
    %
    %See also: size2, size, numel
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1540
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L124-L126
    %
    %
      [varargout{1:nargout}] = casadiMEX(99, self, varargin{:});
    end
    function varargout = rows(self,varargin)
    %ROWS Number of rows, Octave-style alias of size1.
    %
    %  int = ROWS(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1543
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1543-L1543
    %
    %
      [varargout{1:nargout}] = casadiMEX(100, self, varargin{:});
    end
    function varargout = size2(self,varargin)
    %SIZE2 Number of columns.
    %
    %  int = SIZE2(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1546
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L128-L130
    %
    %
      [varargout{1:nargout}] = casadiMEX(101, self, varargin{:});
    end
    function varargout = columns(self,varargin)
    %COLUMNS Number of columns, Octave-style alias of size2.
    %
    %  int = COLUMNS(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1549
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1549-L1549
    %
    %
      [varargout{1:nargout}] = casadiMEX(102, self, varargin{:});
    end
    function varargout = numel(self,varargin)
    %NUMEL Total number of entries, structural zeros included, i.e. size1()*size2()
    %
    %  int = NUMEL(self)
    %
    %
    %The product may overflow for very large shapes; nnz() never exceeds it.
    %
    %::
    %
    %  >> sp = Sparsity.diag(2, 3);
    %  >> fprintf('%d %d %d\\n', sp.numel(), sp.nnz(), Sparsity(0, 3).numel())
    %  6 2 0
    %  
    %
    %See also: nnz, size
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1582
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L132-L134
    %
    %
      [varargout{1:nargout}] = casadiMEX(103, self, varargin{:});
    end
    function varargout = density(self,varargin)
    %DENSITY Percentage of nonzeros: 100*nnz()/numel()
    %
    %  double = DENSITY(self)
    %
    %
    %Computed in floating point, so it does not overflow for large shapes. An
    %empty pattern (numel() == 0) is dense and gives 100.
    %
    %::
    %
    %  >> fprintf('%g %g\\n', Sparsity.diag(4).density(), Sparsity.dense(2, 2).density())
    %  25 100
    %  >> Sparsity(0, 3).density()
    %  100
    %  
    %
    %See also: nnz, numel, is_dense
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_br
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1619
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L136-L144
    %
    %
      [varargout{1:nargout}] = casadiMEX(104, self, varargin{:});
    end
    function varargout = is_empty(self,varargin)
    %IS_EMPTY Check whether the pattern has a zero dimension.
    %
    %  bool = IS_EMPTY(self, bool both)
    %
    %
    %
    %
    %Parameters:
    %    both: If false (default), true when the number of rows or the number of columns is zero; if true, only when both are zero
    %
    %A pattern without nonzeros but with positive dimensions is not empty.
    %
    %::
    %
    %  >> Sparsity(0, 3).is_empty(), Sparsity(0, 3).is_empty(true)
    %  1
    %  0
    %  >> Sparsity(0, 0).is_empty(true)
    %  1
    %  >> Sparsity(3, 3).is_empty(), Sparsity(3, 3).nnz()
    %  0
    %  0
    %  
    %
    %See also: numel, nnz
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bs
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1666
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L146-L148
    %
    %
      [varargout{1:nargout}] = casadiMEX(105, self, varargin{:});
    end
    function varargout = nnz(self,varargin)
    %NNZ Number of structural nonzeros.
    %
    %  int = NNZ(self)
    %
    %
    %Equals colind[size2()] and the length of the row vector. Zero for an empty
    %pattern and for a pattern created with Sparsity(nrow, ncol).
    %
    %
    %
    %See also: numel, density, nnz_upper, nnz_lower, nnz_diag
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bt
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1676
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L150-L152
    %
    %
      [varargout{1:nargout}] = casadiMEX(106, self, varargin{:});
    end
    function varargout = nnz_upper(self,varargin)
    %NNZ_UPPER Number of nonzeros in the upper triangular part, i.e. entries (i, j) with i
    %
    %  int = NNZ_UPPER(self, bool strictly)
    %
    %<= j.
    %
    %
    %
    %Parameters:
    %    strictly: If true, exclude the diagonal (count i < j only)
    %
    %Defined for any shape, not only square patterns.
    %
    %::
    %
    %  >> sp = Sparsity.dense(3, 3);
    %  >> [sp.nnz_upper(), sp.nnz_upper(true), sp.nnz_lower(), sp.nnz_lower(true)]
    %  6 3 6 3
    %  >> sp.nnz_diag()
    %  3
    %  >> sp = Sparsity.dense(2, 4);
    %  >> [sp.nnz_upper(), sp.nnz_lower(), sp.nnz_diag()]
    %  7 3 2
    %  >> [Sparsity.lower(3).nnz_upper(), Sparsity.lower(3).nnz_upper(true)]
    %  3 0
    %  
    %
    %See also: nnz_lower, nnz_diag, get_upper, is_triu
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bu
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1732
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L358-L360
    %
    %
      [varargout{1:nargout}] = casadiMEX(107, self, varargin{:});
    end
    function varargout = nnz_lower(self,varargin)
    %NNZ_LOWER Number of nonzeros in the lower triangular part, i.e. entries (i, j) with i
    %
    %  int = NNZ_LOWER(self, bool strictly)
    %
    %>= j.
    %
    %
    %
    %Parameters:
    %    strictly: If true, exclude the diagonal (count i > j only)
    %
    %
    %
    %See also: nnz_upper, nnz_diag, get_lower, is_tril
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1741
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L354-L356
    %
    %
      [varargout{1:nargout}] = casadiMEX(108, self, varargin{:});
    end
    function varargout = nnz_diag(self,varargin)
    %NNZ_DIAG Number of nonzeros on the main diagonal, i.e. entries (i, i)
    %
    %  int = NNZ_DIAG(self)
    %
    %
    %
    %
    %See also: nnz_upper, nnz_lower, get_diag
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1748
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L362-L364
    %
    %
      [varargout{1:nargout}] = casadiMEX(109, self, varargin{:});
    end
    function varargout = bw_upper(self,varargin)
    %BW_UPPER Upper half-bandwidth: the largest j - i over all nonzeros (i, j) with j > i.
    %
    %  int = BW_UPPER(self)
    %
    %
    %Zero for a diagonal, lower triangular or all-zero pattern.
    %
    %::
    %
    %  >> [Sparsity.banded(5, 2).bw_upper(), Sparsity.band(5, -2).bw_upper()]
    %  2 2
    %  >> [Sparsity.band(5, 2).bw_upper(), Sparsity.diag(3).bw_upper()]
    %  0 0
    %  >> [Sparsity(3, 3).bw_upper(), Sparsity.dense(2, 5).bw_upper()]
    %  0 4
    %  
    %
    %See also: bw_lower, banded
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bx
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1790
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1416-L1418
    %
    %
      [varargout{1:nargout}] = casadiMEX(110, self, varargin{:});
    end
    function varargout = bw_lower(self,varargin)
    %BW_LOWER Lower half-bandwidth: the largest i - j over all nonzeros (i, j) with i > j.
    %
    %  int = BW_LOWER(self)
    %
    %
    %Zero for a diagonal, upper triangular or all-zero pattern.
    %
    %::
    %
    %  >> [Sparsity.banded(5, 2).bw_lower(), Sparsity.band(5, 2).bw_lower()]
    %  2 2
    %  >> Sparsity.band(5, -2).bw_lower()
    %  0
    %  >> Sparsity.dense(5, 2).bw_lower()
    %  4
    %  
    %
    %See also: bw_upper, banded
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_by
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1832
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1420-L1422
    %
    %
      [varargout{1:nargout}] = casadiMEX(111, self, varargin{:});
    end
    function varargout = size(self,varargin)
    %SIZE Size along one dimension.
    %
    %  [int,int] = SIZE(self)
    %  int = SIZE(self, int axis)
    %
    %
    %
    %
    %Parameters:
    %    axis: 1 for the number of rows, 2 for the number of columns; any other value raises an error
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_c0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1875
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L158-L164
    %
    %
    %.......
    %
    %::
    %
    %  SIZE(self)
    %
    %
    %
    %Shape as a pair (number of rows, number of columns)
    %
    %::
    %
    %  >> sp = Sparsity.diag(2, 3);
    %  >> size(sp), sp.size(1), sp.size(2)
    %  2 3
    %  2
    %  3
    %  >> [m, n] = size(sp); fprintf('%d %d\\n', m, n)
    %  2 3
    %  
    %
    %See also: size1, size2, numel
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1867
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L154-L156
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SIZE(self, int axis)
    %
    %
    %
    %Size along one dimension.
    %
    %
    %
    %Parameters:
    %    axis: 1 for the number of rows, 2 for the number of columns; any other value raises an error
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_c0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1875
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L158-L164
    %
    %
    %.............
    %
    %
      out = casadiMEX(112, self, varargin{:});
      if nargout<=1
        varargout{1}=out;
      else
        nargoutchk(length(out),length(out))
        for i=1:nargout
          varargout{i} = out(i);
        end
      end
    end
    function varargout = info(self,varargin)
    %INFO The pattern as a dictionary with entries nrow, ncol, colind and row.
    %
    %  struct = INFO(self)
    %
    %
    %An empty dictionary for a null object.
    %
    %::
    %
    %  >> s = Sparsity.diag(2, 3).info(); disp(s)
    %  colind: [0 1 2 2]
    %  ncol: 3
    %  nrow: 2
    %  row: [0 1]
    %  >> isempty(fieldnames(Sparsity().info()))
    %  1
    %  
    %
    %See also: get_ccs, compress
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nr
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1919
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1977-L1980
    %
    %
      [varargout{1:nargout}] = casadiMEX(113, self, varargin{:});
    end
    function varargout = to_file(self,varargin)
    %TO_FILE Write the pattern to a file.
    %
    %  TO_FILE(self, char filename, char format_hint)
    %
    %
    %The only supported format is Matrix Market ("mtx", coordinate pattern
    %general), with one-based (row, col) pairs. The format is taken from the file
    %extension unless ``format_hint`` is given; an unknown format raises an
    %error. The file is overwritten.
    %
    %
    %
    %Parameters:
    %    filename: Path of the file to write
    %    format_hint: Format name, e.g. "mtx", when the extension does not tell
    %
    %::
    %
    %  >> f = [tempname '.mtx'];
    %  >> sp = Sparsity.triplet(3, 2, [0, 2, 1], [0, 0, 1]);
    %  >> sp.to_file(f);
    %  >> fileread(f)
    %  %%MatrixMarket matrix coordinate pattern general
    %  3 2 3
    %  1 1
    %  3 1
    %  2 2
    %  >> Sparsity.from_file(f) == sp
    %  1
    %  >> delete(f);
    %  >> try, sp.to_file('pattern.txt'); catch e, disp('unknown extension'); end
    %  unknown extension
    %  
    %
    %See also: from_file, DM::to_file
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ns
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1998
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L2002-L2019
    %
    %
      [varargout{1:nargout}] = casadiMEX(114, self, varargin{:});
    end
    function varargout = serialize(self,varargin)
    %SERIALIZE Serialize an object.
    %
    %  char = SERIALIZE(self)
    %  SERIALIZE(self, casadi::SerializingStream & s)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_c5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2077
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L2085-L2091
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
    %Serialize the pattern to a string.
    %
    %The string can be stored and turned back into an equal pattern with
    %deserialize(). A null object serializes and deserializes as a null object.
    %Pickling in Python uses this mechanism.
    %
    %::
    %
    %  >> s = Sparsity.diag(2, 3).serialize();
    %  >> class(s), Sparsity.deserialize(s) == Sparsity.diag(2, 3)
    %  char
    %  1
    %  >> Sparsity.deserialize(Sparsity().serialize()).is_null()
    %  1
    %  
    %
    %See also: deserialize, compress
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_c2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2060
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L2103-L2107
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
    %Extra doc: https://github.com/casadi/casadi/wiki/L_c5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2077
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L2085-L2091
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(116, self, varargin{:});
    end
    function varargout = colind(self,varargin)
    %COLIND Index of the first nonzero of column ``cc``.
    %
    %  [int] = COLIND(self)
    %  int = COLIND(self, int cc)
    %
    %
    %
    %
    %Parameters:
    %    cc: Column, in [0, size2()]; colind(size2()) equals nnz(). An index out of range raises an error.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> [sp.row(1), sp.colind(1), sp.colind(4)]
    %  2 2 4
    %  >> try, sp.row(4); catch e, disp('out of range'); end
    %  out of range
    %  
    %
    %See also: row, get_colind
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2212
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L182-L188
    %
    %
    %.......
    %
    %::
    %
    %  COLIND(self)
    %
    %
    %
    %Column offsets of the compressed column storage.
    %
    %Length size2()+1: entry j is the index of the first nonzero of column j and
    %the last entry equals nnz(). In the target languages this method is called
    %colind(), the same name as the single-column accessor.
    %
    %
    %
    %See also: get_row, get_ccs
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ca
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2167
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L366-L368
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  COLIND(self, int cc)
    %
    %
    %
    %Index of the first nonzero of column ``cc``.
    %
    %
    %
    %Parameters:
    %    cc: Column, in [0, size2()]; colind(size2()) equals nnz(). An index out of range raises an error.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> [sp.row(1), sp.colind(1), sp.colind(4)]
    %  2 2 4
    %  >> try, sp.row(4); catch e, disp('out of range'); end
    %  out of range
    %  
    %
    %See also: row, get_colind
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2212
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L182-L188
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(118, self, varargin{:});
    end
    function varargout = row(self,varargin)
    %ROW Row index of nonzero ``el``.
    %
    %  [int] = ROW(self)
    %  int = ROW(self, int el)
    %
    %
    %
    %
    %Parameters:
    %    el: Nonzero index, in [0, nnz()); out of range raises an error
    %
    %
    %
    %See also: colind, get_row
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2221
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L174-L180
    %
    %
    %.......
    %
    %::
    %
    %  ROW(self)
    %
    %
    %
    %Row index of every nonzero, in nonzero (column-major) order.
    %
    %Length nnz(). Together with get_colind() this is the compressed column
    %storage of the pattern; together with get_col() it is the triplet form. In
    %the target languages this method is called row(), the same name as the
    %single-element accessor.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> DM(sp, 1)
    %  [[1, 00, 00, 1],
    %   [00, 00, 1, 00],
    %   [1, 00, 00, 00]]
    %  >> sp.row(), sp.colind(), sp.get_col()
    %  0 2 1 0
    %  0 2 2 3 4
    %  0 0 2 3
    %  >> Sparsity.dense(2, 2).row(), Sparsity(2, 2).colind()
    %  0 1 0 1
    %  0 0 0
    %  >> Sparsity(0, 2).colind(), Sparsity(2, 0).colind()
    %  0 0 0
    %  0
    %  
    %
    %See also: get_colind, get_col, get_ccs, get_triplet
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_c9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2156
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L374-L376
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  ROW(self, int el)
    %
    %
    %
    %Row index of nonzero ``el``.
    %
    %
    %
    %Parameters:
    %    el: Nonzero index, in [0, nnz()); out of range raises an error
    %
    %
    %
    %See also: colind, get_row
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2221
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L174-L180
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(119, self, varargin{:});
    end
    function varargout = get_col(self,varargin)
    %GET_COL Column index of every nonzero, in nonzero (column-major) order.
    %
    %  [int] = GET_COL(self)
    %
    %
    %Length nnz(). Together with get_row() this gives the pattern in sparse
    %triplet format.
    %
    %
    %
    %See also: get_row, get_triplet
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cd
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2231
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L370-L372
    %
    %
      [varargout{1:nargout}] = casadiMEX(120, self, varargin{:});
    end
    function varargout = resize(self,varargin)
    %RESIZE Change the shape in place, keeping the nonzeros that still fit.
    %
    %  RESIZE(self, int nrow, int ncol)
    %
    %
    %Nonzeros with row >= ``nrow`` or column >= ``ncol`` are dropped; growing
    %adds structural zeros. Unlike reshape, the (row, col) position of the kept
    %nonzeros is unchanged. The object is rebound to the new pattern; other
    %references to the old pattern are unaffected.
    %
    %
    %
    %Parameters:
    %    nrow: New number of rows, nonnegative
    %    ncol: New number of columns, nonnegative
    %
    %::
    %
    %  >> sp = Sparsity.dense(3, 3); sp.resize(2, 2); disp(sp)
    %  2x2
    %  >> sp.resize(4, 4); disp(DM(sp, 1))
    %  [[1, 1, 00, 00],
    %   [1, 1, 00, 00],
    %   [00, 00, 00, 00],
    %   [00, 00, 00, 00]]
    %  >> sp.resize(0, 2); disp(sp)
    %  0x2
    %  
    %
    %See also: enlarge, reshape
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nu
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2289
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L190-L194
    %
    %
      [varargout{1:nargout}] = casadiMEX(121, self, varargin{:});
    end
    function varargout = add_nz(self,varargin)
    %ADD_NZ Nonzero index of entry (rr, cc), inserting the entry into the pattern if
    %
    %  int = ADD_NZ(self, int rr, int cc)
    %
    %needed.
    %
    %Returns the position of the entry among the nonzeros. If the entry is a
    %structural zero, the object is rebound to a pattern that includes it
    %(nonzero indices after it shift by one). Negative indices count from the
    %end. An index out of bounds raises an error.
    %
    %::
    %
    %  >> sp = Sparsity(3, 3);
    %  >> [sp.add_nz(1, 1), sp.add_nz(0, 0), sp.add_nz(1, 1)], sp
    %  0 0 1
    %  3x3,2nz
    %  >> DM(sp, 1)
    %  [[1, 00, 00],
    %   [00, 1, 00],
    %   [00, 00, 00]]
    %  >> try, sp.add_nz(3, 0); catch e, disp('out of bounds'); end
    %  out of bounds
    %  
    %
    %See also: get_nz, has_nz
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ce
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2351
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L196-L241
    %
    %
      [varargout{1:nargout}] = casadiMEX(122, self, varargin{:});
    end
    function varargout = has_nz(self,varargin)
    %HAS_NZ Check whether entry (rr, cc) is a structural nonzero.
    %
    %  bool = HAS_NZ(self, int rr, int cc)
    %
    %
    %Same index rules as get_nz.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> [sp.has_nz(2, 0), sp.has_nz(1, 0)]
    %  1 0
    %  
    %
    %See also: get_nz
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2430
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L243-L245
    %
    %
      [varargout{1:nargout}] = casadiMEX(123, self, varargin{:});
    end
    function varargout = get_nz(self,varargin)
    %GET_NZ Map flat (column-major) element indices to nonzero indices.
    %
    %  [int] = GET_NZ(self)
    %  int = GET_NZ(self, int rr, int cc)
    %  [int] = GET_NZ(self, [int] rr, [int] cc)
    %
    %
    %Each entry of ``indices`` is replaced by the nonzero index of that element,
    %or by -1 if the element is a structural zero. Entries that are already
    %negative are left alone. The indices need not be sorted. An index of numel()
    %or more raises an error.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> sp.get_nz([0, 2, 4, 9, 1])
    %  0 1 -1 3 -1
    %  >> Sparsity.dense(2, 2).get_nz([3, 0])
    %  3 0
    %  
    %
    %See also: find, nonzeros
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ch
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2514
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L757-L762
    %
    %
    %.......
    %
    %::
    %
    %  GET_NZ(self)
    %
    %
    %
    %Map flat (column-major) element indices to nonzero indices.
    %
    %Each entry of ``indices`` is replaced by the nonzero index of that element,
    %or by -1 if the element is a structural zero. Entries that are already
    %negative are left alone. The indices need not be sorted. An index of numel()
    %or more raises an error.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> sp.get_nz([0, 2, 4, 9, 1])
    %  0 1 -1 3 -1
    %  >> Sparsity.dense(2, 2).get_nz([3, 0])
    %  3 0
    %  
    %
    %See also: find, nonzeros
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ch
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2514
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L757-L762
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  GET_NZ(self, int rr, int cc)
    %
    %
    %
    %Nonzero index of entry (rr, cc), or -1 if it is a structural zero.
    %
    %Negative indices count from the end. An index out of bounds raises an error.
    %For a dense pattern the result is rr + cc*size1(). The returned index
    %addresses the nonzeros() vector of a matrix with this pattern.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> [sp.get_nz(0, 0), sp.get_nz(2, 0), sp.get_nz(1, 0), sp.get_nz(-1, 0)]
    %  0 1 -1 1
    %  >> try, sp.get_nz(3, 0); catch e, disp('out of bounds'); end
    %  out of bounds
    %  
    %
    %See also: has_nz, add_nz, find
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2397
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L248-L250
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  GET_NZ(self, [int] rr, [int] cc)
    %
    %
    %
    %Nonzero indices of the block of entries with rows ``rr`` and columns ``cc``.
    %
    %Returns one index per (row, column) combination, in column-major order over
    %the block (all rows of the first column first); -1 marks a structural zero.
    %Indices must be in range (no negative indices); otherwise an error is
    %raised.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> sp.get_nz([0, 2], [0, 3])
    %  0 1 3 -1
    %  
    %
    %See also: get_nz(rr, cc), sub
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2465
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L266-L269
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(124, self, varargin{:});
    end
    function varargout = get_lower(self,varargin)
    %GET_LOWER Nonzero indices of the entries in the lower triangular part (row >= col)
    %
    %  [int] = GET_LOWER(self)
    %
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> sp.get_lower(), sp.get_upper()
    %  0 1
    %  0 2 3
    %  >> Sparsity.dense(2, 2).get_lower(), Sparsity.dense(2, 2).get_upper()
    %  0 1 3
    %  0 2 3
    %  
    %
    %See also: get_upper, nnz_lower, tril
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2553
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1016-L1018
    %
    %
      [varargout{1:nargout}] = casadiMEX(125, self, varargin{:});
    end
    function varargout = get_upper(self,varargin)
    %GET_UPPER Nonzero indices of the entries in the upper triangular part (row <= col)
    %
    %  [int] = GET_UPPER(self)
    %
    %
    %
    %
    %See also: get_lower, nnz_upper, triu
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nx
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2560
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1020-L1022
    %
    %
      [varargout{1:nargout}] = casadiMEX(126, self, varargin{:});
    end
    function varargout = get_ccs(self,varargin)
    %GET_CCS The pattern in compressed column storage: the colind and row vectors.
    %
    %  [[int] OUTPUT, [int] OUTPUT] = GET_CCS(self)
    %
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> [colind, row] = sp.get_ccs(); disp(colind), disp(row)
    %  0 2 2 3 4
    %  0 2 1 0
    %  
    %
    %See also: get_crs, get_triplet, get_colind, get_row
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ny
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2594
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L378-L381
    %
    %
      [varargout{1:nargout}] = casadiMEX(127, self, varargin{:});
    end
    function varargout = get_crs(self,varargin)
    %GET_CRS The pattern in compressed row storage: the rowind and col vectors.
    %
    %  [[int] OUTPUT, [int] OUTPUT] = GET_CRS(self)
    %
    %
    %Equivalent to the compressed column storage of the transpose. Note that the
    %resulting order of the nonzeros (row-major) differs from the storage order
    %of the pattern.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> [rowind, col] = sp.get_crs(); disp(rowind), disp(col)
    %  0 2 3 4
    %  0 3 2 0
    %  
    %
    %See also: get_ccs, T
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2633
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L383-L385
    %
    %
      [varargout{1:nargout}] = casadiMEX(128, self, varargin{:});
    end
    function varargout = get_triplet(self,varargin)
    %GET_TRIPLET The pattern in sparse triplet format: the row and column of every nonzero.
    %
    %  [[int] OUTPUT, [int] OUTPUT] = GET_TRIPLET(self)
    %
    %
    %Inverse of triplet(): Sparsity.triplet(nrow, ncol, row, col) rebuilds the
    %pattern.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> [row, col] = sp.get_triplet(); disp(row), disp(col)
    %  0 2 1 0
    %  0 0 2 3
    %  
    %
    %See also: triplet, get_row, get_col
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2o0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2670
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L387-L390
    %
    %
      [varargout{1:nargout}] = casadiMEX(129, self, varargin{:});
    end
    function varargout = sub(self,varargin)
    %SUB Pattern of a set of elements, arranged according to a given pattern.
    %
    %  [Sparsity , [int] OUTPUT] = SUB(self, [int] rr, Sparsity sp, bool ind1)
    %  [Sparsity , [int] OUTPUT] = SUB(self, [int] rr, [int] cc, bool ind1)
    %
    %
    %``rr`` lists one flat (column-major) element index per nonzero of ``sp``.
    %The result has the shape of ``sp`` and keeps the nonzeros of ``sp`` whose
    %element in this pattern is a structural nonzero. This is the sparsity
    %counterpart of indexing a matrix with a Sparsity or with a list of element
    %indices.
    %
    %
    %
    %Parameters:
    %    rr: Flat element indices, length sp.nnz(); negative indices count from the end, out of range raises an error
    %    sp: Pattern that lays out the result
    %    ind1: If true, indices are one-based
    %
    %
    %
    %Returns:
    %    The pattern and a mapping: nonzero k of the result is nonzero mapping[k] of this pattern
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> [sub, mapping] = sp.sub([0, 2, 9], Sparsity.dense(3, 1)); disp(sub), disp(mapping)
    %  3x1
    %  0 1 3
    %  >> [sub, mapping] = sp.sub([0, 1, 2, 3], Sparsity.dense(2, 2));
    %  >> DM(sub, 1), mapping
    %  [[1, 1],
    %   [00, 00]]
    %  0 1
    %  >> try, sp.sub([0, 2], Sparsity.dense(3, 1)); catch e, disp('length mismatch'); end
    %  length mismatch
    %  
    %
    %See also: get_nz, find
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2815
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L331-L334
    %
    %
    %.......
    %
    %::
    %
    %  SUB(self, [int] rr, Sparsity sp, bool ind1)
    %
    %
    %
    %Pattern of a set of elements, arranged according to a given pattern.
    %
    %``rr`` lists one flat (column-major) element index per nonzero of ``sp``.
    %The result has the shape of ``sp`` and keeps the nonzeros of ``sp`` whose
    %element in this pattern is a structural nonzero. This is the sparsity
    %counterpart of indexing a matrix with a Sparsity or with a list of element
    %indices.
    %
    %
    %
    %Parameters:
    %    rr: Flat element indices, length sp.nnz(); negative indices count from the end, out of range raises an error
    %    sp: Pattern that lays out the result
    %    ind1: If true, indices are one-based
    %
    %
    %
    %Returns:
    %    The pattern and a mapping: nonzero k of the result is nonzero mapping[k] of this pattern
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> [sub, mapping] = sp.sub([0, 2, 9], Sparsity.dense(3, 1)); disp(sub), disp(mapping)
    %  3x1
    %  0 1 3
    %  >> [sub, mapping] = sp.sub([0, 1, 2, 3], Sparsity.dense(2, 2));
    %  >> DM(sub, 1), mapping
    %  [[1, 1],
    %   [00, 00]]
    %  0 1
    %  >> try, sp.sub([0, 2], Sparsity.dense(3, 1)); catch e, disp('length mismatch'); end
    %  length mismatch
    %  
    %
    %See also: get_nz, find
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2815
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L331-L334
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SUB(self, [int] rr, [int] cc, bool ind1)
    %
    %
    %
    %Pattern of the submatrix with rows ``rr`` and columns ``cc``.
    %
    %This is the sparsity counterpart of slicing a matrix as A[rr, cc]. Indices
    %may repeat and may be negative (counting from the end); an index out of
    %range raises an error.
    %
    %
    %
    %Parameters:
    %    rr: Row indices of the submatrix
    %    cc: Column indices of the submatrix
    %    ind1: If true, indices are one-based
    %
    %
    %
    %Returns:
    %    The len(rr)-by-len(cc) pattern and a mapping with one entry per nonzero of the result: nonzero k of the submatrix is nonzero mapping[k] of this pattern
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> [sub, mapping] = sp.sub([0, 2], [0, 3]); disp(DM(sub, 1)), disp(mapping)
    %  [[1, 1],
    %   [1, 00]]
    %  0 1 3
    %  >> [sub, mapping] = sp.sub(-1, 0); disp(sub), disp(mapping)
    %  1x1
    %  1
    %  >> [sub, mapping] = sp.sub([0, 0], 0); disp(sub), disp(mapping)
    %  2x1
    %  0 0
    %  >> try, sp.sub(3, 0); catch e, disp('out of range'); end
    %  out of range
    %  
    %
    %See also: get_nz, erase, pmult
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ci
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2745
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L336-L339
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(130, self, varargin{:});
    end
    function varargout = T(self,varargin)
    %T Transposed pattern.
    %
    %  Sparsity = T(self)
    %
    %
    %In Python, T is a property (sp.T); the method transpose() also returns the
    %nonzero reordering.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> DM(sp.T, 1)
    %  [[1, 00, 1],
    %   [00, 00, 00],
    %   [00, 1, 00],
    %   [1, 00, 00]]
    %  >> sp.T.colind(), sp.T.row()
    %  0 2 3 4
    %  0 3 2 0
    %  >> Sparsity.dense(2, 3).T, Sparsity(0, 3).T
    %  3x2
    %  3x0
    %  
    %
    %See also: transpose, is_transpose, get_crs
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2o1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2875
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L396-L398
    %
    %
      [varargout{1:nargout}] = casadiMEX(131, self, varargin{:});
    end
    function varargout = transpose(self,varargin)
    %TRANSPOSE Transposed pattern together with the reordering of the nonzeros.
    %
    %  [Sparsity , [int] OUTPUT] = TRANSPOSE(self, bool invert_mapping)
    %
    %
    %
    %
    %Parameters:
    %    invert_mapping: Direction of the mapping
    %
    %
    %
    %Returns:
    %    The transposed pattern and a mapping of length nnz(). By default mapping[k] is the nonzero of the original pattern that becomes nonzero k of the transpose; with ``invert_mapping`` true, mapping[k] is the nonzero of the transpose that original nonzero k becomes.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> [spT, mapping] = sp.transpose(); disp(spT), disp(mapping)
    %  4x3,4nz
    %  0 3 2 1
    %  
    %
    %See also: T
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ck
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2914
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L392-L394
    %
    %
      [varargout{1:nargout}] = casadiMEX(132, self, varargin{:});
    end
    function varargout = is_transpose(self,varargin)
    %IS_TRANSPOSE Check whether ``y`` is the transpose of this pattern.
    %
    %  bool = IS_TRANSPOSE(self, Sparsity y)
    %
    %
    %::
    %
    %  >> Sparsity.band(3, 1).is_transpose(Sparsity.band(3, -1))
    %  1
    %  >> Sparsity.band(3, 1).is_transpose(Sparsity.band(3, 1))
    %  0
    %  >> Sparsity.dense(2, 3).is_transpose(Sparsity.dense(3, 2))
    %  1
    %  
    %
    %See also: T, is_symmetric
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2o2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2955
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L811-L813
    %
    %
      [varargout{1:nargout}] = casadiMEX(133, self, varargin{:});
    end
    function varargout = is_reshape(self,varargin)
    %IS_RESHAPE Check whether ``y`` is a reshape of this pattern.
    %
    %  bool = IS_RESHAPE(self, Sparsity y)
    %
    %
    %True when both have the same number of elements and the same flat (column-
    %major) nonzero positions, i.e. reshape(A, y.size()) has pattern ``y``.
    %
    %::
    %
    %  >> Sparsity.dense(2, 3).is_reshape(Sparsity.dense(6, 1))
    %  1
    %  >> Sparsity.diag(2).is_reshape(Sparsity.nonzeros(4, 1, [1, 4]))
    %  1
    %  >> Sparsity.diag(2).is_reshape(Sparsity.nonzeros(4, 1, [1, 3]))
    %  0
    %  
    %
    %See also: reshape, find
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2o3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2998
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L815-L817
    %
    %
      [varargout{1:nargout}] = casadiMEX(134, self, varargin{:});
    end
    function varargout = is_compactible(self,varargin)
    %IS_COMPACTIBLE Check if the nonzero pattern is the Cartesian product of a row and a column
    %
    %  [bool , [int] OUTPUT, [int] OUTPUT] = IS_COMPACTIBLE(self)
    %
    %subset.
    %
    %If true, returns the (sorted) row and column index sets such that nz(i, j)
    %<-> i in row and j in col. The nonzero buffer of a compactible matrix in CCS
    %is laid out exactly as a column-major dense row.size() x col.size() matrix,
    %so it can be consumed by dense kernels without gather/scatter. The index
    %sets are returned in either case (the nonempty rows and columns); a pattern
    %without nonzeros is compactible.
    %
    %::
    %
    %  >> [ok, row, col] = Sparsity.rowcol([0, 2], [0, 2], 3, 3).is_compactible();
    %  >> ok, row, col
    %  1
    %  0 2
    %  0 2
    %  >> [ok, row, col] = Sparsity.diag(3).is_compactible(); disp(ok), disp(row), disp(col)
    %  0
    %  0 1 2
    %  0 1 2
    %  
    %
    %See also: rowcol
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2gf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3046
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L819-L822
    %
    %
      [varargout{1:nargout}] = casadiMEX(135, self, varargin{:});
    end
    function varargout = combine(self,varargin)
    %COMBINE 
    %
    %  Sparsity = COMBINE(self, Sparsity y, bool f0x_is_zero, bool function0_is_zero)
    %
    %
      [varargout{1:nargout}] = casadiMEX(136, self, varargin{:});
    end
    function varargout = unite(self,varargin)
    %UNITE 
    %
    %  Sparsity = UNITE(self, Sparsity y)
    %
    %
      [varargout{1:nargout}] = casadiMEX(137, self, varargin{:});
    end
    function varargout = plus(self,varargin)
    %PLUS 
    %
    %  Sparsity = PLUS(self, Sparsity b)
    %
    %
      [varargout{1:nargout}] = casadiMEX(138, self, varargin{:});
    end
    function varargout = intersect(self,varargin)
    %INTERSECT 
    %
    %  Sparsity = INTERSECT(self, Sparsity y)
    %
    %
      [varargout{1:nargout}] = casadiMEX(139, self, varargin{:});
    end
    function varargout = times(self,varargin)
    %TIMES 
    %
    %  Sparsity = TIMES(self, Sparsity b)
    %
    %
      [varargout{1:nargout}] = casadiMEX(140, self, varargin{:});
    end
    function varargout = is_subset(self,varargin)
    %IS_SUBSET Check whether every nonzero of this pattern is also a nonzero of ``rhs``.
    %
    %  bool = IS_SUBSET(self, Sparsity rhs)
    %
    %
    %Both patterns must have the same shape, otherwise an error is raised. A
    %pattern is a subset of itself and an all-zero pattern is a subset of any
    %pattern of its shape.
    %
    %::
    %
    %  >> Sparsity.diag(3).is_subset(Sparsity.dense(3, 3))
    %  1
    %  >> Sparsity.dense(3, 3).is_subset(Sparsity.diag(3))
    %  0
    %  >> Sparsity(3, 3).is_subset(Sparsity.diag(3))
    %  1
    %  >> Sparsity.diag(3).is_subset(Sparsity.diag(3))
    %  1
    %  
    %
    %See also: unite, intersect, is_equal
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2o4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3289
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L428-L430
    %
    %
      [varargout{1:nargout}] = casadiMEX(141, self, varargin{:});
    end
    function varargout = sparsity_cast_mod(self,varargin)
    %SPARSITY_CAST_MOD Propagate a subset of a pattern through a sparsity cast.
    %
    %  Sparsity = SPARSITY_CAST_MOD(self, Sparsity X, Sparsity Y)
    %
    %
    %``X`` and ``Y`` have the same number of nonzeros and sparsity_cast(X, Y)
    %maps nonzero k of X to nonzero k of Y. Given that this pattern is a subset
    %of ``X``, the result is the subset of ``Y`` made of the nonzeros of ``Y``
    %whose counterpart in ``X`` is in this pattern.
    %
    %::
    %
    %  >> X = Sparsity.diag(4);
    %  >> Y = Sparsity.dense(2, 2);
    %  >> x = Sparsity.nonzeros(4, 4, [1, 11, 16]);
    %  >> DM(x.sparsity_cast_mod(X, Y), 1)
    %  [[1, 1],
    %   [00, 1]]
    %  
    %
    %See also: sparsity_cast, is_subset
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_246
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3336
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1940-L1975
    %
    %
      [varargout{1:nargout}] = casadiMEX(142, self, varargin{:});
    end
    function varargout = pattern_inverse(self,varargin)
    %PATTERN_INVERSE Complement of the pattern: structural zeros become nonzeros and vice versa.
    %
    %  Sparsity = PATTERN_INVERSE(self)
    %
    %
    %The result has the same shape; a dense pattern becomes all-zero and an all-
    %zero pattern becomes dense.
    %
    %::
    %
    %  >> DM(Sparsity.diag(2).pattern_inverse(), 1)
    %  [[00, 1],
    %   [1, 00]]
    %  >> Sparsity.dense(2, 2).pattern_inverse(), Sparsity(2, 2).pattern_inverse()
    %  2x2,0nz
    %  2x2
    %  
    %
    %See also: unite, intersect
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2o5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3379
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L469-L471
    %
    %
      [varargout{1:nargout}] = casadiMEX(143, self, varargin{:});
    end
    function varargout = enlarge(self,varargin)
    %ENLARGE Enlarge the pattern in place by inserting empty rows and columns.
    %
    %  ENLARGE(self, int nrow, int ncol, [int] rr, [int] cc, bool ind1)
    %
    %
    %The existing nonzeros are kept and scattered: row i of the old pattern
    %becomes row rr[i] and column j becomes column cc[j] of the new nrow- by-ncol
    %pattern, so that B[rr, cc] has the old pattern. The new rows and columns are
    %structural zeros. Nonzero indices are unchanged. The object is rebound to
    %the new pattern.
    %
    %
    %
    %Parameters:
    %    nrow: New number of rows
    %    ncol: New number of columns
    %    rr: New row of every old row: length size1(), strictly increasing, entries in [0, nrow); negative entries count from the end
    %    cc: New column of every old column: length size2(), strictly increasing, entries in [0, ncol)
    %    ind1: If true, indices are one-based
    %
    %A wrong length or an index out of range raises an error.
    %
    %::
    %
    %  >> sp = Sparsity.dense(2, 2);
    %  >> sp.enlarge(4, 3, [0, 3], [1, 2]);
    %  >> DM(sp, 1)
    %  [[00, 1, 1],
    %   [00, 00, 00],
    %   [00, 00, 00],
    %   [00, 1, 1]]
    %  >> try, Sparsity.dense(2, 2).enlarge(4, 3, 0, [1, 2]); catch e, disp('wrong length'); end
    %  wrong length
    %  
    %
    %See also: enlargeRows, enlargeColumns, resize, erase
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cr
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3538
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L547-L551
    %
    %
      [varargout{1:nargout}] = casadiMEX(144, self, varargin{:});
    end
    function varargout = enlargeRows(self,varargin)
    %ENLARGEROWS Enlarge the pattern in place by inserting empty rows.
    %
    %  ENLARGEROWS(self, int nrow, [int] rr, bool ind1)
    %
    %
    %Same as enlarge with the columns left unchanged.
    %
    %
    %
    %Parameters:
    %    nrow: New number of rows
    %    rr: New row of every old row, length size1(), strictly increasing
    %    ind1: If true, indices are one-based
    %
    %::
    %
    %  >> sp = Sparsity.dense(2, 2); sp.enlargeRows(3, [0, 2]); disp(DM(sp, 1))
    %  [[1, 1],
    %   [00, 00],
    %   [1, 1]]
    %  
    %
    %See also: enlarge, enlargeColumns
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cs
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3581
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L563-L571
    %
    %
      [varargout{1:nargout}] = casadiMEX(145, self, varargin{:});
    end
    function varargout = enlargeColumns(self,varargin)
    %ENLARGECOLUMNS Enlarge the pattern in place by inserting empty columns.
    %
    %  ENLARGECOLUMNS(self, int ncol, [int] cc, bool ind1)
    %
    %
    %Same as enlarge with the rows left unchanged.
    %
    %
    %
    %Parameters:
    %    ncol: New number of columns
    %    cc: New column of every old column, length size2(), strictly increasing
    %    ind1: If true, indices are one-based
    %
    %::
    %
    %  >> sp = Sparsity.dense(2, 2); sp.enlargeColumns(3, [0, 2]); disp(DM(sp, 1))
    %  [[1, 00, 1],
    %   [1, 00, 1]]
    %  
    %
    %See also: enlarge, enlargeRows
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ct
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3619
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L553-L561
    %
    %
      [varargout{1:nargout}] = casadiMEX(146, self, varargin{:});
    end
    function varargout = makeDense(self,varargin)
    %MAKEDENSE Dense pattern of the same shape, with the flat index of every nonzero.
    %
    %  [Sparsity , [int] OUTPUT] = MAKEDENSE(self)
    %
    %
    %
    %
    %Returns:
    %    The dense pattern and a mapping of length nnz(): mapping[k] is the flat (column-major) element index of nonzero k, as returned by find()
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 2, [0, 2], [0, 1]);
    %  >> [dense, mapping] = sp.makeDense(); disp(dense), disp(mapping)
    %  3x2
    %  0 5
    %  
    %
    %See also: find, dense
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cu
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3655
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L591-L593
    %
    %
      [varargout{1:nargout}] = casadiMEX(147, self, varargin{:});
    end
    function varargout = erase(self,varargin)
    %ERASE Turn the entries with flat (column-major) indices ``rr`` into structural
    %
    %  [int] = ERASE(self, [int] rr, bool ind1)
    %  [int] = ERASE(self, [int] rr, [int] cc, bool ind1)
    %
    %zeros.
    %
    %The shape is unchanged. Indices may be unsorted and negative; out of range
    %raises an error. The object is rebound to the new pattern.
    %
    %
    %
    %Parameters:
    %    rr: Flat element indices, in [0, numel())
    %    ind1: If true, indices are one-based
    %
    %
    %
    %Returns:
    %    Mapping of length nnz() of the result: nonzero k of the result was nonzero mapping[k] of the original pattern
    %
    %::
    %
    %  >> sp = Sparsity.dense(3, 3);
    %  >> sp.erase([0, 4, 8]), sp
    %  1 2 3 5 6 7
    %  3x3,6nz
    %  >> DM(sp, 1)
    %  [[00, 1, 1],
    %   [1, 00, 1],
    %   [1, 1, 00]]
    %  >> try, Sparsity.dense(3, 3).erase(9); catch e, disp('out of range'); end
    %  out of range
    %  
    %
    %See also: erase(rr, cc), find
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3777
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L348-L352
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
    %Turn the entries with flat (column-major) indices ``rr`` into structural
    %zeros.
    %
    %The shape is unchanged. Indices may be unsorted and negative; out of range
    %raises an error. The object is rebound to the new pattern.
    %
    %
    %
    %Parameters:
    %    rr: Flat element indices, in [0, numel())
    %    ind1: If true, indices are one-based
    %
    %
    %
    %Returns:
    %    Mapping of length nnz() of the result: nonzero k of the result was nonzero mapping[k] of the original pattern
    %
    %::
    %
    %  >> sp = Sparsity.dense(3, 3);
    %  >> sp.erase([0, 4, 8]), sp
    %  1 2 3 5 6 7
    %  3x3,6nz
    %  >> DM(sp, 1)
    %  [[00, 1, 1],
    %   [1, 00, 1],
    %   [1, 1, 00]]
    %  >> try, Sparsity.dense(3, 3).erase(9); catch e, disp('out of range'); end
    %  out of range
    %  
    %
    %See also: erase(rr, cc), find
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3777
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L348-L352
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
    %Turn the entries with rows ``rr`` and columns ``cc`` into structural zeros,
    %in place.
    %
    %The shape is unchanged: only the nonzeros in the block rr x cc are removed.
    %An entry is removed when its row is in ``rr`` and its column is in ``cc``,
    %so an empty ``rr`` or ``cc`` removes nothing. Indices may be unsorted and
    %negative (counting from the end); out of range raises an error. The object
    %is rebound to the new pattern.
    %
    %
    %
    %Parameters:
    %    rr: Rows of the block to clear
    %    cc: Columns of the block to clear
    %    ind1: If true, indices are one-based
    %
    %
    %
    %Returns:
    %    Mapping of length nnz() of the result: nonzero k of the result was nonzero mapping[k] of the original pattern
    %
    %::
    %
    %  >> sp = Sparsity.dense(3, 3);
    %  >> mapping = sp.erase([0, 2], 1);
    %  >> DM(sp, 1), mapping
    %  [[1, 00, 1],
    %   [1, 1, 1],
    %   [1, 00, 1]]
    %  0 1 2 4 6 7 8
    %  
    %
    %See also: erase(rr), sub, enlarge
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3711
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L341-L346
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(148, self, varargin{:});
    end
    function varargout = append(self,varargin)
    %APPEND Append a pattern below this one, in place (vertical concatenation)
    %
    %  APPEND(self, Sparsity sp)
    %
    %
    %The number of columns must match, otherwise an error is raised; a 0-by-0
    %pattern on either side is ignored. Equivalent to rebinding to vertcat(self,
    %sp); only cheap when both are column vectors.
    %
    %::
    %
    %  >> sp = Sparsity.dense(2, 2); sp.append(Sparsity.diag(2)); disp(DM(sp, 1))
    %  [[1, 1],
    %   [1, 1],
    %   [1, 00],
    %   [00, 1]]
    %  >> sp = Sparsity(0, 0); sp.append(Sparsity.diag(2)); disp(sp)
    %  2x2,2nz
    %  >> try, sp.append(Sparsity.dense(2, 3)); catch e, disp('column mismatch'); end
    %  column mismatch
    %  
    %
    %See also: appendColumns, vertcat
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2o6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3836
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L473-L500
    %
    %
      [varargout{1:nargout}] = casadiMEX(149, self, varargin{:});
    end
    function varargout = appendColumns(self,varargin)
    %APPENDCOLUMNS Append a pattern to the right of this one, in place (horizontal
    %
    %  APPENDCOLUMNS(self, Sparsity sp)
    %
    %concatenation)
    %
    %The number of rows must match, otherwise an error is raised; a 0-by-0
    %pattern on either side is ignored. Equivalent to rebinding to horzcat(self,
    %sp).
    %
    %::
    %
    %  >> sp = Sparsity.dense(2, 2); sp.appendColumns(Sparsity.diag(2)); disp(DM(sp, 1))
    %  [[1, 1, 1, 00],
    %   [1, 1, 00, 1]]
    %  >> try, sp.appendColumns(Sparsity.dense(3, 2)); catch e, disp('row mismatch'); end
    %  row mismatch
    %  
    %
    %See also: append, horzcat
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2o7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3882
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L502-L525
    %
    %
      [varargout{1:nargout}] = casadiMEX(150, self, varargin{:});
    end
    function varargout = is_scalar(self,varargin)
    %IS_SCALAR Check whether the pattern is 1-by-1.
    %
    %  bool = IS_SCALAR(self, bool scalar_and_dense)
    %
    %
    %
    %
    %Parameters:
    %    scalar_and_dense: If true, additionally require the single entry to be a nonzero (a 1-by-1 pattern with zero nonzeros is a structural zero)
    %
    %::
    %
    %  >> [Sparsity.dense(1, 1).is_scalar(), Sparsity(1, 1).is_scalar()]
    %  1 1
    %  >> [Sparsity(1, 1).is_scalar(true), Sparsity.dense(2, 1).is_scalar()]
    %  0 0
    %  
    %
    %See also: scalar, is_dense
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2o8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3919
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L271-L273
    %
    %
      [varargout{1:nargout}] = casadiMEX(151, self, varargin{:});
    end
    function varargout = is_dense(self,varargin)
    %IS_DENSE Check whether every entry is a structural nonzero, i.e. nnz() == numel()
    %
    %  bool = IS_DENSE(self)
    %
    %
    %An empty pattern (a zero dimension) is dense. Note that a DM built from a
    %nested list is dense even if it holds numerical zeros.
    %
    %::
    %
    %  >> [Sparsity.dense(2, 3).is_dense(), Sparsity.diag(3).is_dense()]
    %  1 0
    %  >> [Sparsity(0, 3).is_dense(), Sparsity(1, 1).is_dense()]
    %  1 0
    %  >> sparsity(DM([1, 0; 0, 1])).is_dense()
    %  1
    %  
    %
    %See also: dense, density, makeDense
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2o9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3962
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L275-L277
    %
    %
      [varargout{1:nargout}] = casadiMEX(152, self, varargin{:});
    end
    function varargout = is_row(self,varargin)
    %IS_ROW Check whether the pattern is a row vector, i.e. size1() == 1.
    %
    %  bool = IS_ROW(self)
    %
    %
    %The number of columns (including zero) and the nonzeros play no role.
    %
    %::
    %
    %  >> [Sparsity.dense(1, 3).is_row(), Sparsity.dense(3, 1).is_row()]
    %  1 0
    %  >> Sparsity(1, 0).is_row()
    %  1
    %  
    %
    %See also: is_column, is_vector
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cx
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L3998
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L283-L285
    %
    %
      [varargout{1:nargout}] = casadiMEX(153, self, varargin{:});
    end
    function varargout = is_column(self,varargin)
    %IS_COLUMN Check whether the pattern is a column vector, i.e. size2() == 1.
    %
    %  bool = IS_COLUMN(self)
    %
    %
    %::
    %
    %  >> [Sparsity.dense(3, 1).is_column(), Sparsity.dense(1, 3).is_column()]
    %  1 0
    %  >> Sparsity(1, 1).is_column()
    %  1
    %  
    %
    %See also: is_row, is_vector
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cy
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4032
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L287-L289
    %
    %
      [varargout{1:nargout}] = casadiMEX(154, self, varargin{:});
    end
    function varargout = is_vector(self,varargin)
    %IS_VECTOR Check whether the pattern is a row or a column vector.
    %
    %  bool = IS_VECTOR(self)
    %
    %
    %A 1-by-1 pattern is a vector; a 0-by-3 pattern is not.
    %
    %::
    %
    %  >> [Sparsity.dense(3, 1).is_vector(), Sparsity.dense(1, 3).is_vector()]
    %  1 1
    %  >> [Sparsity.dense(1, 1).is_vector(), Sparsity.dense(2, 2).is_vector()]
    %  1 0
    %  >> Sparsity(0, 3).is_vector()
    %  0
    %  
    %
    %See also: is_row, is_column
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_cz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4074
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L291-L293
    %
    %
      [varargout{1:nargout}] = casadiMEX(155, self, varargin{:});
    end
    function varargout = is_diag(self,varargin)
    %IS_DIAG Check whether the pattern is square with exactly the full diagonal as
    %
    %  bool = IS_DIAG(self)
    %
    %nonzeros.
    %
    %True only for Sparsity.diag(n) (including n == 0); a rectangular diagonal
    %pattern, an all-zero square pattern or a pattern with off- diagonal entries
    %is not diagonal.
    %
    %::
    %
    %  >> [Sparsity.diag(3).is_diag(), Sparsity.diag(2, 3).is_diag()]
    %  1 0
    %  >> [Sparsity.dense(1, 1).is_diag(), Sparsity(2, 2).is_diag()]
    %  1 0
    %  >> [Sparsity(0, 0).is_diag(), Sparsity.dense(2, 2).is_diag()]
    %  1 0
    %  
    %
    %See also: diag, nnz_diag
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_247
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4117
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L279-L281
    %
    %
      [varargout{1:nargout}] = casadiMEX(156, self, varargin{:});
    end
    function varargout = is_square(self,varargin)
    %IS_SQUARE Check whether the number of rows equals the number of columns.
    %
    %  bool = IS_SQUARE(self)
    %
    %
    %::
    %
    %  >> [Sparsity.dense(2, 2).is_square(), Sparsity.dense(2, 3).is_square()]
    %  1 0
    %  >> Sparsity(0, 0).is_square()
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_248
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4149
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L295-L297
    %
    %
      [varargout{1:nargout}] = casadiMEX(157, self, varargin{:});
    end
    function varargout = is_symmetric(self,varargin)
    %IS_SYMMETRIC Check whether the pattern equals its transpose.
    %
    %  bool = IS_SYMMETRIC(self)
    %
    %
    %Structural symmetry only: (i, j) is a nonzero if and only if (j, i) is.
    %Required by amd, ldl and the star colorings. A rectangular pattern is never
    %symmetric.
    %
    %::
    %
    %  >> [Sparsity.banded(3, 1).is_symmetric(), Sparsity.upper(3).is_symmetric()]
    %  1 0
    %  >> [Sparsity(3, 3).is_symmetric(), Sparsity.dense(2, 3).is_symmetric()]
    %  1 0
    %  
    %
    %See also: is_transpose, T
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_249
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4186
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L319-L321
    %
    %
      [varargout{1:nargout}] = casadiMEX(158, self, varargin{:});
    end
    function varargout = is_triu(self,varargin)
    %IS_TRIU Check whether all nonzeros are on or above the diagonal (row <= col)
    %
    %  bool = IS_TRIU(self, bool strictly)
    %
    %
    %
    %
    %Parameters:
    %    strictly: If true, require row < col (no diagonal entries)
    %
    %Defined for any shape; a pattern without nonzeros is upper triangular.
    %
    %::
    %
    %  >> [Sparsity.upper(3).is_triu(), Sparsity.upper(3).is_triu(true)]
    %  1 0
    %  >> [Sparsity.band(3, -1).is_triu(true), Sparsity(3, 3).is_triu()]
    %  1 1
    %  >> [Sparsity.dense(1, 3).is_triu(), Sparsity.dense(3, 1).is_triu()]
    %  1 0
    %  
    %
    %See also: is_tril, upper, triu, nnz_upper
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_24a
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4230
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L327-L329
    %
    %
      [varargout{1:nargout}] = casadiMEX(159, self, varargin{:});
    end
    function varargout = is_tril(self,varargin)
    %IS_TRIL Check whether all nonzeros are on or below the diagonal (row >= col)
    %
    %  bool = IS_TRIL(self, bool strictly)
    %
    %
    %
    %
    %Parameters:
    %    strictly: If true, require row > col (no diagonal entries)
    %
    %::
    %
    %  >> [Sparsity.lower(3).is_tril(), Sparsity.lower(3).is_tril(true)]
    %  1 0
    %  >> [Sparsity.band(3, 1).is_tril(true), Sparsity.diag(3).is_tril()]
    %  1 1
    %  >> [Sparsity.dense(3, 1).is_tril(), Sparsity.dense(1, 3).is_tril()]
    %  1 0
    %  
    %
    %See also: is_triu, lower, tril, nnz_lower
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_24b
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4272
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L323-L325
    %
    %
      [varargout{1:nargout}] = casadiMEX(160, self, varargin{:});
    end
    function varargout = is_singular(self,varargin)
    %IS_SINGULAR Check whether a square pattern is structurally singular.
    %
    %  bool = IS_SINGULAR(self)
    %
    %
    %True when the structural rank (sprank) is smaller than the size, i.e. no
    %choice of nonzero values can make a matrix with this pattern invertible. A
    %non-square pattern raises an error.
    %
    %::
    %
    %  >> [Sparsity.diag(3).is_singular(), Sparsity(3, 3).is_singular()]
    %  0 1
    %  >> [Sparsity.nonzeros(3, 3, [1, 2, 3]).is_singular(), Sparsity(0, 0).is_singular()]
    %  1 0
    %  >> try, Sparsity.dense(2, 3).is_singular(); catch e, disp('not square'); end
    %  not square
    %  
    %
    %See also: sprank, btf
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_24c
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4323
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1329-L1333
    %
    %
      [varargout{1:nargout}] = casadiMEX(161, self, varargin{:});
    end
    function varargout = is_permutation(self,varargin)
    %IS_PERMUTATION Check whether the pattern is that of a permutation matrix.
    %
    %  bool = IS_PERMUTATION(self)
    %
    %
    %A square pattern with exactly one nonzero in every row and every column, so
    %that multiplying a dense vector permutes its entries. Equivalent to
    %is_orthonormal().
    %
    %::
    %
    %  >> Sparsity.permutation([1, 2, 0]).is_permutation()
    %  1
    %  >> Sparsity.diag(3).is_permutation()
    %  1
    %  >> [Sparsity.dense(2, 2).is_permutation(), Sparsity.diag(2, 3).is_permutation()]
    %  0 0
    %  
    %
    %See also: permutation, permutation_vector, is_selection, is_orthonormal
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_24d
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4366
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L299-L301
    %
    %
      [varargout{1:nargout}] = casadiMEX(162, self, varargin{:});
    end
    function varargout = is_selection(self,varargin)
    %IS_SELECTION Check whether the pattern is that of a selection matrix.
    %
    %  bool = IS_SELECTION(self, bool allow_empty)
    %
    %
    %A selection matrix S picks a subset of the entries of a dense vector: S @ v
    %is a vector of distinct entries of v. The pattern has at most one nonzero
    %per column and exactly one per row. Equivalent to
    %is_orthonormal_rows(allow_empty).
    %
    %
    %
    %Parameters:
    %    allow_empty: If true, rows without nonzeros are allowed (the result may contain structural zeros)
    %
    %::
    %
    %  >> S = Sparsity.triplet(2, 3, [0, 1], [2, 0]);
    %  >> DM(S, 1) * DM([10; 20; 30])
    %  [30, 10]
    %  >> [S.is_selection(), Sparsity.triplet(2, 3, 0, 2).is_selection()]
    %  1 0
    %  >> Sparsity.triplet(2, 3, 0, 2).is_selection(true)
    %  1
    %  >> Sparsity.diag(3, 2).is_selection()
    %  0
    %  
    %
    %See also: is_permutation, is_orthonormal_rows
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_24e
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4422
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L303-L305
    %
    %
      [varargout{1:nargout}] = casadiMEX(163, self, varargin{:});
    end
    function varargout = is_orthonormal(self,varargin)
    %IS_ORTHONORMAL Check whether every row and every column has at most one nonzero.
    %
    %  bool = IS_ORTHONORMAL(self, bool allow_empty)
    %
    %
    %Without ``allow_empty`` the pattern must also be square with exactly one
    %nonzero per row and column (a permutation pattern). With ``allow_empty``,
    %rows and columns without nonzeros are disregarded and the shape may be
    %rectangular.
    %
    %
    %
    %Parameters:
    %    allow_empty: Disregard empty rows and columns in the analysis
    %
    %::
    %
    %  >> Sparsity.diag(3).is_orthonormal()
    %  1
    %  >> Sparsity.triplet(3, 3, [0, 1], [0, 1]).is_orthonormal()
    %  0
    %  >> Sparsity.triplet(3, 3, [0, 1], [0, 1]).is_orthonormal(true)
    %  1
    %  >> Sparsity.triplet(3, 3, [0, 0], [0, 1]).is_orthonormal(true)
    %  0
    %  >> [Sparsity.diag(2, 3).is_orthonormal(), Sparsity.diag(2, 3).is_orthonormal(true)]
    %  0 1
    %  
    %
    %See also: is_orthonormal_rows, is_orthonormal_columns, is_permutation
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_24f
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4481
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L307-L309
    %
    %
      [varargout{1:nargout}] = casadiMEX(164, self, varargin{:});
    end
    function varargout = is_orthonormal_rows(self,varargin)
    %IS_ORTHONORMAL_ROWS Check whether the rows are orthonormal: one nonzero per row, at most one per
    %
    %  bool = IS_ORTHONORMAL_ROWS(self, bool allow_empty)
    %
    %column.
    %
    %Without ``allow_empty`` the pattern must have at most as many rows as
    %columns and exactly one nonzero per row. With ``allow_empty``, rows without
    %nonzeros are disregarded.
    %
    %
    %
    %Parameters:
    %    allow_empty: Disregard empty rows in the analysis
    %
    %::
    %
    %  >> sp = Sparsity.diag(2, 3);
    %  >> [sp.is_orthonormal_rows(), sp.is_orthonormal_columns()]
    %  1 0
    %  >> [sp.T.is_orthonormal_rows(), sp.T.is_orthonormal_columns()]
    %  0 1
    %  
    %
    %See also: is_orthonormal_columns, is_selection
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_24g
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4524
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L311-L313
    %
    %
      [varargout{1:nargout}] = casadiMEX(165, self, varargin{:});
    end
    function varargout = is_orthonormal_columns(self,varargin)
    %IS_ORTHONORMAL_COLUMNS Check whether the columns are orthonormal (see is_orthonormal_rows)
    %
    %  bool = IS_ORTHONORMAL_COLUMNS(self, bool allow_empty)
    %
    %
    %Without ``allow_empty`` the pattern must have at most as many columns as
    %rows and exactly one nonzero per column. With ``allow_empty``, columns
    %without nonzeros are disregarded.
    %
    %
    %
    %Parameters:
    %    allow_empty: Disregard empty columns in the analysis
    %
    %
    %
    %See also: is_orthonormal_rows, is_orthonormal
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_24h
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4537
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L315-L317
    %
    %
      [varargout{1:nargout}] = casadiMEX(166, self, varargin{:});
    end
    function varargout = rowsSequential(self,varargin)
    %ROWSSEQUENTIAL Check whether the row indices are increasing within every column.
    %
    %  bool = ROWSSEQUENTIAL(self, bool strictly)
    %
    %
    %A pattern constructed through the public interface always satisfies this:
    %row indices are sorted and unique within a column.
    %
    %
    %
    %Parameters:
    %    strictly: If true (default), duplicate rows within a column are not allowed
    %
    %::
    %
    %  >> Sparsity.banded(3, 1).rowsSequential()
    %  1
    %  >> Sparsity.dense(2, 2).rowsSequential(false)
    %  1
    %  
    %
    %See also: removeDuplicates
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_d0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4576
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L739-L741
    %
    %
      [varargout{1:nargout}] = casadiMEX(167, self, varargin{:});
    end
    function varargout = removeDuplicates(self,varargin)
    %REMOVEDUPLICATES Remove duplicate entries, in place.
    %
    %  [int] = REMOVEDUPLICATES(self)
    %
    %
    %Patterns created through the public interface have no duplicates, so this is
    %a no-op for them. The entries of ``mapping`` (one per nonzero) corresponding
    %to the removed duplicates are removed as well.
    %
    %
    %
    %Parameters:
    %    mapping: Vector of length nnz(), filtered in the same way as the nonzeros
    %
    %::
    %
    %  >> sp = Sparsity.banded(3, 1);
    %  >> m = sp.removeDuplicates([0, 1, 2, 3, 4, 5, 6]);
    %  >> m, sp
    %  0 1 2 3 4 5 6
    %  3x3,7nz
    %  
    %
    %See also: rowsSequential, triplet
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_d1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4617
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L743-L745
    %
    %
      [varargout{1:nargout}] = casadiMEX(168, self, varargin{:});
    end
    function varargout = etree(self,varargin)
    %ETREE Elimination tree of the pattern.
    %
    %  [int] = ETREE(self, bool ata)
    %
    %
    %Returns, for every column, the index of its parent in the elimination tree,
    %or -1 for a root. See Direct Methods for Sparse Linear Systems by Davis
    %(2006). With ``ata`` false the result matches MATLAB's etree(A) with zero-
    %based indices (the pattern is treated as symmetric, only the upper
    %triangular part is used); with ``ata`` true it matches etree(A, 'col'), the
    %tree of A'*A.
    %
    %The implementation is a modified version of cs_etree in CSparse Copyright(c)
    %Timothy A. Davis, 2006-2009 Licensed as a derivative work under the GNU LGPL
    %
    %::
    %
    %  >> Sparsity.banded(4, 1).etree(), Sparsity.diag(4).etree()
    %  1 2 3 -1
    %  -1 -1 -1 -1
    %  >> Sparsity.dense(2, 3).etree(true)
    %  1 2 -1
    %  
    %
    %See also: ldl, qr_sparse, amd
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_d2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4684
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L625-L629
    %
    %
      [varargout{1:nargout}] = casadiMEX(169, self, varargin{:});
    end
    function varargout = ldl(self,varargin)
    %LDL Symbolic LDL factorization of a symmetric pattern.
    %
    %  [Sparsity , [int] OUTPUT] = LDL(self, bool amd)
    %
    %
    %Computes the pattern of the factor in A[p, p] = L*D*L^T, where L is unit
    %lower triangular. Returns the pattern of the strictly upper triangular L^T
    %(the unit diagonal is not stored) and the ordering p. A non-symmetric
    %pattern raises an error. The numerical counterpart is ldl() applied to a
    %matrix.
    %
    %
    %
    %Parameters:
    %    amd: If true (default), a fill-reducing AMD ordering is computed and returned in p; if false, p is the identity
    %
    %
    %
    %Returns:
    %    Pattern of L^T and the permutation vector p
    %
    %::
    %
    %  >> [Lt, p] = Sparsity.banded(4, 1).ldl(false);
    %  >> DM(Lt, 1), p
    %  [[00, 1, 00, 00],
    %   [00, 00, 1, 00],
    %   [00, 00, 00, 1],
    %   [00, 00, 00, 00]]
    %  0 1 2 3
    %  >> A = Sparsity.nonzeros(4, 4, [1, 4, 6, 11, 13, 16]);
    %  >> [Lt, p] = A.ldl(); disp(Lt.nnz()), disp(p)
    %  1
    %  1 2 0 3
    %  >> try, Sparsity.upper(3).ldl(); catch e, disp('not symmetric'); end
    %  not symmetric
    %  
    %
    %The implementation is a modified version of LDL Copyright(c) Timothy A.
    %Davis, 2005-2013 Licensed as a derivative work under the GNU LGPL
    %
    %
    %
    %See also: amd, etree, qr_sparse
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_d3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4757
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L631-L661
    %
    %
      [varargout{1:nargout}] = casadiMEX(170, self, varargin{:});
    end
    function varargout = qr_sparse(self,varargin)
    %QR_SPARSE Symbolic QR factorization.
    %
    %  [Sparsity OUTPUT, Sparsity OUTPUT, [int] OUTPUT, [int] OUTPUT] = QR_SPARSE(self, bool amd)
    %
    %
    %Computes the patterns of V (the Householder vectors, a compact
    %representation of Q) and R for the factorization of this pattern with its
    %columns permuted by pc, plus the row permutation prinv used by the numerical
    %factorization (qr_sparse on a matrix) and solution. V and R may have more
    %rows than the pattern (the matrix is extended with zero rows when it has
    %fewer rows than columns in the structural sense).
    %
    %
    %
    %Parameters:
    %    amd: If true (default), the columns are reordered with the AMD ordering of A^T*A, returned in pc; if false, pc is the identity
    %
    %
    %
    %Returns:
    %    V, R, prinv, pc
    %
    %::
    %
    %  >> [V, R, prinv, pc] = Sparsity.dense(3, 2).qr_sparse();
    %  >> V, R, prinv, pc
    %  3x2,5nz
    %  3x2,3nz
    %  0 1 2
    %  0 1
    %  >> [V, R, prinv, pc] = Sparsity.banded(4, 1).qr_sparse(false);
    %  >> V, R, prinv, pc
    %  4x4,7nz
    %  4x4,9nz
    %  0 1 2 3
    %  0 1 2 3
    %  
    %
    %The implementation is a modified version of CSparse Copyright(c) Timothy A.
    %Davis, 2006-2009 Licensed as a derivative work under the GNU LGPL
    %
    %
    %
    %See also: ldl, amd, etree
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_d4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4817
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L664-L705
    %
    %
      [varargout{1:nargout}] = casadiMEX(171, self, varargin{:});
    end
    function varargout = dfs(self,varargin)
    %DFS 
    %
    %  [int , [int] INOUT1, [int] INOUT2, [bool] INOUT3] = DFS(self, int j, int top, [int] pinv)
    %
    %
      [varargout{1:nargout}] = casadiMEX(172, self, varargin{:});
    end
    function varargout = scc(self,varargin)
    %SCC Strongly connected components of the directed graph of a square pattern.
    %
    %  [int , [int] OUTPUT, [int] OUTPUT] = SCC(self)
    %
    %
    %Node j is the j-th row/column and nonzero (i, j) is an edge from j to i. See
    %Direct Methods for Sparse Linear Systems by Davis (2006).
    %
    %
    %
    %Returns:
    %    The number of components n, the node indices grouped by component, and the offsets (length n+1): component i consists of the nodes index[offset[i]],..., index[offset[i+1]-1], in increasing order.
    %
    %The components are ordered so that the symmetric permutation A[index, index]
    %is block upper triangular with n diagonal blocks; for a symmetric pattern it
    %is block diagonal, with the block boundaries given by offset.
    %
    %The implementation is a modified version of cs_scc in CSparse Copyright(c)
    %Timothy A. Davis, 2006-2009 Licensed as a derivative work under the GNU LGPL
    %
    %::
    %
    %  >> A = Sparsity.nonzeros(4, 4, [1, 3, 6, 8, 11, 14, 16]);
    %  >> DM(A, 1)
    %  [[1, 00, 00, 00],
    %   [00, 1, 00, 1],
    %   [1, 00, 1, 00],
    %   [00, 1, 00, 1]]
    %  >> [n, index, offset] = A.scc(); disp(n), disp(index), disp(offset)
    %  3
    %  2 0 1 3
    %  0 1 2 4
    %  >> Af = DM(A, 1); disp(Af(index + 1, index + 1))
    %  [[1, 1, 00, 00],
    %   [00, 1, 00, 00],
    %   [00, 00, 1, 1],
    %   [00, 00, 1, 1]]
    %  >> [n, index, offset] = Sparsity.diag(3).scc(); disp(n), disp(index), disp(offset)
    %  3
    %  0 1 2
    %  0 1 2 3
    %  >> [n, index, offset] = Sparsity.dense(3, 3).scc(); disp(n), disp(index), disp(offset)
    %  1
    %  0 1 2
    %  0 3
    %  >> [n, index, offset] = Sparsity(0, 0).scc(); disp(n), disp(isempty(index)), disp(offset)
    %  0
    %  1
    %  0
    %  
    %
    %See also: btf, dfs
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_d6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L4963
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L714-L717
    %
    %
      [varargout{1:nargout}] = casadiMEX(173, self, varargin{:});
    end
    function varargout = btf(self,varargin)
    %BTF Block triangular form (BTF) through the Dulmage-Mendelsohn decomposition.
    %
    %  [int , [int] OUTPUT, [int] OUTPUT, [int] OUTPUT, [int] OUTPUT, [int] OUTPUT, [int] OUTPUT] = BTF(self)
    %
    %
    %Computes a row permutation and a column permutation that bring the pattern
    %into block upper triangular form, see Direct Methods for Sparse Linear
    %Systems by Davis (2006). The pattern may be rectangular.
    %
    %
    %
    %Returns:
    %    the number of fine blocks nb rowperm, colperm: row and column permutation vectors, so that A[rowperm, colperm] is in block upper triangular form rowblock, colblock (length nb+1): block k spans rows rowblock[k] to rowblock[k+1]-1 and columns colblock[k] to colblock[k+1]-1 of the permuted matrix coarse_rowblock, coarse_colblock (length 5): boundaries of the coarse decomposition into the underdetermined, square (well-determined) and overdetermined parts; coarse_colblock[3] is the structural rank (sprank) the number of fine blocks nb rowperm, colperm: row and column permutation vectors, so that A[rowperm, colperm] is in block upper triangular form rowblock, colblock (length nb+1): block k spans rows rowblock[k] to rowblock[k+1]-1 and columns colblock[k] to colblock[k+1]-1 of the permuted matrix coarse_rowblock, coarse_colblock (length 5): boundaries of the coarse decomposition into the underdetermined, square (well-determined) and overdetermined parts; coarse_colblock[3] is the structural rank (sprank)
    %
    %Only structure is used: the distance of entries to the diagonal plays no
    %role, so a randomly permuted block-diagonal matrix is not necessarily
    %brought back to block diagonal form, and the row and column permutations
    %differ in general, which destroys symmetry. The result is cached in the
    %pattern.
    %
    %The implementation is a modified version of cs_dmperm in CSparse
    %Copyright(c) Timothy A. Davis, 2006-2009 Licensed as a derivative work under
    %the GNU LGPL
    %
    %::
    %
    %  >> B = Sparsity.triplet(3, 3, [0, 0, 1, 2], [0, 2, 1, 2]);
    %  >> DM(B, 1)
    %  [[1, 00, 1],
    %   [00, 1, 00],
    %   [00, 00, 1]]
    %  >> [nb, rowperm, colperm, rowblock, colblock, crb, ccb] = B.btf();
    %  >> nb, rowperm, colperm, rowblock, colblock
    %  3
    %  2 0 1
    %  2 0 1
    %  0 1 2 3
    %  0 1 2 3
    %  >> crb, ccb
    %  0 0 0 3 3
    %  0 0 3 3 3
    %  >> Bf = DM(B, 1); disp(Bf(rowperm + 1, colperm + 1))
    %  [[1, 00, 00],
    %   [1, 1, 00],
    %   [00, 00, 1]]
    %  >> [sprank(Sparsity.nonzeros(3, 3, [1, 2, 3])), sprank(Sparsity.diag(3))]
    %  1 3
    %  
    %
    %See also: scc, sprank, is_singular
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_d7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5059
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L723-L733
    %
    %
      [varargout{1:nargout}] = casadiMEX(174, self, varargin{:});
    end
    function varargout = amd(self,varargin)
    %AMD Approximate minimum degree (AMD) ordering of a symmetric pattern.
    %
    %  [int] = AMD(self)
    %
    %
    %Fill-reducing ordering p to apply to a symmetric linear system before
    %factorization: factorize A[p, p] instead of A. The pattern must be
    %symmetric, otherwise an error is raised; for an unsymmetric A, order the
    %pattern of A^T*A (as qr_sparse does). Used by ldl and qr_sparse when their
    %``amd`` argument is true.
    %
    %The implementation is a modified version of cs_amd in CSparse Copyright(c)
    %Timothy A. Davis, 2006-2009 Licensed as a derivative work under the GNU LGPL
    %
    %::
    %
    %  >> Sparsity.banded(4, 1).amd(), Sparsity.dense(3, 3).amd()
    %  3 2 0 1
    %  0 1 2
    %  >> isempty(Sparsity(0, 0).amd())
    %  1
    %  >> try, Sparsity.upper(3).amd(); catch e, disp('not symmetric'); end
    %  not symmetric
    %  
    %
    %See also: ldl, qr_sparse, etree, is_symmetric
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_d8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5117
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L719-L721
    %
    %
      [varargout{1:nargout}] = casadiMEX(175, self, varargin{:});
    end
    function varargout = find(self,varargin)
    %FIND Flat (column-major) element index of every nonzero.
    %
    %  [int] = FIND(self, bool ind1)
    %
    %
    %Returns, in nonzero order, the position each nonzero would have in a dense
    %column-major matrix of the same shape: row + col*size1(). Indexing a dense
    %matrix A of this shape with the result picks the entries that are nonzeros
    %of the pattern. Inverse of nonzeros(). For a dense pattern this is 0, ...,
    %numel()-1.
    %
    %
    %
    %Parameters:
    %    ind1: If true, the indices are one-based
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> sp.find(), sp.find(false)
    %  1 3 8 10
    %  0 2 7 9
    %  >> Sparsity.dense(2, 2).find()
    %  1 2 3 4
    %  >> [isempty(Sparsity(2, 2).find()), isempty(Sparsity(0, 3).find())]
    %  1 1
    %  
    %
    %See also: nonzeros, get_nz, makeDense
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_da
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5173
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L747-L751
    %
    %
      [varargout{1:nargout}] = casadiMEX(176, self, varargin{:});
    end
    function varargout = uni_coloring(self,varargin)
    %UNI_COLORING Unidirectional (column) coloring for compressed Jacobian evaluation.
    %
    %  Sparsity = UNI_COLORING(self, Sparsity AT, int cutoff)
    %
    %
    %Greedy distance-2 coloring (Algorithm 3.1 in Gebremedhin, Manne and Pothen,
    %What Color Is Your Jacobian?, SIAM Rev. 47(4), 2006): columns that have no
    %row in common may share a color, so that one directional derivative per
    %color recovers all nonzeros. This is the coloring used for forward-mode
    %Jacobians (and, applied to the transpose, for reverse mode).
    %
    %
    %
    %Parameters:
    %    AT: The transpose of this pattern, if already available; a null Sparsity (default) computes it
    %    cutoff: If more than this many colors are needed, a null Sparsity is returned instead
    %
    %
    %
    %Returns:
    %    A size2() -by-ncolors pattern: column c lists the columns of this pattern that received color c
    %
    %::
    %
    %  >> A = Sparsity.triplet(3, 4, [0, 1, 2, 0], [0, 1, 2, 3]);
    %  >> DM(A, 1)
    %  [[1, 00, 00, 1],
    %   [00, 1, 00, 00],
    %   [00, 00, 1, 00]]
    %  >> c = A.uni_coloring();
    %  >> DM(c, 1)
    %  [[1, 00],
    %   [1, 00],
    %   [1, 00],
    %   [00, 1]]
    %  >> disp(c.size2()), ci = c.colind(); r = c.row();
    %  2
    %  >> for j = 1:c.size2(), disp(r(ci(j) + 1:ci(j + 1))), end
    %  0 1 2
    %  3
    %  >> A.uni_coloring(Sparsity(), 1).is_null()
    %  1
    %  >> Sparsity.dense(3, 3).uni_coloring(), Sparsity.diag(3).uni_coloring()
    %  3x3,3nz
    %  3x1
    %  
    %
    %See also: star_coloring, star_coloring_new
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_db
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5274
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L764-L770
    %
    %
      [varargout{1:nargout}] = casadiMEX(177, self, varargin{:});
    end
    function varargout = star_coloring_new(self,varargin)
    %STAR_COLORING_NEW Star coloring of a symmetric pattern, with the color that recovers each
    %
    %  [Sparsity , [int] OUTPUT] = STAR_COLORING_NEW(self, struct opts)
    %
    %nonzero.
    %
    %Front end to star_coloring and star_coloring2 for compressed Hessian
    %evaluation. A non-symmetric pattern raises an error.
    %
    %
    %
    %Parameters:
    %    opts: Options: "new_algo" (bool, default false) selects star_coloring2 instead of star_coloring; "largest_first" (bool, default true) selects the largest-first ordering; "cutoff" (int) returns a null pattern when more colors are needed
    %
    %
    %
    %Returns:
    %    The coloring (a size2() -by-ncolors pattern as in uni_coloring) and which_color, one entry per nonzero: the color whose directional derivative yields that nonzero, or -1 when the nonzero is obtained from its symmetric counterpart instead (the lowest color index is preferred)
    %
    %::
    %
    %  >> H = Sparsity.banded(4, 1);
    %  >> [coloring, which_color] = H.star_coloring_new();
    %  >> DM(coloring, 1)
    %  [[00, 1, 00],
    %   [1, 00, 00],
    %   [00, 1, 00],
    %   [00, 00, 1]]
    %  >> [H.row(); H.get_col(); which_color]'
    %  0 0 1
    %  1 0 -1
    %  0 1 0
    %  1 1 0
    %  2 1 0
    %  1 2 -1
    %  2 2 1
    %  3 2 1
    %  2 3 -1
    %  3 3 2
    %  >> try, Sparsity.upper(3).star_coloring_new(); catch e, disp('not symmetric'); end
    %  not symmetric
    %  
    %
    %See also: star_coloring, star_coloring2, uni_coloring
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2jz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5360
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L772-L779
    %
    %
      [varargout{1:nargout}] = casadiMEX(178, self, varargin{:});
    end
    function varargout = star_coloring(self,varargin)
    %STAR_COLORING Star coloring of a symmetric pattern (greedy distance-2 coloring)
    %
    %  Sparsity = STAR_COLORING(self, int ordering, int cutoff)
    %
    %
    %Algorithm 4.1 in Gebremedhin, Manne and Pothen, What Color Is Your
    %Jacobian?, SIAM Rev. 47(4), 2006. Exploits symmetry so that fewer colors
    %than uni_coloring are needed to recover all nonzeros of a Hessian. A non-
    %symmetric pattern raises an error.
    %
    %
    %
    %Parameters:
    %    ordering: 0 for the natural column order, 1 (default) to color in largest_first() order
    %    cutoff: If more than this many colors are needed, a null Sparsity is returned
    %
    %
    %
    %Returns:
    %    A size2() -by-ncolors pattern: column c lists the columns with color c
    %
    %::
    %
    %  >> H = Sparsity.banded(4, 1);
    %  >> DM(H.star_coloring(), 1)
    %  [[00, 1, 00],
    %   [1, 00, 00],
    %   [00, 1, 00],
    %   [00, 00, 1]]
    %  >> Sparsity.diag(5).star_coloring()
    %  5x1
    %  >> Sparsity.dense(4, 4).star_coloring(1, 2).is_null()
    %  1
    %  
    %
    %See also: star_coloring_new, star_coloring2, uni_coloring, largest_first
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_dc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5426
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L781-L783
    %
    %
      [varargout{1:nargout}] = casadiMEX(179, self, varargin{:});
    end
    function varargout = star_coloring2(self,varargin)
    %STAR_COLORING2 Star coloring of a symmetric pattern with the newer algorithm.
    %
    %  Sparsity = STAR_COLORING2(self, int ordering, int cutoff)
    %
    %
    %Algorithm 4.1 in Gebremedhin, Tarafdar, Manne and Pothen, New Acyclic and
    %Star Coloring Algorithms with Application to Computing Hessians, SIAM J.
    %Sci. Comput. 29(3), 2007. Same arguments and return value as star_coloring.
    %
    %::
    %
    %  >> H = Sparsity.banded(4, 1);
    %  >> DM(H.star_coloring2(), 1)
    %  [[00, 1, 00],
    %   [1, 00, 00],
    %   [00, 1, 00],
    %   [00, 00, 1]]
    %  
    %
    %See also: star_coloring, star_coloring_new
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_dd
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5473
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L785-L787
    %
    %
      [varargout{1:nargout}] = casadiMEX(180, self, varargin{:});
    end
    function varargout = largest_first(self,varargin)
    %LARGEST_FIRST Column indices ordered by decreasing number of nonzeros.
    %
    %  [int] = LARGEST_FIRST(self)
    %
    %
    %Columns with the same number of nonzeros keep their relative order. Used as
    %the ordering of the star colorings.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> sp.largest_first(), Sparsity.diag(3).largest_first()
    %  0 2 3 1
    %  0 1 2
    %  
    %
    %See also: star_coloring
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_de
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5509
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L789-L791
    %
    %
      [varargout{1:nargout}] = casadiMEX(181, self, varargin{:});
    end
    function varargout = pmult(self,varargin)
    %PMULT Permute the rows and/or columns of the pattern.
    %
    %  Sparsity = PMULT(self, [int] p, bool permute_rows, bool permute_columns, bool invert_permutation)
    %
    %
    %Nonzero (i, j) moves to (p[i], p[j]) when both rows and columns are
    %permuted, to (p[i], j) for rows only and to (i, p[j]) for columns only. In
    %matrix terms this is P^T*A*P, P^T*A or A*P with P the matrix of
    %Sparsity.permutation(p). With ``invert_permutation`` the inverse of p is
    %used instead, so that pmult(p, True, True, True) is the pattern of A[p, p].
    %
    %
    %
    %Parameters:
    %    p: Permutation vector; its length must equal the number of rows (if ``permute_rows``) and the number of columns (if ``permute_columns``)
    %    permute_rows: Permute the rows
    %    permute_columns: Permute the columns
    %    invert_permutation: Use the inverse permutation
    %
    %::
    %
    %  >> A = Sparsity.triplet(3, 3, [0, 1, 2, 0], [1, 2, 0, 0]);
    %  >> DM(A, 1)
    %  [[1, 1, 00],
    %   [00, 00, 1],
    %   [1, 00, 00]]
    %  >> p = [2, 0, 1];
    %  >> DM(A.pmult(p), 1)
    %  [[00, 1, 00],
    %   [00, 00, 1],
    %   [1, 00, 1]]
    %  >> P = DM(Sparsity.permutation(p), 1);
    %  >> A.pmult(p) == sparsity(P' * DM(A, 1) * P)
    %  1
    %  >> [sub, mapping] = A.sub(p, p); disp(A.pmult(p, true, true, true) == sub)
    %  1
    %  >> DM(A.pmult(p, true, false), 1)
    %  [[00, 00, 1],
    %   [1, 00, 00],
    %   [1, 1, 00]]
    %  
    %
    %See also: permutation, sub
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_df
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5606
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L793-L796
    %
    %
      [varargout{1:nargout}] = casadiMEX(182, self, varargin{:});
    end
    function varargout = dim(self,varargin)
    %DIM Dimensions as a string "nrow x ncol", optionally with the number of
    %
    %  char = DIM(self, bool with_nz)
    %
    %nonzeros.
    %
    %
    %
    %Parameters:
    %    with_nz: If true, append ",<nnz>nz"
    %
    %This is the string printed for a Sparsity: with the nonzero count when the
    %pattern is not dense.
    %
    %::
    %
    %  >> sp = Sparsity.diag(2, 3);
    %  >> sp.dim(), sp.dim(true)
    %  2x3
    %  2x3,2nz
    %  >> Sparsity.dense(2, 2).dim(), Sparsity.dense(2, 2).dim(true)
    %  2x2
    %  2x2,4nz
    %  >> sp
    %  2x3,2nz
    %  
    %
    %See also: postfix_dim, repr_el
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2oa
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5658
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L595-L597
    %
    %
      [varargout{1:nargout}] = casadiMEX(183, self, varargin{:});
    end
    function varargout = postfix_dim(self,varargin)
    %POSTFIX_DIM Dimension string to append to a name, as used when printing symbolic
    %
    %  char = POSTFIX_DIM(self)
    %
    %primitives.
    %
    %Rules:
    %
    %1. Dense scalar: ""
    %2. 0-by-0: "[]"
    %3. Dense column vector: "[5]"
    %4. Other dense pattern: "[5x10]"
    %5. Otherwise: "[5x10,3nz]"
    %
    %::
    %
    %  >> fprintf('"%s" "%s"\\n', Sparsity.dense(1, 1).postfix_dim(), Sparsity(0, 0).postfix_dim())
    %  "" "[]"
    %  >> Sparsity.dense(5).postfix_dim(), Sparsity.dense(5, 10).postfix_dim()
    %  [5]
    %  [5x10]
    %  >> Sparsity.diag(5, 10).postfix_dim(), Sparsity(1, 1).postfix_dim()
    %  [5x10,5nz]
    %  [1x1,0nz]
    %  >> Sparsity.dense(1, 5).postfix_dim(), Sparsity(0, 3).postfix_dim()
    %  [1x5]
    %  [0x3]
    %  
    %
    %See also: dim
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_dg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5714
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L599-L613
    %
    %
      [varargout{1:nargout}] = casadiMEX(184, self, varargin{:});
    end
    function varargout = repr_el(self,varargin)
    %REPR_EL Describe the position of nonzero ``k`` as a string.
    %
    %  char = REPR_EL(self, int k)
    %
    %
    %Gives "(row i, col j)", prefixed with "nonzero index k " when the
    %pattern is not dense. Indices follow the global start_index option (zero-
    %based by default). ``k`` must be in [0, nnz()); it is not checked.
    %
    %::
    %
    %  >> sp = Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3]);
    %  >> sp.repr_el(1)
    %  nonzero index 2 (row 3, col 1)
    %  >> Sparsity.dense(2, 2).repr_el(3)
    %  (row 2, col 2)
    %  
    %
    %See also: dim, get_nz
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ob
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5755
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L615-L619
    %
    %
      [varargout{1:nargout}] = casadiMEX(185, self, varargin{:});
    end
    function varargout = spy(self,varargin)
    %SPY Print a textual picture of the pattern.
    %
    %  std::ostream & = SPY(self)
    %
    %
    %Writes one line per row, with "*" for a structural nonzero and "." for a
    %structural zero, to the standard output (or the given stream). Large
    %patterns produce nrow lines of ncol characters.
    %
    %
    %
    %See also: spy_matlab, export_code
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_dh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5766
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L807-L809
    %
    %
      [varargout{1:nargout}] = casadiMEX(186, self, varargin{:});
    end
    function varargout = spy_matlab(self,varargin)
    %SPY_MATLAB Write a MATLAB/Octave script that builds the pattern as a sparse matrix and
    %
    %  SPY_MATLAB(self, char mfile)
    %
    %calls spy.
    %
    %The file is overwritten. The script defines a sparse matrix A of ones with
    %this pattern (see export_code) and ends with spy(A).
    %
    %
    %
    %Parameters:
    %    mfile: Path of the.m file to write
    %
    %::
    %
    %  >> f = [tempname '.m'];
    %  >> Sparsity.diag(2, 3).spy_matlab(f);
    %  >> fileread(f)
    %  % This function was automatically generated by CasADi
    %  A_m = 2;
    %  A_n = 3;
    %  A_j = [1, 2];
    %  A_i = [1, 2];
    %  A_v = ones(size(A_i));
    %  A = sparse(A_i, A_j, A_v, A_m, A_n);
    %  spy(A);
    %  >> delete(f);
    %  
    %
    %See also: spy, export_code
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_di
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5832
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L798-L800
    %
    %
      [varargout{1:nargout}] = casadiMEX(187, self, varargin{:});
    end
    function varargout = export_code(self,varargin)
    %EXPORT_CODE Write code that reconstructs the pattern in another language.
    %
    %  std::ostream & = EXPORT_CODE(self, char lang, struct options)
    %
    %
    %Only "matlab" is supported: the code defines the dimensions, one- based
    %column and row indices and the nonzero values of a sparse matrix. The code
    %is written to the standard output or to the given stream.
    %
    %
    %
    %Parameters:
    %    lang: Target language, must be "matlab"
    %    options: Dictionary with "name": name of the generated variable (default "sp") "as_matrix": also emit "<name> = sparse(...)" (default true) "nonzeros": list of strings used as the nonzero values (default: ones) "indent_level": number of two-space indents (default 0) "inline": not supported, true raises an error
    %        "name": name of the generated variable (default "sp")
    %        "as_matrix": also emit "<name> = sparse(...)" (default true)
    %        "nonzeros": list of strings used as the nonzero values (default: ones)
    %        "indent_level": number of two-space indents (default 0)
    %        "inline": not supported, true raises an error
    %
    %An unknown option raises an error.
    %
    %::
    %
    %  >> Sparsity.diag(2, 3).export_code('matlab');
    %  sp_m = 2;
    %  sp_n = 3;
    %  sp_j = [1, 2];
    %  sp_i = [1, 2];
    %  sp_v = ones(size(sp_i));
    %  sp = sparse(sp_i, sp_j, sp_v, sp_m, sp_n);
    %  >> opts = struct('name', 'A', 'as_matrix', false, 'nonzeros', {{'1.5', '2'}});
    %  >> Sparsity.diag(2).export_code('matlab', opts);
    %  A_m = 2;
    %  A_n = 2;
    %  A_j = [1, 2];
    %  A_i = [1, 2];
    %  A_v = [1.5, 2];
    %  >> try, Sparsity.diag(2).export_code('python'); catch e, disp('unsupported language'); end
    %  unsupported language
    %  
    %
    %See also: spy_matlab, compress
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_dj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5921
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L802-L805
    %
    %
      [varargout{1:nargout}] = casadiMEX(188, self, varargin{:});
    end
    function varargout = hash(self,varargin)
    %HASH Hash of the pattern (dimensions, colind and row)
    %
    %  std::size_t = HASH(self)
    %
    %
    %Equal patterns have equal hashes; the hash is used for the pattern cache. In
    %Python, Sparsity objects are not hashable with the built-in hash(); use this
    %method.
    %
    %::
    %
    %  >> sp = Sparsity.diag(2, 3);
    %  >> class(sp.hash())
    %  uint64
    %  >> [sp.hash() == Sparsity.diag(2, 3).hash(), sp.hash() == Sparsity.dense(2, 3).hash()]
    %  1 0
    %  
    %
    %See also: is_equal
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2oc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5964
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L824-L826
    %
    %
      [varargout{1:nargout}] = casadiMEX(190, self, varargin{:});
    end

     function s = saveobj(obj)
        try
            s.serialization = obj.serialize();
        catch exception
            warning(['Serializing of CasADi Sparsity failed:' getReport(exception) ]);
            s = struct;
        end
     end
      function varargout = ctranspose(self,varargin)
    %CTRANSPOSE 
    %
    %  Sparsity = CTRANSPOSE(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(193, self, varargin{:});
    end
    function self = Sparsity(varargin)
    %SPARSITY 
    %
    %  new_obj = SPARSITY(int dummy)
    %  new_obj = SPARSITY([int,int] rc)
    %  new_obj = SPARSITY(int nrow, int ncol)
    %  new_obj = SPARSITY(int nrow, int ncol, [int] colind, [int] row, bool order_rows)
    %
    %
    %.......
    %
    %::
    %
    %  SPARSITY(int dummy)
    %
    %
    %
    %Default constructor: a null object that holds no pattern.
    %
    %is_null() is true for the result and most other methods raise an error on
    %it. A null Sparsity is the "no pattern" sentinel used by e.g. uni_coloring
    %(as default for ``AT``) and returned by the colorings when the cutoff is
    %exceeded.
    %
    %
    %
    %Parameters:
    %    dummy: Must be 0 (any other value raises an error)
    %
    %::
    %
    %  >> sp = Sparsity();
    %  >> sp.is_null(), sp
    %  1
    %  NULL
    %  >> try, sp.nnz(); catch e, disp('error'); end
    %  error
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L248
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L68-L70
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SPARSITY([int,int] rc)
    %
    %
    %
    %Pattern with all structural zeros, shape given as a pair (nrow, ncol)
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L386
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L85-L90
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SPARSITY(int nrow, int ncol)
    %
    %
    %
    %Pattern of the given shape with all structural zeros.
    %
    %
    %
    %Parameters:
    %    nrow: Number of rows, nonnegative
    %    ncol: Number of columns, nonnegative
    %
    %::
    %
    %  >> sp = Sparsity(2, 3);
    %  >> sp, sp.nnz(), sp.is_dense()
    %  2x3,0nz
    %  0
    %  0
    %  >> Sparsity(0, 0), Sparsity(0, 0).is_dense()
    %  0x0
    %  1
    %  >> DM(Sparsity(2, 2), 1)
    %  [[00, 00],
    %   [00, 00]]
    %  
    %
    %See also: dense, is_empty
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ba
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L303
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L78-L83
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SPARSITY(int nrow, int ncol, [int] colind, [int] row, bool order_rows)
    %
    %
    %
    %Construct from compressed column storage vectors.
    %
    %
    %
    %Parameters:
    %    nrow: Number of rows
    %    ncol: Number of columns
    %    colind: Column offsets, length ``ncol+1``, colind[0] == 0, nondecreasing
    %    row: Row index of each nonzero, length colind[ncol], each in [0, nrow), strictly increasing within a column
    %    order_rows: If true, row indices that are not sorted within a column are sorted (duplicates merged) instead of raising an error
    %
    %An invalid colind or an out-of-range row index raises an error. A pattern
    %with colind[ncol] == nrow*ncol is the dense pattern.
    %
    %::
    %
    %  >> sp = Sparsity(3, 2, [0, 2, 3], [0, 2, 1]);
    %  >> DM(sp, 1)
    %  [[1, 00],
    %   [00, 1],
    %   [1, 00]]
    %  >> Sparsity(2, 2, [0, 2, 4], [0, 1, 0, 1]).is_dense()
    %  1
    %  >> try, Sparsity(3, 2, [0, 2, 3], [2, 0, 1]); catch e, disp('not sorted'); end
    %  not sorted
    %  >> Sparsity(3, 2, [0, 2, 3], [2, 0, 1], true).row()
    %  0 2 1
    %  
    %
    %See also: compressed, triplet, get_ccs
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L379
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L92-L97
    %
    %
    %.............
    %
    %
      self@casadi.SharedObject(SwigRef.Null);
      self@casadi.SparsityInterfaceCommon(SwigRef.Null);
      self@casadi.PrintableCommon(SwigRef.Null);
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(194, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(195, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
    function varargout = scalar(varargin)
    %SCALAR Create a 1-by-1 sparsity pattern.
    %
    %  Sparsity = SCALAR(bool dense_scalar)
    %
    %
    %
    %
    %Parameters:
    %    dense_scalar: If true (default), the single entry is a nonzero; if false, the pattern is 1-by-1 with zero nonzeros (a structurally zero scalar)
    %
    %::
    %
    %  >> Sparsity.scalar(), Sparsity.scalar().nnz()
    %  1x1
    %  1
    %  >> Sparsity.scalar(false), Sparsity.scalar(false).nnz()
    %  1x1,0nz
    %  0
    %  >> Sparsity.scalar() == Sparsity.dense(1, 1)
    %  1
    %  
    %
    %See also: dense, is_scalar
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bd
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L454
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L454-L455
    %
    %
     [varargout{1:nargout}] = casadiMEX(79, varargin{:});
    end
    function varargout = dense(varargin)
    %DENSE 
    %
    %  Sparsity = DENSE(int nrow, int ncol)
    %  Sparsity = DENSE([int,int] rc)
    %
    %
    %.......
    %
    %::
    %
    %  DENSE(int nrow, int ncol)
    %
    %
    %
    %Create a dense rectangular sparsity pattern.
    %
    %All nrow*ncol entries are nonzeros, stored column by column. This is the
    %pattern of every matrix created without an explicit sparsity, e.g.
    %SX.sym("x", 2, 3).
    %
    %
    %
    %Parameters:
    %    nrow: Number of rows, nonnegative
    %    ncol: Number of columns, nonnegative; default 1 (a dense column vector)
    %
    %The shape can also be given as a single pair (nrow, ncol).
    %
    %::
    %
    %  >> sp = Sparsity.dense(2, 3);
    %  >> sp, sp.nnz(), sp.is_dense()
    %  2x3
    %  6
    %  1
    %  >> sp.colind(), sp.row()
    %  0 2 4 6
    %  0 1 0 1 0 1
    %  >> Sparsity.dense(3), Sparsity.dense([2, 3])
    %  3x1
    %  2x3
    %  >> Sparsity.dense(0, 3).nnz(), Sparsity.dense(0, 3).is_dense()
    %  0
    %  1
    %  
    %
    %See also: Sparsity(nrow, ncol), scalar, is_dense
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_be
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L520
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1041-L1055
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DENSE([int,int] rc)
    %
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(80, varargin{:});
    end
    function varargout = unit(varargin)
    %UNIT Create the pattern of a unit vector: a column of length n with one nonzero.
    %
    %  Sparsity = UNIT(int n, int el)
    %
    %
    %
    %
    %Parameters:
    %    n: Length of the column vector
    %    el: Row of the nonzero, in [0, n); an index outside this range raises an error
    %
    %::
    %
    %  >> DM(Sparsity.unit(4, 1), 1)
    %  [00, 1, 00, 00]
    %  >> Sparsity.unit(4, 1).row()
    %  1
    %  
    %
    %See also: nonzeros, triplet
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L563
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1134-L1139
    %
    %
     [varargout{1:nargout}] = casadiMEX(81, varargin{:});
    end
    function varargout = upper(varargin)
    %UPPER Create an upper triangular square sparsity pattern.
    %
    %  Sparsity = UPPER(int n)
    %
    %
    %Column j contains the rows 0, ..., j, so the diagonal is included and the
    %pattern has n*(n+1)/2 nonzeros.
    %
    %
    %
    %Parameters:
    %    n: Size of the square pattern, nonnegative
    %
    %::
    %
    %  >> DM(Sparsity.upper(3), 1)
    %  [[1, 1, 1],
    %   [00, 1, 1],
    %   [00, 00, 1]]
    %  >> Sparsity.upper(3).nnz(), Sparsity.upper(3).is_triu()
    %  6
    %  1
    %  
    %
    %See also: lower, triu, is_triu
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L612
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1057-L1076
    %
    %
     [varargout{1:nargout}] = casadiMEX(82, varargin{:});
    end
    function varargout = lower(varargin)
    %LOWER Create a lower triangular square sparsity pattern.
    %
    %  Sparsity = LOWER(int n)
    %
    %
    %Column j contains the rows j, ..., n-1, so the diagonal is included and the
    %pattern has n*(n+1)/2 nonzeros.
    %
    %
    %
    %Parameters:
    %    n: Size of the square pattern, nonnegative
    %
    %::
    %
    %  >> DM(Sparsity.lower(3), 1)
    %  [[1, 00, 00],
    %   [1, 1, 00],
    %   [1, 1, 1]]
    %  >> SX.sym('x', Sparsity.lower(2))
    %  [[x_0, 00],
    %   [x_1, x_2]]
    %  
    %
    %See also: upper, tril, is_tril
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L664
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1078-L1097
    %
    %
     [varargout{1:nargout}] = casadiMEX(83, varargin{:});
    end
    function varargout = diag(varargin)
    %DIAG 
    %
    %  Sparsity = DIAG(int nrow)
    %  Sparsity = DIAG([int,int] rc)
    %  Sparsity = DIAG(int nrow, int ncol)
    %
    %
    %.......
    %
    %::
    %
    %  DIAG(int nrow)
    %
    %
    %
    %Create a diagonal sparsity pattern.
    %
    %The nonzeros are the entries (i, i) for i < min(nrow, ncol); a rectangular
    %diagonal pattern is allowed. The shape can be given as one integer (square),
    %as two integers or as a pair.
    %
    %::
    %
    %  >> DM(Sparsity.diag(3), 1)
    %  [[1, 00, 00],
    %   [00, 1, 00],
    %   [00, 00, 1]]
    %  >> DM(Sparsity.diag(2, 4), 1)
    %  [[1, 00, 00, 00],
    %   [00, 1, 00, 00]]
    %  >> Sparsity.diag([4, 2]).nnz(), Sparsity.diag(0).nnz()
    %  2
    %  0
    %  
    %
    %See also: band, is_diag, get_diag
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bi
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L723
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L723-L723
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DIAG([int,int] rc)
    %  DIAG(int nrow, int ncol)
    %
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(84, varargin{:});
    end
    function varargout = band(varargin)
    %BAND Create a single band in a square sparsity pattern.
    %
    %  Sparsity = BAND(int n, int p)
    %
    %
    %The nonzeros are the entries (i+p, i): band(n, 0) equals diag(n), band(n, 1)
    %is the first subdiagonal and band(n, -1) the first superdiagonal.
    %
    %
    %
    %Parameters:
    %    n: Size of the square pattern
    %    p: Offset of the band from the diagonal, positive below the diagonal and negative above it; |p| must be smaller than ``n``, otherwise an error is raised
    %
    %::
    %
    %  >> DM(Sparsity.band(4, 1), 1)
    %  [[00, 00, 00, 00],
    %   [1, 00, 00, 00],
    %   [00, 1, 00, 00],
    %   [00, 00, 1, 00]]
    %  >> DM(Sparsity.band(4, -2), 1)
    %  [[00, 00, 1, 00],
    %   [00, 00, 00, 1],
    %   [00, 00, 00, 00],
    %   [00, 00, 00, 00]]
    %  >> Sparsity.band(4, 0) == Sparsity.diag(4)
    %  1
    %  
    %
    %See also: banded, diag
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L797
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1099-L1122
    %
    %
     [varargout{1:nargout}] = casadiMEX(85, varargin{:});
    end
    function varargout = banded(varargin)
    %BANDED Create a banded square sparsity pattern.
    %
    %  Sparsity = BANDED(int n, int p)
    %
    %
    %Union of band(n, k) for all k in [-p, p]: banded(n, 0) equals diag(n) and
    %banded(n, 1) is tridiagonal.
    %
    %
    %
    %Parameters:
    %    n: Size of the square pattern
    %    p: Half-bandwidth; ``p`` >= n gives a dense pattern and a negative ``p`` an all-zero pattern
    %
    %::
    %
    %  >> DM(Sparsity.banded(4, 1), 1)
    %  [[1, 1, 00, 00],
    %   [1, 1, 1, 00],
    %   [00, 1, 1, 1],
    %   [00, 00, 1, 1]]
    %  >> [Sparsity.banded(4, 1).bw_upper(), Sparsity.banded(4, 1).bw_lower()]
    %  1 1
    %  
    %
    %See also: band, bw_upper, bw_lower
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L849
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1124-L1132
    %
    %
     [varargout{1:nargout}] = casadiMEX(86, varargin{:});
    end
    function varargout = rowcol(varargin)
    %ROWCOL Create the pattern of a block: all entries (i, j) with i in ``row`` and j in
    %
    %  Sparsity = ROWCOL([int] row, [int] col, int nrow, int ncol)
    %
    %``col``.
    %
    %Every combination of a row index and a column index becomes a nonzero; the
    %block need not be contiguous. Duplicate indices are merged.
    %
    %
    %
    %Parameters:
    %    row: Row indices, each in [0, nrow)
    %    col: Column indices, each in [0, ncol)
    %    nrow: Number of rows of the pattern
    %    ncol: Number of columns of the pattern
    %
    %::
    %
    %  >> DM(Sparsity.rowcol([0, 2], [1, 2], 3, 4), 1)
    %  [[00, 1, 1, 00],
    %   [00, 00, 00, 00],
    %   [00, 1, 1, 00]]
    %  >> Sparsity.rowcol([], [1], 3, 4).nnz()
    %  0
    %  
    %
    %See also: triplet
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bl
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L899
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1141-L1155
    %
    %
     [varargout{1:nargout}] = casadiMEX(87, varargin{:});
    end
    function varargout = triplet(varargin)
    %TRIPLET 
    %
    %  Sparsity = TRIPLET(int nrow, int ncol, [int] row, [int] col)
    %  [Sparsity , [int] OUTPUT] = TRIPLET(int nrow, int ncol, [int] row, [int] col, bool invert_mapping)
    %
    %
    %.......
    %
    %::
    %
    %  TRIPLET(int nrow, int ncol, [int] row, [int] col)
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
    %  TRIPLET(int nrow, int ncol, [int] row, [int] col, bool invert_mapping)
    %
    %
    %
    %Create a sparsity pattern from the (row, col) index of every nonzero.
    %
    %The entries may be given in any order; duplicates are merged. An index out
    %of range or vectors of different length raise an error.
    %
    %
    %
    %Parameters:
    %    nrow: Number of rows
    %    ncol: Number of columns
    %    row: Row index of each entry, in [0, nrow)
    %    col: Column index of each entry, in [0, ncol), same length as ``row``
    %    invert_mapping: Selects the direction of the returned mapping (see below)
    %
    %The overload with ``invert_mapping`` additionally returns a mapping between
    %the given entries and the nonzeros of the result (which are in column-major
    %order). With ``invert_mapping`` false, mapping[k] is the position in the
    %input of nonzero k (length nnz(); for duplicates the first occurrence). With
    %``invert_mapping`` true, mapping[i] is the nonzero index of input entry i
    %(length of the input).
    %
    %::
    %
    %  >> DM(Sparsity.triplet(3, 3, [0, 2, 1], [0, 0, 2]), 1)
    %  [[1, 00, 00],
    %   [00, 00, 1],
    %   [1, 00, 00]]
    %  >> Sparsity.triplet(2, 2, [0, 0, 1], [0, 0, 1]).nnz()
    %  2
    %  >> [sp, mapping] = Sparsity.triplet(3, 3, [2, 0, 1], [1, 0, 0], false); disp(mapping)
    %  1 2 0
    %  >> [sp, mapping] = Sparsity.triplet(3, 3, [2, 0, 1], [1, 0, 0], true); disp(mapping)
    %  2 0 1
    %  >> try, Sparsity.triplet(2, 2, [0, 2], [0, 0]); catch e, disp('out of bounds'); end
    %  out of bounds
    %  
    %
    %See also: get_triplet, rowcol, nonzeros, Sparsity(nrow, ncol, colind, row)
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_bm
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L992
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1157-L1307
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(88, varargin{:});
    end
    function varargout = nonzeros(varargin)
    %NONZEROS Create a sparsity pattern from the flat (column-major) index of every
    %
    %  Sparsity = NONZEROS(int nrow, int ncol, [int] nz, bool ind1)
    %
    %nonzero.
    %
    %Inverse of find(): Sparsity.nonzeros(sp.size1(), sp.size2(), sp.find())
    %equals sp. Duplicates are merged.
    %
    %
    %
    %Parameters:
    %    nrow: Number of rows, must be positive
    %    ncol: Number of columns
    %    nz: Flat indices, each in [0, nrow*ncol); an index out of range raises an error
    %    ind1: If true, the indices are one-based
    %
    %::
    %
    %  >> DM(Sparsity.nonzeros(3, 2, [1, 5]), 1)
    %  [[1, 00],
    %   [00, 1],
    %   [00, 00]]
    %  >> sp = Sparsity.banded(3, 1);
    %  >> Sparsity.nonzeros(3, 3, sp.find()) == sp
    %  1
    %  >> Sparsity.nonzeros(3, 2, [0, 4], false) == Sparsity.nonzeros(3, 2, [1, 5])
    %  1
    %  
    %
    %See also: find, triplet
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23g
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1057
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1315-L1327
    %
    %
     [varargout{1:nargout}] = casadiMEX(89, varargin{:});
    end
    function varargout = compressed(varargin)
    %COMPRESSED Create from the compact single-vector representation of a pattern.
    %
    %  Sparsity = COMPRESSED([int] v, bool order_rows)
    %
    %
    %The vector is laid out as [nrow, ncol, colind (ncol+1 entries), row
    %(colind[ncol] entries)]. This is the format returned by compress() and used
    %by generated C code (casadi_int arrays). When colind[ncol] equals nrow*ncol
    %the row entries may be omitted (a dense pattern). An inconsistent vector
    %raises an error.
    %
    %
    %
    %Parameters:
    %    v: Compact representation
    %    order_rows: If true, unsorted row indices within a column are sorted instead of raising an error
    %
    %::
    %
    %  >> sp = Sparsity.compressed([3, 2, 0, 1, 2, 0, 2]);
    %  >> DM(sp, 1)
    %  [[1, 00],
    %   [00, 00],
    %   [00, 1]]
    %  >> Sparsity.compressed(sp.compress()) == sp
    %  1
    %  >> Sparsity.compressed([2, 2, 0, 2, 4])
    %  2x2
    %  
    %
    %See also: compress, Sparsity(nrow, ncol, colind, row)
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nl
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1119
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1355-L1370
    %
    %
     [varargout{1:nargout}] = casadiMEX(90, varargin{:});
    end
    function varargout = permutation(varargin)
    %PERMUTATION Construct the pattern of a permutation matrix P from a permutation vector p.
    %
    %  Sparsity = PERMUTATION([int] p, bool invert)
    %
    %
    %P is square with one nonzero per row and column, placed such that
    %multiplying a column vector v from the left gives the same result as
    %indexing it: P @ v == v[p]. The inverse of a permutation matrix is its
    %transpose, so ``invert`` true returns the transpose pattern, for which P @ v
    %puts v[i] at position p[i].
    %
    %
    %
    %Parameters:
    %    p: Permutation vector: every integer in [0, len(p)) exactly once; anything else raises an error
    %    invert: If true, build the inverse (transposed) permutation
    %
    %::
    %
    %  >> P = Sparsity.permutation([2, 0, 1]);
    %  >> DM(P, 1)
    %  [[00, 00, 1],
    %   [1, 00, 00],
    %   [00, 1, 00]]
    %  >> DM(P, 1) * DM([10; 20; 30])
    %  [30, 10, 20]
    %  >> DM(Sparsity.permutation([2, 0, 1], true), 1) * DM([10; 20; 30])
    %  [20, 30, 10]
    %  >> Sparsity.permutation([2, 0, 1], true) == P.T
    %  1
    %  >> try, Sparsity.permutation([0, 0, 1]); catch e, disp('not a permutation'); end
    %  not a permutation
    %  
    %
    %See also: permutation_vector, is_permutation, pmult
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_244
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L1200
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L1396-L1405
    %
    %
     [varargout{1:nargout}] = casadiMEX(91, varargin{:});
    end
    function varargout = from_file(varargin)
    %FROM_FILE Read a pattern from a file written by to_file (Matrix Market pattern format)
    %
    %  Sparsity = FROM_FILE(char filename, char format_hint)
    %
    %
    %
    %
    %Parameters:
    %    filename: Path of the file to read; a missing file raises an error
    %    format_hint: Format name, e.g. "mtx", when the extension does not tell
    %
    %
    %
    %See also: to_file
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nt
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2008
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L2021-L2056
    %
    %
     [varargout{1:nargout}] = casadiMEX(115, varargin{:});
    end
    function varargout = deserialize(varargin)
    %DESERIALIZE Deserialize.
    %
    %  Sparsity = DESERIALIZE(std::istream & stream)
    %  Sparsity = DESERIALIZE(casadi::DeserializingStream & s)
    %  Sparsity = DESERIALIZE(char s)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_c6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2082
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L2093-L2101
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
    %Build a Sparsity from a serialized stream.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_c3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2065
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L2080-L2083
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
    %Deserialize.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_c6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2082
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L2093-L2101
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
    %Build a Sparsity from a string produced by serialize()
    %
    %
    %
    %See also: serialize
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_c4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L2072
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L2109-L2113
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(117, varargin{:});
    end
    function varargout = type_name(varargin)
    %TYPE_NAME Readable name of the public class.
    %
    %  char = TYPE_NAME()
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5925
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5925-L5925
    %
    %
     [varargout{1:nargout}] = casadiMEX(189, varargin{:});
    end
    function varargout = test_cast(varargin)
    %TEST_CAST Check if a particular cast is allowed.
    %
    %  bool = TEST_CAST(casadi::SharedObjectInternal const * ptr)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L5967
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L120-L122
    %
    %
     [varargout{1:nargout}] = casadiMEX(191, varargin{:});
    end
    function varargout = kkt(varargin)
    %KKT Pattern of a KKT system [H + I1, J'; J, I2].
    %
    %  Sparsity = KKT(Sparsity H, Sparsity J, bool with_x_diag, bool with_lam_g_diag)
    %
    %
    %Block pattern of the KKT matrix of an NLP with Hessian ``H`` (square,
    %n-by-n) and constraint Jacobian ``J`` (m-by-n), where I1 and I2 are the
    %n-by-n and m-by-m diagonal patterns that are included on request. Shape
    %(n+m)-by-(n+m).
    %
    %
    %
    %Parameters:
    %    H: Hessian pattern, must be square
    %    J: Jacobian pattern, its number of columns must equal the size of ``H``
    %    with_x_diag: Add the diagonal to the H block
    %    with_lam_g_diag: Make the lower right block diagonal instead of all-zero
    %
    %::
    %
    %  >> DM(Sparsity.kkt(Sparsity.diag(2), Sparsity.dense(1, 2)), 1)
    %  [[1, 00, 1],
    %   [00, 1, 1],
    %   [1, 1, 1]]
    %  >> DM(Sparsity.kkt(Sparsity(2, 2), Sparsity.dense(1, 2), false, false), 1)
    %  [[00, 00, 1],
    %   [00, 00, 1],
    %   [1, 1, 00]]
    %  >> J = Sparsity.dense(1, 3);
    %  >> try, Sparsity.kkt(Sparsity.diag(2), J); catch e, disp('dimension mismatch'); end
    %  dimension mismatch
    %  
    %
    %See also: blockcat
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_dk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.hpp#L6038
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity.cpp#L2058-L2073
    %
    %
     [varargout{1:nargout}] = casadiMEX(192, varargin{:});
    end

     function obj = loadobj(s)
        try
          if isstruct(s)
             obj = casadi.Sparsity.deserialize(s.serialization);
          else
             obj = s;
          end
        catch exception
            warning(['Serializing of CasADi Sparsity failed:' getReport(exception) ]);
            s = struct;
        end
     end
    end
end
