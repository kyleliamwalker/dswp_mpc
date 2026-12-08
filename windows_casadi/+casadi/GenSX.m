classdef  GenSX < casadi.GenericMatrixCommon & casadi.SparsityInterfaceCommon & SwigRef
    %GENSX 
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function varargout = nnz(self,varargin)
    %NNZ Get the number of structural nonzeros.
    %
    %  int = NNZ(self)
    %
    %
    %Counts the entries present in the sparsity pattern. Entries that are stored
    %but numerically zero still count; structural zeros (not stored) do not. For
    %a dense matrix this equals numel().
    %
    %::
    %
    %  >> fprintf('%d %d %d\\n', DM.eye(3).nnz(), DM.ones(3, 3).nnz(), DM(3, 3).nnz())
    %  3 9 0
    %  >> DM([1 0; 0 2]).nnz()
    %  4
    %  >> MX.sym('x', 2, 0).nnz()
    %  0
    %  
    %
    %See also: numel, nnz_lower, nnz_upper, nnz_diag, sparsity
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1an
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L123
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5229-L5231
    %
    %
      [varargout{1:nargout}] = casadiMEX(316, self, varargin{:});
    end
    function varargout = nnz_lower(self,varargin)
    %NNZ_LOWER Get the number of structural nonzeros on or below the diagonal.
    %
    %  int = NNZ_LOWER(self)
    %
    %
    %::
    %
    %  >> A = DM.ones(3, 3); I = DM.eye(3); B = DM.ones(2, 3);
    %  >> fprintf('%d %d %d\\n', A.nnz_lower(), I.nnz_lower(), B.nnz_lower())
    %  6 3 3
    %  
    %
    %See also: nnz, nnz_upper, nnz_diag
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ao
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L153
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5234-L5236
    %
    %
      [varargout{1:nargout}] = casadiMEX(317, self, varargin{:});
    end
    function varargout = nnz_upper(self,varargin)
    %NNZ_UPPER Get the number of structural nonzeros on or above the diagonal.
    %
    %  int = NNZ_UPPER(self)
    %
    %
    %::
    %
    %  >> A = DM.ones(3, 3); I = DM.eye(3); B = DM.ones(2, 3);
    %  >> fprintf('%d %d %d\\n', A.nnz_upper(), I.nnz_upper(), B.nnz_upper())
    %  6 3 5
    %  
    %
    %See also: nnz, nnz_lower, nnz_diag
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ap
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L183
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5239-L5241
    %
    %
      [varargout{1:nargout}] = casadiMEX(318, self, varargin{:});
    end
    function varargout = nnz_diag(self,varargin)
    %NNZ_DIAG Get the number of structural nonzeros on the diagonal.
    %
    %  int = NNZ_DIAG(self)
    %
    %
    %Also defined for non-square matrices.
    %
    %::
    %
    %  >> A = DM.ones(3, 3); I = DM.eye(3); B = DM.ones(2, 3);
    %  >> fprintf('%d %d %d\\n', A.nnz_diag(), I.nnz_diag(), B.nnz_diag())
    %  3 3 2
    %  
    %
    %See also: nnz, nnz_lower, nnz_upper
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1aq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L215
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5244-L5246
    %
    %
      [varargout{1:nargout}] = casadiMEX(319, self, varargin{:});
    end
    function varargout = numel(self,varargin)
    %NUMEL Get the number of elements, size1()*size2()
    %
    %  int = NUMEL(self)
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
      [varargout{1:nargout}] = casadiMEX(320, self, varargin{:});
    end
    function varargout = size1(self,varargin)
    %SIZE1 Get the first dimension (i.e. number of rows)
    %
    %  int = SIZE1(self)
    %
    %
    %::
    %
    %  >> x = MX.sym('x', 2, 3);
    %  >> fprintf('%d %d\\n', x.size1(), x.size2())
    %  2 3
    %  
    %
    %See also: size2, size, rows
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1as
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L278
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5254-L5256
    %
    %
      [varargout{1:nargout}] = casadiMEX(321, self, varargin{:});
    end
    function varargout = rows(self,varargin)
    %ROWS Get the number of rows, Octave-style syntax (same as size1())
    %
    %  int = ROWS(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1at
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L283
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L283-L283
    %
    %
      [varargout{1:nargout}] = casadiMEX(322, self, varargin{:});
    end
    function varargout = size2(self,varargin)
    %SIZE2 Get the second dimension (i.e. number of columns)
    %
    %  int = SIZE2(self)
    %
    %
    %
    %
    %See also: size1, size, columns
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1au
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L290
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5259-L5261
    %
    %
      [varargout{1:nargout}] = casadiMEX(323, self, varargin{:});
    end
    function varargout = columns(self,varargin)
    %COLUMNS Get the number of columns, Octave-style syntax (same as size2())
    %
    %  int = COLUMNS(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1av
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L295
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L295-L295
    %
    %
      [varargout{1:nargout}] = casadiMEX(324, self, varargin{:});
    end
    function varargout = dim(self,varargin)
    %DIM Get string representation of dimensions.
    %
    %  char = DIM(self, bool with_nz)
    %
    %
    %The representation is e.g. "4x5" or, with ``with_nz`` true, "4x5,10nz".
    %
    %::
    %
    %  >> fprintf('%s %s %s\\n', DM.eye(3).dim(), DM.eye(3).dim(true), DM.ones(3, 3).dim(true))
    %  3x3 3x3,3nz 3x3,9nz
    %  
    %
    %See also: size, nnz
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1aw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L325
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5274-L5276
    %
    %
      [varargout{1:nargout}] = casadiMEX(325, self, varargin{:});
    end
    function varargout = size(self,varargin)
    %SIZE Get the size along a particular dimension.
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
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ay
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L366
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5269-L5271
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
    %Get the shape as a pair (number of rows, number of columns)
    %
    %::
    %
    %  >> x = MX.sym('x', 2, 3);
    %  >> size(x)
    %  2 3
    %  >> fprintf('%d %d\\n', size(x, 1), size(x, 2))
    %  2 3
    %  
    %
    %See also: size1, size2, numel, dim
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ax
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L358
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5264-L5266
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
    %Get the size along a particular dimension.
    %
    %
    %
    %Parameters:
    %    axis: 1 for the number of rows, 2 for the number of columns; any other value raises an error
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ay
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L366
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5269-L5271
    %
    %
    %.............
    %
    %
      out = casadiMEX(326, self, varargin{:});
      if nargout<=1
        varargout{1}=out;
      else
        nargoutchk(length(out),length(out))
        for i=1:nargout
          varargout{i} = out(i);
        end
      end
    end
    function varargout = is_empty(self,varargin)
    %IS_EMPTY Check if the matrix is empty, i.e. if one of the dimensions is zero.
    %
    %  bool = IS_EMPTY(self, bool both)
    %
    %
    %With ``both`` true, only a 0-by-0 matrix counts as empty.
    %
    %::
    %
    %  >> E = DM(0, 3);
    %  >> fprintf('%d %d %d\\n', E.is_empty(), E.is_empty(true), DM(0, 0).is_empty(true))
    %  1 0 1
    %  >> DM(1, 1).is_empty()
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1az
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L402
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L402-L402
    %
    %
      [varargout{1:nargout}] = casadiMEX(327, self, varargin{:});
    end
    function varargout = is_dense(self,varargin)
    %IS_DENSE Check if the matrix is dense, i.e. nnz() equals numel()
    %
    %  bool = IS_DENSE(self)
    %
    %
    %Based on the sparsity pattern only: stored numerical zeros still count as
    %nonzeros. Empty matrices are dense.
    %
    %::
    %
    %  >> Z = DM.zeros(2, 2);
    %  >> fprintf('%d %d %d\\n', Z.is_dense(), DM(2, 2).is_dense(), DM(0, 3).is_dense())
    %  1 0 1
    %  
    %
    %See also: nnz, numel, densify
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1b0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L434
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L434-L434
    %
    %
      [varargout{1:nargout}] = casadiMEX(328, self, varargin{:});
    end
    function varargout = is_scalar(self,varargin)
    %IS_SCALAR Check if the matrix is scalar, i.e. 1-by-1.
    %
    %  bool = IS_SCALAR(self, bool scalar_and_dense)
    %
    %
    %
    %
    %Parameters:
    %    scalar_and_dense: When true, a 1-by-1 matrix with a structural zero does not count
    %
    %::
    %
    %  >> x = SX.sym('x', Sparsity(1, 1));
    %  >> fprintf('%d %d %d\\n', x.is_scalar(), x.is_scalar(true), SX.sym('y').is_scalar(true))
    %  1 0 1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1b1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L465
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5279-L5281
    %
    %
      [varargout{1:nargout}] = casadiMEX(329, self, varargin{:});
    end
    function varargout = is_square(self,varargin)
    %IS_SQUARE Check if the matrix is square, i.e. size1() equals size2()
    %
    %  bool = IS_SQUARE(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1b2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L470
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L470-L470
    %
    %
      [varargout{1:nargout}] = casadiMEX(330, self, varargin{:});
    end
    function varargout = is_vector(self,varargin)
    %IS_VECTOR Check if the matrix is a row or column vector.
    %
    %  bool = IS_VECTOR(self)
    %
    %
    %True when size1() or size2() is one, so scalars and n-by-1 or 1-by-n empties
    %count. A 0-by-0 matrix does not.
    %
    %::
    %
    %  >> fprintf('%d %d %d\\n', DM(3, 1).is_vector(), DM(1, 3).is_vector(), DM(1, 1).is_vector())
    %  1 1 1
    %  >> fprintf('%d %d %d\\n', DM(3, 3).is_vector(), DM(0, 1).is_vector(), DM(0, 0).is_vector())
    %  0 1 0
    %  
    %
    %See also: is_row, is_column
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1b3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L507
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L507-L507
    %
    %
      [varargout{1:nargout}] = casadiMEX(331, self, varargin{:});
    end
    function varargout = is_row(self,varargin)
    %IS_ROW Check if the matrix is a row vector (i.e. size1()==1)
    %
    %  bool = IS_ROW(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1b4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L512
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L512-L512
    %
    %
      [varargout{1:nargout}] = casadiMEX(332, self, varargin{:});
    end
    function varargout = is_column(self,varargin)
    %IS_COLUMN Check if the matrix is a column vector (i.e. size2()==1)
    %
    %  bool = IS_COLUMN(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1b5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L517
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L517-L517
    %
    %
      [varargout{1:nargout}] = casadiMEX(333, self, varargin{:});
    end
    function varargout = is_triu(self,varargin)
    %IS_TRIU Check if the matrix is upper triangular.
    %
    %  bool = IS_TRIU(self)
    %
    %
    %Decided on the sparsity pattern alone: all structural nonzeros must lie on
    %or above the diagonal. A dense matrix with numerical zeros below the
    %diagonal is not upper triangular. Also defined for non- square matrices.
    %
    %::
    %
    %  >> U = DM(Sparsity.upper(3), 1);
    %  >> fprintf('%d %d %d\\n', U.is_triu(), DM.zeros(2, 2).is_triu(), DM(2, 2).is_triu())
    %  1 0 1
    %  
    %
    %See also: is_tril, triu, triu2symm
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1b6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L551
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L551-L551
    %
    %
      [varargout{1:nargout}] = casadiMEX(334, self, varargin{:});
    end
    function varargout = is_tril(self,varargin)
    %IS_TRIL Check if the matrix is lower triangular.
    %
    %  bool = IS_TRIL(self)
    %
    %
    %Decided on the sparsity pattern alone, see is_triu.
    %
    %
    %
    %See also: is_triu, tril, tril2symm
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1b7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L560
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L560-L560
    %
    %
      [varargout{1:nargout}] = casadiMEX(335, self, varargin{:});
    end
    function varargout = row(self,varargin)
    %ROW 
    %
    %  [int] = ROW(self)
    %  int = ROW(self, int el)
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
    %Get the sparsity pattern. See the Sparsity class for details.
    %
    %The pattern is stored in compressed column format: colind has size2()+1
    %entries, the nonzeros of column j are the entries colind(j) up to
    %colind(j+1) (exclusive), and row(el) is the row index of nonzero ``el``.
    %Without argument, the full vectors are returned. Out-of-range indices raise
    %an error.
    %
    %::
    %
    %  >> x = DM(Sparsity.diag(2), [5; 6]);
    %  >> x.row(), x.colind()
    %  0 1
    %  0 1 2
    %  >> fprintf('%d %d\\n', x.row(1), x.colind(2))
    %  1 2
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1b8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L602
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L602-L602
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
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(336, self, varargin{:});
    end
    function varargout = colind(self,varargin)
    %COLIND 
    %
    %  [int] = COLIND(self)
    %  int = COLIND(self, int col)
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
    %Get the sparsity pattern. See the Sparsity class for details.
    %
    %The pattern is stored in compressed column format: colind has size2()+1
    %entries, the nonzeros of column j are the entries colind(j) up to
    %colind(j+1) (exclusive), and row(el) is the row index of nonzero ``el``.
    %Without argument, the full vectors are returned. Out-of-range indices raise
    %an error.
    %
    %::
    %
    %  >> x = DM(Sparsity.diag(2), [5; 6]);
    %  >> x.row(), x.colind()
    %  0 1
    %  0 1 2
    %  >> fprintf('%d %d\\n', x.row(1), x.colind(2))
    %  1 2
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1b8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L603
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L603-L603
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  COLIND(self, int col)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(337, self, varargin{:});
    end
    function varargout = sparsity(self,varargin)
    %SPARSITY Get the sparsity pattern.
    %
    %  Sparsity = SPARSITY(self)
    %
    %
    %::
    %
    %  >> DM.eye(2).sparsity()
    %  2x2,2nz
    %  >> DM.eye(2).sparsity() == Sparsity.diag(2)
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1b9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L642
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5224-L5226
    %
    %
      [varargout{1:nargout}] = casadiMEX(338, self, varargin{:});
    end
    function self = GenSX(varargin)
    %GENSX 
    %
    %  new_obj = GENSX()
    %
    %
      self@casadi.GenericMatrixCommon(SwigRef.Null);
      self@casadi.SparsityInterfaceCommon(SwigRef.Null);
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(342, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(343, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
    function varargout = sym(varargin)
    %SYM Create a list of length r of lists of length p of nrow-by-ncol symbolic
    %
    %  SX = SYM(char name, int nrow, int ncol)
    %  SX = SYM(char name, [int,int] rc)
    %  SX = SYM(char name, Sparsity sp)
    %  {SX} = SYM(char name, Sparsity sp, int p)
    %  {SX} = SYM(char name, int nrow, int ncol, int p)
    %  {{SX}} = SYM(char name, Sparsity sp, int p, int r)
    %  {{SX}} = SYM(char name, int nrow, int ncol, int p, int r)
    %
    %primitives.
    %
    %::
    %
    %  >> v = MX.sym('x', 1, 1, 2, 2);
    %  >> numel(v), v{1}{2}, v{2}{1}
    %  2
    %  x_01
    %  x_10
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1dg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5107
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5107-L5109
    %
    %
    %.......
    %
    %::
    %
    %  SYM(char name, int nrow, int ncol)
    %
    %
    %
    %Create an nrow-by-ncol symbolic primitive.
    %
    %Creates a new, dense symbol; two symbols with the same name are still
    %different symbols. For SX each entry is a separate scalar symbol named
    %name_k (k the column-major index), while an MX symbol is a single node with
    %the given name. Only SX and MX have symbols; DM.sym raises an error.
    %
    %
    %
    %Parameters:
    %    name: Name used for printing. For SX, a name of the form "[a,b,c]" assigns individual names to the numel() entries.
    %    nrow: Number of rows, default 1
    %    ncol: Number of columns, default 1
    %
    %::
    %
    %  >> SX.sym('x'), MX.sym('x', 2, 3).dim()
    %  x
    %  2x3
    %  >> SX.sym('x', 2, 2)
    %  [[x_0, x_2],
    %   [x_1, x_3]]
    %  >> SX.sym('[a,b,c]', 3)
    %  [a, b, c]
    %  >> is_equal(SX.sym('x'), SX.sym('x'))
    %  0
    %  
    %
    %See also: symvar, zeros, ones
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1da
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4948
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4948-L4950
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SYM(char name, [int,int] rc)
    %
    %
    %
    %Construct a symbolic primitive with given dimensions, as a pair (nrow, ncol)
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1db
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4955
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4955-L4957
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SYM(char name, Sparsity sp)
    %
    %
    %
    %Create symbolic primitive with a given sparsity pattern.
    %
    %Only the structural nonzeros of ``sp`` become symbolic entries; for SX they
    %are numbered by nonzero index.
    %
    %::
    %
    %  >> SX.sym('p', Sparsity.diag(2))
    %  [[p_0, 00],
    %   [00, p_1]]
    %  >> MX.sym('p', Sparsity.diag(2)).dim(true)
    %  2x2,2nz
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1dc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4997
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4997-L4999
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SYM(char name, Sparsity sp, int p)
    %
    %
    %
    %Create a list of length p of symbolic primitives with a given sparsity.
    %
    %The k-th symbol is named name followed by k (no separator).
    %
    %::
    %
    %  >> v = MX.sym('x', Sparsity.dense(2, 1), 3);
    %  >> numel(v), v{1}, v{3}
    %  3
    %  x0
    %  x2
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1dd
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5033
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5286-L5296
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SYM(char name, int nrow, int ncol, int p)
    %
    %
    %
    %Create a list of length p of nrow-by-ncol symbolic primitives.
    %
    %::
    %
    %  >> v = SX.sym('x', 1, 1, 2);
    %  >> v{1}, v{2}
    %  x0
    %  x1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1de
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5063
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5063-L5066
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SYM(char name, Sparsity sp, int p, int r)
    %
    %
    %
    %Create a list of length r of lists of length p of symbolic primitives.
    %
    %with given sparsity. The symbol at outer index i and inner index k is named
    %name_ik.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1df
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5075
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5299-L5309
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SYM(char name, int nrow, int ncol, int p, int r)
    %
    %
    %
    %Create a list of length r of lists of length p of nrow-by-ncol symbolic
    %primitives.
    %
    %::
    %
    %  >> v = MX.sym('x', 1, 1, 2, 2);
    %  >> numel(v), v{1}{2}, v{2}{1}
    %  2
    %  x_01
    %  x_10
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1dg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5107
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5107-L5109
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(339, varargin{:});
    end
    function varargout = zeros(varargin)
    %ZEROS 
    %
    %  SX = ZEROS(int nrow, int ncol)
    %  SX = ZEROS([int,int] rc)
    %  SX = ZEROS(Sparsity sp)
    %
    %
    %.......
    %
    %::
    %
    %  ZEROS(int nrow, int ncol)
    %
    %
    %
    %Create a dense matrix or a matrix with specified sparsity with all entries
    %zero.
    %
    %zeros(nrow, ncol) stores nrow*ncol numerical zeros; zeros(sp) stores a zero
    %at every structural nonzero of ``sp``. To get structural zeros instead,
    %construct from a shape, e.g. DM(2, 2).
    %
    %::
    %
    %  >> Z = DM.zeros(Sparsity.diag(2));
    %  >> fprintf('%d %d %d\\n', DM.zeros(2, 2).nnz(), Z.nnz(), DM(2, 2).nnz())
    %  4 2 0
    %  >> MX.zeros(2, 3)
    %  zeros(2x3)
    %  
    %
    %See also: ones, Sparsity
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1dh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5151
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5151-L5153
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  ZEROS([int,int] rc)
    %  ZEROS(Sparsity sp)
    %
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(340, varargin{:});
    end
    function varargout = ones(varargin)
    %ONES 
    %
    %  SX = ONES(int nrow, int ncol)
    %  SX = ONES([int,int] rc)
    %  SX = ONES(Sparsity sp)
    %
    %
    %.......
    %
    %::
    %
    %  ONES(int nrow, int ncol)
    %
    %
    %
    %Create a dense matrix or a matrix with specified sparsity with all entries
    %one.
    %
    %ones(sp) sets every structural nonzero of ``sp`` to one; other entries stay
    %structurally zero.
    %
    %::
    %
    %  >> DM.ones(2, 3)
    %  [[1, 1, 1],
    %   [1, 1, 1]]
    %  >> DM.ones(Sparsity.diag(2))
    %  [[1, 00],
    %   [00, 1]]
    %  
    %
    %See also: zeros, Sparsity
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1di
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5206
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L5206-L5208
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  ONES([int,int] rc)
    %  ONES(Sparsity sp)
    %
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(341, varargin{:});
    end
  end
end
