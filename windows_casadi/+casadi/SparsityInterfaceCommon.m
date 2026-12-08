classdef  SparsityInterfaceCommon < handle
    %SPARSITYINTERFACECOMMON Sparsity interface class.
    %
    %   = SPARSITYINTERFACECOMMON()
    %
    %
    %This is a common base class for GenericMatrix (i.e. MX and Matrix<>) and
    %Sparsity, introducing a uniform syntax and implementing common functionality
    %using the curiously recurring template pattern (CRTP) idiom.
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3d
    %
    %
    %
  methods
    function varargout = horzcat(varargin)
    %HORZCAT Concatenate a list of matrices horizontally.
    %
    %  Sparsity = HORZCAT({Sparsity} v)
    %  DM = HORZCAT({DM} v)
    %  SX = HORZCAT({SX} v)
    %  MX = HORZCAT({MX} v)
    %
    %
    %Places the matrices side by side, in order: the result has the row count of
    %the inputs and a column count equal to the sum of the column counts. All
    %inputs must have the same number of rows; a 0-by-0 matrix is ignored. The
    %result is of the type of the arguments, numeric arguments are converted to
    %the symbolic type (DM mixes with SX or MX, but SX and MX cannot be mixed).
    %The sparsity pattern of each block is preserved. With no arguments the
    %result is a 1-by-0 matrix.
    %
    %Alternative terminology: horizontal stack, hstack, horizontal append, [a b].
    %Inverse of horzsplit: horzcat(horzsplit(x, ...)) == x.
    %
    %
    %
    %Parameters:
    %    v: List of matrices with matching row count
    %
    %
    %
    %Returns:
    %    Matrix with the blocks of ``v`` side by side
    %
    %::
    %
    %  >> [DM([1; 2]), DM([3; 4]), DM([5; 6])]
    %  [[1, 3, 5],
    %   [2, 4, 6]]
    %  >> horzcat(SX.sym('x', 2), DM.ones(2, 1))
    %  @1=1,
    %  [[x_0, @1],
    %   [x_1, @1]]
    %  >> [MX.sym('x', 2, 2), MX.sym('y', 2, 0)]
    %  x
    %  >> size([DM(2, 3), DM(0, 0)])
    %  2 3
    %  >> try, [DM.ones(2, 2), DM.ones(3, 1)]; catch e, disp(e.message); end
    %  ...Mismatching number of rows
    %  
    %
    %See also: vertcat, diagcat, veccat, horzsplit
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3e
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L171
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L171-L173
    %
    %
     [varargout{1:nargout}] = casadiMEX(50, varargin);
    end
    function varargout = vertcat(varargin)
    %VERTCAT Concatenate a list of matrices vertically.
    %
    %  Sparsity = VERTCAT({Sparsity} v)
    %  DM = VERTCAT({DM} v)
    %  SX = VERTCAT({SX} v)
    %  MX = VERTCAT({MX} v)
    %
    %
    %Stacks the matrices on top of each other, in order: the result has the
    %column count of the inputs and a row count equal to the sum of the row
    %counts. All inputs must have the same number of columns; a 0-by-0 matrix is
    %ignored. Type and sparsity rules are those of horzcat. With no arguments the
    %result is a 0-by-1 matrix.
    %
    %Column vectors stack cheaply; for MX, stacking matrices with more than one
    %column is rewritten as a horizontal concatenation of the transposes.
    %
    %Alternative terminology: vertical stack, vstack, vertical append, [a;b].
    %Inverse of vertsplit: vertcat(vertsplit(x, ...)) == x.
    %
    %
    %
    %Parameters:
    %    v: List of matrices with matching column count
    %
    %
    %
    %Returns:
    %    Matrix with the blocks of ``v`` stacked vertically
    %
    %::
    %
    %  >> [SX.sym('x', 2); 3]
    %  [x_0, x_1, 3]
    %  >> vertcat(DM([1 2]), DM.eye(2))
    %  [[1, 2],
    %   [1, 00],
    %   [00, 1]]
    %  >> [MX.sym('a', 2, 3); MX.sym('b', 1, 3)]
    %  horzcat(a', b')'
    %  >> try, [MX.sym('a', 2, 2); MX.sym('b', 2, 3)]; catch e, disp(e.message); end
    %  ...vertcat dimension mismatch...
    %  
    %
    %See also: horzcat, diagcat, veccat, vertsplit
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3f
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L249
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L249-L251
    %
    %
     [varargout{1:nargout}] = casadiMEX(51, varargin);
    end
    function varargout = horzsplit(varargin)
    %HORZSPLIT Split a matrix horizontally into groups of columns.
    %
    %  {Sparsity} = HORZSPLIT(Sparsity v, int incr)
    %  {DM} = HORZSPLIT(DM v, int incr)
    %  {SX} = HORZSPLIT(SX v, int incr)
    %  {MX} = HORZSPLIT(MX v, int incr)
    %  {Sparsity} = HORZSPLIT(Sparsity v, [int] offset)
    %  {DM} = HORZSPLIT(DM v, [int] offset)
    %  {SX} = HORZSPLIT(SX v, [int] offset)
    %  {MX} = HORZSPLIT(MX v, [int] offset)
    %
    %
    %Returns the column blocks ``x``[:, offset[i]:offset[i+1]], in order. The
    %offsets must start at 0, be non-decreasing and end at the number of columns
    %of ``x``, otherwise an error is raised. Two equal consecutive offsets give
    %an empty block. Each block carries the corresponding part of the sparsity
    %pattern. Inverse of horzcat: horzcat(horzsplit(x, offset)) == x.
    %
    %
    %
    %Parameters:
    %    x: Matrix (or Sparsity) to split; any shape
    %    offset: Start column of every block followed by the column count of ``x``
    %
    %
    %
    %Returns:
    %    List of matrices of the same type as ``x``, one per block
    %
    %::
    %
    %  >> x = DM([1 2 3 4 5; 6 7 8 9 10]);
    %  >> v = horzsplit(x, [0, 2, 5]); disp(numel(v)), disp(v{1}), disp(v{2})
    %  2
    %  [[1, 2],
    %   [6, 7]]
    %  [[3, 4, 5],
    %   [8, 9, 10]]
    %  >> v = horzsplit(x, [0, 0, 5]); disp(size(v{1}))
    %  2 0
    %  >> try, horzsplit(x, [0, 2]); catch e, disp(e.message); end
    %  ...must start at 0, be nondecreasing and end at 5...
    %  
    %
    %See also: horzsplit_n, vertsplit, offset
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3g
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L328
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L328-L330
    %
    %
     [varargout{1:nargout}] = casadiMEX(52, varargin{:});
    end
    function varargout = horzsplit_n(varargin)
    %HORZSPLIT_N Split a matrix horizontally into a given number of equal groups of columns.
    %
    %  {Sparsity} = HORZSPLIT_N(Sparsity v, int n)
    %  {DM} = HORZSPLIT_N(DM v, int n)
    %  {SX} = HORZSPLIT_N(SX v, int n)
    %  {MX} = HORZSPLIT_N(MX v, int n)
    %
    %
    %Returns ``n`` column blocks of equal width, in order. An error is raised
    %when the column count of ``x`` is not a multiple of ``n`` or ``n`` is
    %negative. A matrix without columns gives ``n`` copies of itself. Inverse of
    %horzcat: horzcat(horzsplit_n(x, n)) == x.
    %
    %
    %
    %Parameters:
    %    x: Matrix (or Sparsity) to split; any shape
    %    n: Number of blocks
    %
    %
    %
    %Returns:
    %    List of ``n`` matrices of the same type as ``x``
    %
    %::
    %
    %  >> v = horzsplit_n(DM([1 2 3 4]), 2); disp(v{1}), disp(v{2})
    %  [[1, 2]]
    %  [[3, 4]]
    %  >> v = horzsplit_n(DM(2, 0), 3); disp(numel(v)), disp(size(v{1}))
    %  3
    %  2 0
    %  >> try, horzsplit_n(DM([1 2 3]), 2); catch e, disp(e.message); end
    %  ...must be a multiple of n...
    %  
    %
    %See also: horzsplit, vertsplit_n
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_277
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L472
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L472-L474
    %
    %
     [varargout{1:nargout}] = casadiMEX(53, varargin{:});
    end
    function varargout = offset(varargin)
    %OFFSET Get the block offsets of a list of matrices.
    %
    %  [int] = OFFSET({Sparsity} v, bool vert)
    %  [int] = OFFSET({DM} v, bool vert)
    %  [int] = OFFSET({SX} v, bool vert)
    %  [int] = OFFSET({MX} v, bool vert)
    %
    %
    %Returns the cumulative row counts (or column counts when ``vert`` is false)
    %of the matrices in ``v``, starting with 0. The result has one entry more
    %than ``v`` and is the offset list that vertsplit (or horzsplit) needs to
    %undo a vertcat (or horzcat) of ``v``.
    %
    %
    %
    %Parameters:
    %    v: List of matrices (or Sparsity patterns)
    %    vert: True for row offsets, false for column offsets
    %
    %
    %
    %Returns:
    %    List of offsets of length len(v)+1
    %
    %See also: vertsplit, horzsplit
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3j
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L583
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L583-L585
    %
    %
     [varargout{1:nargout}] = casadiMEX(54, varargin{:});
    end
    function varargout = vertsplit(varargin)
    %VERTSPLIT Split a matrix vertically into groups of rows.
    %
    %  {Sparsity} = VERTSPLIT(Sparsity v, int incr)
    %  {DM} = VERTSPLIT(DM v, int incr)
    %  {SX} = VERTSPLIT(SX v, int incr)
    %  {MX} = VERTSPLIT(MX v, int incr)
    %  {Sparsity} = VERTSPLIT(Sparsity v, [int] offset)
    %  {DM} = VERTSPLIT(DM v, [int] offset)
    %  {SX} = VERTSPLIT(SX v, [int] offset)
    %  {MX} = VERTSPLIT(MX v, [int] offset)
    %
    %
    %Returns the row blocks ``x``[offset[i]:offset[i+1], :], in order. The
    %offsets must start at 0, be non-decreasing and end at the number of rows of
    %``x``, otherwise an error is raised. Each block carries the corresponding
    %part of the sparsity pattern. The offsets of a list of matrices that were
    %stacked with vertcat can be recovered with offset. Inverse of vertcat:
    %vertcat(vertsplit(x, offset)) == x.
    %
    %
    %
    %Parameters:
    %    x: Matrix (or Sparsity) to split; any shape
    %    offset: Start row of every block followed by the row count of ``x``
    %
    %
    %
    %Returns:
    %    List of matrices of the same type as ``x``, one per block
    %
    %::
    %
    %  >> x = SX.sym('x', 5);
    %  >> v = vertsplit(x, [0, 2, 5]); disp(numel(v)), disp(v{1}), disp(v{2})
    %  2
    %  [x_0, x_1]
    %  [x_2, x_3, x_4]
    %  >> v = vertsplit(DM([1 2; 3 4]), [0, 1, 2]); disp(v{1}), disp(v{2})
    %  [[1, 2]]
    %  [[3, 4]]
    %  
    %
    %See also: vertsplit_n, horzsplit, offset
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3i
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L537
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L537-L539
    %
    %
     [varargout{1:nargout}] = casadiMEX(55, varargin{:});
    end
    function varargout = vertsplit_n(varargin)
    %VERTSPLIT_N Split a matrix vertically into a given number of equal groups of rows.
    %
    %  {Sparsity} = VERTSPLIT_N(Sparsity v, int n)
    %  {DM} = VERTSPLIT_N(DM v, int n)
    %  {SX} = VERTSPLIT_N(SX v, int n)
    %  {MX} = VERTSPLIT_N(MX v, int n)
    %
    %
    %Returns ``n`` row blocks of equal height, in order. An error is raised when
    %the row count of ``x`` is not a multiple of ``n`` or ``n`` is negative. A
    %matrix without rows gives ``n`` copies of itself. Inverse of vertcat:
    %vertcat(vertsplit_n(x, n)) == x.
    %
    %
    %
    %Parameters:
    %    x: Matrix (or Sparsity) to split; any shape
    %    n: Number of blocks
    %
    %
    %
    %Returns:
    %    List of ``n`` matrices of the same type as ``x``
    %
    %::
    %
    %  >> v = vertsplit_n(DM([1; 2; 3; 4]), 2); disp(v{1}), disp(v{2})
    %  [1, 2]
    %  [3, 4]
    %  >> try, vertsplit_n(DM([1; 2; 3]), 2); catch e, disp(e.message); end
    %  ...must be a multiple of n...
    %  
    %
    %See also: vertsplit, horzsplit_n
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_278
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L717
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L717-L719
    %
    %
     [varargout{1:nargout}] = casadiMEX(56, varargin{:});
    end
    function varargout = blockcat(varargin)
    %BLOCKCAT Construct a matrix from a list of lists of blocks.
    %
    %  Sparsity = BLOCKCAT(Sparsity A, Sparsity B, Sparsity C, Sparsity D)
    %  DM = BLOCKCAT(DM A, DM B, DM C, DM D)
    %  SX = BLOCKCAT(SX A, SX B, SX C, SX D)
    %  MX = BLOCKCAT(MX A, MX B, MX C, MX D)
    %
    %
    %Each inner list is a block row: its entries are concatenated horizontally,
    %and the resulting block rows are concatenated vertically. The usual
    %concatenation rules apply: blocks in one block row need the same number of
    %rows, block rows need the same total number of columns, otherwise an error
    %is raised. Inverse of blocksplit: blockcat(blocksplit(x, ...)) == x.
    %
    %
    %
    %Parameters:
    %    v: List of block rows, each a list of matrices
    %
    %
    %
    %Returns:
    %    Matrix of the same type as the blocks
    %
    %::
    %
    %  >> blockcat({{DM(1), DM([2 3])}, {DM([4; 5]), DM.eye(2)}})
    %  [[1, 2, 3],
    %   [4, 1, 00],
    %   [5, 00, 1]]
    %  >> a = MX.sym('a', 2, 2); b = MX.sym('b', 2, 1); c = MX.sym('c', 1, 2); d = MX.sym('d');
    %  >> blockcat({{a, b}, {c, d}})
    %  horzcat(horzcat(a, b)', horzcat(c, d)')'
    %  >> [a, b; c, d]
    %  horzcat(horzcat(a, b)', horzcat(c, d)')'
    %  
    %
    %See also: horzcat, vertcat, blocksplit
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3l
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L778
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L778-L780
    %
    %
     [varargout{1:nargout}] = casadiMEX(57, varargin{:});
    end
    function varargout = blocksplit(varargin)
    %BLOCKSPLIT Split a matrix into a grid of blocks.
    %
    %  {{Sparsity}} = BLOCKSPLIT(Sparsity x, int vert_incr, int horz_incr)
    %  {{DM}} = BLOCKSPLIT(DM x, int vert_incr, int horz_incr)
    %  {{SX}} = BLOCKSPLIT(SX x, int vert_incr, int horz_incr)
    %  {{MX}} = BLOCKSPLIT(MX x, int vert_incr, int horz_incr)
    %  {{Sparsity}} = BLOCKSPLIT(Sparsity x, [int] vert_offset, [int] horz_offset)
    %  {{DM}} = BLOCKSPLIT(DM x, [int] vert_offset, [int] horz_offset)
    %  {{SX}} = BLOCKSPLIT(SX x, [int] vert_offset, [int] horz_offset)
    %  {{MX}} = BLOCKSPLIT(MX x, [int] vert_offset, [int] horz_offset)
    %
    %
    %The rows are split at ``vert_offset`` and every row block is then split at
    %``horz_offset``. Both offset lists follow the rules of vertsplit and
    %horzsplit: start at 0, non-decreasing, end at the row (column) count.
    %Inverse of blockcat: blockcat(blocksplit(x, vert_offset, horz_offset)) == x.
    %
    %
    %
    %Parameters:
    %    x: Matrix (or Sparsity) to split; any shape
    %    vert_offset: Row boundaries of the block rows
    %    horz_offset: Column boundaries of the block columns
    %
    %
    %
    %Returns:
    %    List of block rows, each a list of matrices of the same type as ``x``
    %
    %::
    %
    %  >> x = DM([1 2 3; 4 5 6; 7 8 9]);
    %  >> b = blocksplit(x, [0, 1, 3], [0, 2, 3]); disp(size(b)), disp(b{1}{1}), disp(b{2}{1})
    %  1 2
    %  [[1, 2]]
    %  [[4, 5],
    %   [7, 8]]
    %  >> b{1}{2}, b{2}{2}
    %  3
    %  [6, 9]
    %  
    %
    %See also: blockcat, vertsplit, horzsplit
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3n
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L870
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L870-L874
    %
    %
     [varargout{1:nargout}] = casadiMEX(58, varargin{:});
    end
    function varargout = diagcat(varargin)
    %DIAGCAT Construct a block-diagonal matrix from a list of matrices.
    %
    %  Sparsity = DIAGCAT({Sparsity} A)
    %  DM = DIAGCAT({DM} A)
    %  SX = DIAGCAT({SX} A)
    %  MX = DIAGCAT({MX} A)
    %
    %
    %Places the matrices along the diagonal, in order; all other entries are
    %structural zeros. The blocks need not be square: the result has the sum of
    %the row counts by the sum of the column counts. Type rules are those of
    %horzcat. With no arguments the result is a 0-by-0 matrix. Inverse of
    %diagsplit: diagcat(diagsplit(x, ...)) == x.
    %
    %
    %
    %Parameters:
    %    A: List of matrices of any shape
    %
    %
    %
    %Returns:
    %    Block-diagonal matrix of the same type as the blocks
    %
    %::
    %
    %  >> diagcat(DM.ones(1, 2), 3)
    %  [[1, 1, 00],
    %   [00, 00, 3]]
    %  >> diagcat(SX.sym('x'), SX.sym('y', 2))
    %  [[x, 00],
    %   [00, y_0],
    %   [00, y_1]]
    %  >> diagcat(MX.sym('x'), MX.sym('y', 2, 2))
    %  diagcat(x, y)
    %  
    %
    %See also: horzcat, vertcat, diagsplit
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3p
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1005
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1005-L1007
    %
    %
     [varargout{1:nargout}] = casadiMEX(59, varargin);
    end
    function varargout = diagsplit(varargin)
    %DIAGSPLIT Split a matrix into diagonal blocks of given row and column boundaries.
    %
    %  {Sparsity} = DIAGSPLIT(Sparsity x, int incr)
    %  {DM} = DIAGSPLIT(DM x, int incr)
    %  {SX} = DIAGSPLIT(SX x, int incr)
    %  {MX} = DIAGSPLIT(MX x, int incr)
    %  {Sparsity} = DIAGSPLIT(Sparsity x, [int] output_offset)
    %  {DM} = DIAGSPLIT(DM x, [int] output_offset)
    %  {SX} = DIAGSPLIT(SX x, [int] output_offset)
    %  {MX} = DIAGSPLIT(MX x, [int] output_offset)
    %  {Sparsity} = DIAGSPLIT(Sparsity x, int incr1, int incr2)
    %  {Sparsity} = DIAGSPLIT(Sparsity x, [int] output_offset1, [int] output_offset2)
    %  {DM} = DIAGSPLIT(DM x, int incr1, int incr2)
    %  {DM} = DIAGSPLIT(DM x, [int] output_offset1, [int] output_offset2)
    %  {SX} = DIAGSPLIT(SX x, int incr1, int incr2)
    %  {SX} = DIAGSPLIT(SX x, [int] output_offset1, [int] output_offset2)
    %  {MX} = DIAGSPLIT(MX x, int incr1, int incr2)
    %  {MX} = DIAGSPLIT(MX x, [int] output_offset1, [int] output_offset2)
    %
    %
    %Block i is ``x``[output_offset1[i]:output_offset1[i+1],
    %output_offset2[i]:output_offset2[i+1]]. Both lists must have the same
    %length, start at 0, be non-decreasing and end at the row (column) count of
    %``x``. Entries of ``x`` outside the diagonal blocks must be zero
    %(structurally zero for MX and Sparsity), otherwise an error is raised.
    %Inverse of diagcat: diagcat(diagsplit(x, ...)) == x for block-diagonal
    %``x``.
    %
    %
    %
    %Parameters:
    %    x: Matrix (or Sparsity) to split; any shape
    %    output_offset1: Row boundaries of the blocks
    %    output_offset2: Column boundaries of the blocks
    %
    %
    %
    %Returns:
    %    List of matrices of the same type as ``x``, one per block
    %
    %::
    %
    %  >> x = DM([1 2 0; 0 0 6]);
    %  >> v = diagsplit(x, [0, 1, 2], [0, 2, 3]); disp(v{1}), disp(v{2})
    %  [[1, 2]]
    %  6
    %  
    %
    %See also: diagcat
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3q
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1054
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1054-L1058
    %
    %
     [varargout{1:nargout}] = casadiMEX(60, varargin{:});
    end
    function varargout = veccat(varargin)
    %VECCAT Concatenate vertically after vectorizing every argument.
    %
    %  Sparsity = VECCAT({Sparsity} x)
    %  DM = VECCAT({DM} x)
    %  SX = VECCAT({SX} x)
    %  MX = VECCAT({MX} x)
    %
    %
    %Every argument is first turned into a column with vec (column-major), then
    %the columns are stacked. Arguments can have any shape, so this is the common
    %way to collect decision variables into one vector. With no arguments the
    %result is a 0-by-1 matrix.
    %
    %
    %
    %Parameters:
    %    x: List of matrices of any shape
    %
    %
    %
    %Returns:
    %    Column vector of the same type as the arguments
    %
    %::
    %
    %  >> veccat(DM([1 2; 3 4]), 5)
    %  [1, 3, 2, 4, 5]
    %  >> veccat(MX.sym('x', 2, 2), MX.sym('y', 1, 3))
    %  vertcat(vec(x), y')
    %  
    %
    %See also: vec, vertcat
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3u
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1287
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1287-L1289
    %
    %
     [varargout{1:nargout}] = casadiMEX(61, varargin);
    end
    function varargout = mtimes(varargin)
    %MTIMES Matrix product of two matrices.
    %
    %  Sparsity = MTIMES({Sparsity} args)
    %  DM = MTIMES({DM} args)
    %  SX = MTIMES({SX} args)
    %  MX = MTIMES({MX} args)
    %  Sparsity = MTIMES(Sparsity x, Sparsity y, char blas)
    %  Sparsity = MTIMES({Sparsity} args, char blas)
    %  DM = MTIMES(DM x, DM y, char blas)
    %  DM = MTIMES({DM} args, char blas)
    %  SX = MTIMES(SX x, SX y, char blas)
    %  SX = MTIMES({SX} args, char blas)
    %  MX = MTIMES(MX x, MX y, char blas)
    %  MX = MTIMES({MX} args, char blas)
    %
    %
    %Computes x*y in the linear-algebra sense; the column count of ``x`` must
    %equal the row count of ``y``, otherwise an error is raised. When either
    %argument is a scalar the result is the elementwise product instead. The
    %sparsity pattern of the result is the structural product of the patterns
    %(entries that are structurally zero in every term stay structural zeros).
    %For Sparsity arguments only the pattern of the product is computed.
    %
    %Optional ``blas`` selects the BLAS plugin used for dense numeric kernels.
    %The choice only takes effect on numeric DM / MX dense * dense; symbolic
    %types (Sparsity, SX) and the sparse fallback path ignore it.
    %
    %Values of ``blas:``
    %
    %- ``reference`` (default): built-in reference kernel (triple loop)
    %- ``classic``: whatever BLAS was built into casadi via WITH_LAPACK (typically OpenBLAS)
    %- ``blasfeo``: BLASFEO
    %
    %
    %
    %Plugins (``classic``, ``blasfeo``) are loaded lazily on first use; if the
    %corresponding plugin DLL isn't present in the build, calling them raises an
    %error.
    %
    %
    %
    %Parameters:
    %    x: Left factor
    %    y: Right factor
    %    blas: Name of the BLAS plugin for dense numeric products
    %
    %
    %
    %Returns:
    %    Matrix of size x.size1() by y.size2()
    %
    %::
    %
    %  >> A = DM([1 2; 3 4]);
    %  >> A * A
    %  [[7, 10],
    %   [15, 22]]
    %  >> mtimes(A, 2)
    %  [[2, 4],
    %   [6, 8]]
    %  >> MX.sym('x', 2, 3) * MX.sym('y', 3, 1)
    %  mac(x,y,zeros(2x1))
    %  >> try, A * DM.ones(3, 1); catch e, disp(e.message); end
    %  ...incompatible dimensions...
    %  
    %
    %See also: mac, times, norm_0_mul
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3v
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1381
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1381-L1384
    %
    %
     [varargout{1:nargout}] = casadiMEX(62, varargin{:});
    end
    function varargout = mac(varargin)
    %MAC Multiply-accumulate operation.
    %
    %  Sparsity = MAC(Sparsity X, Sparsity Y, Sparsity Z, char blas)
    %  DM = MAC(DM X, DM Y, DM Z, char blas)
    %  SX = MAC(SX X, SX Y, SX Z, char blas)
    %  MX = MAC(MX X, MX Y, MX Z, char blas)
    %
    %
    %Matrix product of two matrices (x and y), adding the result to a third
    %matrix z. The result has the same sparsity pattern as ``z``, meaning that
    %other entries of the product are ignored. The operation is equivalent to z +
    %project(mtimes(x, y), z.sparsity()). The dimensions of ``z`` must match the
    %product, otherwise an error is raised. When ``x`` or ``y`` is a scalar the
    %result is z + x*y. See ``mtimes`` for the meaning of the ``blas`` argument.
    %
    %mtimes is implemented as mac with a structurally zero ``z`` of the product
    %pattern.
    %
    %
    %
    %Parameters:
    %    x: Left factor
    %    y: Right factor
    %    z: Matrix to add to; its sparsity pattern selects the computed entries
    %
    %
    %
    %Returns:
    %    Matrix with the sparsity pattern of ``z``
    %
    %::
    %
    %  >> A = DM([1 2; 3 4]);
    %  >> mac(A, A, DM.eye(2))
    %  [[8, 00],
    %   [00, 23]]
    %  >> mac(A, A, DM.ones(2, 2))
    %  [[8, 11],
    %   [16, 23]]
    %  >> mac(MX.sym('x', 2, 3), MX.sym('y', 3, 2), MX.sym('z', Sparsity.diag(2)))
    %  mac(x,y,z)
    %  
    %
    %See also: mtimes
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3x
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1489
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1489-L1492
    %
    %
     [varargout{1:nargout}] = casadiMEX(63, varargin{:});
    end
    function varargout = transpose(varargin)
    %TRANSPOSE Transpose.
    %
    %  Sparsity = TRANSPOSE(Sparsity X)
    %  DM = TRANSPOSE(DM X)
    %  SX = TRANSPOSE(SX X)
    %  MX = TRANSPOSE(MX X)
    %
    %
    %Returns the transpose of ``X``; the sparsity pattern is transposed along.
    %Same as X.T().
    %
    %::
    %
    %  >> DM([1 2 3])'
    %  [1, 2, 3]
    %  >> MX.sym('x', 2, 3)'
    %  x'
    %  >> transpose(Sparsity.lower(2)) == Sparsity.upper(2)
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3y
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1532
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1532-L1534
    %
    %
     [varargout{1:nargout}] = casadiMEX(64, varargin{:});
    end
    function varargout = vec(varargin)
    %VEC Reshape a matrix into a column vector.
    %
    %  Sparsity = VEC(Sparsity a)
    %  DM = VEC(DM a)
    %  SX = VEC(SX a)
    %  MX = VEC(MX a)
    %
    %
    %Stacks the columns of ``x`` on top of each other (column-major order),
    %giving a column of length x.numel(). Same as reshape(x, x.numel(), 1); a
    %column is returned unchanged. The sparsity pattern is carried along: no
    %entries are densified.
    %
    %a c b d turns into
    %
    %a b c d
    %
    %::
    %
    %  >> vec(DM([1 2; 3 4]))
    %  [1, 3, 2, 4]
    %  >> vec(DM.eye(2))
    %  [1, 00, 00, 1]
    %  >> vec(MX.sym('x', 1, 3))
    %  x'
    %  
    %
    %See also: veccat, reshape
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_3z
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1588
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1588-L1590
    %
    %
     [varargout{1:nargout}] = casadiMEX(65, varargin{:});
    end
    function varargout = sparsity_cast(varargin)
    %SPARSITY_CAST Cast matrix nonzeros to different Sparsity.
    %
    %  Sparsity = SPARSITY_CAST(Sparsity a, Sparsity sp)
    %  DM = SPARSITY_CAST(DM a, Sparsity sp)
    %  SX = SPARSITY_CAST(SX a, Sparsity sp)
    %  MX = SPARSITY_CAST(MX a, Sparsity sp)
    %
    %
    %Keeps the nonzero values of ``x`` in storage order and gives them the
    %pattern ``sp``, which must have the same number of nonzeros (an error is
    %raised otherwise). Unlike reshape, the dimensions and the positions of the
    %nonzeros can change freely; only the nonzero count is preserved. This is how
    %the nonzeros of a sparse matrix are extracted as a dense vector.
    %
    %
    %
    %Parameters:
    %    x: Matrix (or Sparsity) whose nonzeros are reused
    %    sp: Target pattern with x.nnz() nonzeros
    %
    %
    %
    %Returns:
    %    Matrix of the same type as ``x`` with pattern ``sp``
    %
    %::
    %
    %  >> sparsity_cast(DM([1 2; 3 4]), Sparsity.dense(1, 4))
    %  [[1, 3, 2, 4]]
    %  >> sparsity_cast(DM.eye(3), Sparsity.dense(3, 1))
    %  [1, 1, 1]
    %  >> sparsity_cast(MX.sym('x', Sparsity.diag(3)), Sparsity.dense(3, 1))
    %  nonzeros(x)
    %  >> x = MX.sym('x', 2, 2);
    %  >> try, sparsity_cast(x, Sparsity.dense(3, 1)); catch e, disp(e.message); end
    %  ...Mismatching nonzero count...
    %  
    %
    %See also: reshape
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_24z
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1815
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1815-L1817
    %
    %
     [varargout{1:nargout}] = casadiMEX(66, varargin{:});
    end
    function varargout = sprank(varargin)
    %SPRANK Obtain the structural rank of a sparsity-pattern.
    %
    %  int = SPRANK(Sparsity A)
    %  int = SPRANK(DM A)
    %  int = SPRANK(SX A)
    %  int = SPRANK(MX A)
    %
    %
    %The structural rank is the size of a maximum matching between rows and
    %columns of the pattern (via the Dulmage-Mendelsohn decomposition): an upper
    %bound on the numerical rank that depends only on which entries are
    %structurally nonzero, not on their values. A dense matrix always has full
    %structural rank, even when it is numerically singular.
    %
    %
    %
    %Parameters:
    %    x: Matrix (or Sparsity); only x.sparsity() is used
    %
    %
    %
    %Returns:
    %    Structural rank, at most min(size1, size2)
    %
    %::
    %
    %  >> sprank(Sparsity.diag(3))
    %  3
    %  >> sprank(Sparsity.triplet(3, 3, [0, 1, 2], [0, 0, 0]))
    %  1
    %  >> sprank(DM([1 2; 2 4]))
    %  2
    %  >> sprank(DM(2, 3))
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_43
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1869
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1869-L1871
    %
    %
     [varargout{1:nargout}] = casadiMEX(67, varargin{:});
    end
    function varargout = norm_0_mul(varargin)
    %NORM_0_MUL 0-norm (nonzero count) of a Matrix-matrix product
    %
    %  int = NORM_0_MUL(Sparsity x, Sparsity y)
    %  int = NORM_0_MUL(DM x, DM y)
    %  int = NORM_0_MUL(SX x, SX y)
    %  int = NORM_0_MUL(MX x, MX y)
    %
    %
    %Number of structural nonzeros that mtimes(x, y) would have, computed from
    %the sparsity patterns without forming the product. The inner dimensions must
    %match, otherwise an error is raised.
    %
    %::
    %
    %  >> norm_0_mul(DM.eye(3), DM.ones(3, 2))
    %  6
    %  >> norm_0_mul(Sparsity.diag(3), Sparsity.diag(3))
    %  3
    %  >> try, norm_0_mul(DM.ones(2, 3), DM.ones(2, 3)); catch e, disp(e.message); end
    %  ...Dimension error...
    %  
    %
    %See also: mtimes
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_44
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1921
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1921-L1923
    %
    %
     [varargout{1:nargout}] = casadiMEX(68, varargin{:});
    end
    function varargout = triu(varargin)
    %TRIU Get the upper triangular part of a matrix.
    %
    %  Sparsity = TRIU(Sparsity a, bool includeDiagonal)
    %  DM = TRIU(DM a, bool includeDiagonal)
    %  SX = TRIU(SX a, bool includeDiagonal)
    %  MX = TRIU(MX a, bool includeDiagonal)
    %
    %
    %Entries below the diagonal become structural zeros; the matrix need not be
    %square. For MX this is a projection node.
    %
    %
    %
    %Parameters:
    %    x: Matrix (or Sparsity); any shape
    %    includeDiagonal: False to drop the diagonal as well
    %
    %::
    %
    %  >> x = DM([1 2 3; 4 5 6]);
    %  >> triu(x)
    %  [[1, 2, 3],
    %   [00, 5, 6]]
    %  >> triu(x, false)
    %  [[00, 2, 3],
    %   [00, 00, 6]]
    %  >> triu(MX.sym('x', 2, 2))
    %  project(x)
    %  
    %
    %See also: tril
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_45
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1982
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1982-L1984
    %
    %
     [varargout{1:nargout}] = casadiMEX(69, varargin{:});
    end
    function varargout = tril(varargin)
    %TRIL Get the lower triangular part of a matrix.
    %
    %  Sparsity = TRIL(Sparsity a, bool includeDiagonal)
    %  DM = TRIL(DM a, bool includeDiagonal)
    %  SX = TRIL(SX a, bool includeDiagonal)
    %  MX = TRIL(MX a, bool includeDiagonal)
    %
    %
    %Entries above the diagonal become structural zeros; the matrix need not be
    %square.
    %
    %
    %
    %Parameters:
    %    x: Matrix (or Sparsity); any shape
    %    includeDiagonal: False to drop the diagonal as well
    %
    %::
    %
    %  >> x = DM([1 2 3; 4 5 6]);
    %  >> tril(x)
    %  [[1, 00, 00],
    %   [4, 5, 00]]
    %  >> tril(x, false)
    %  [[00, 00, 00],
    %   [4, 00, 00]]
    %  
    %
    %See also: triu
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_46
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L2036
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L2036-L2038
    %
    %
     [varargout{1:nargout}] = casadiMEX(70, varargin{:});
    end
    function varargout = kron(varargin)
    %KRON Kronecker tensor product.
    %
    %  Sparsity = KRON(Sparsity a, Sparsity b)
    %  DM = KRON(DM a, DM b)
    %  SX = KRON(SX a, SX b)
    %  MX = KRON(MX a, MX b)
    %
    %
    %Creates a block matrix in which block (i, j) is a_ij*b, for any shapes of
    %``a`` and ``b``. The result is a.size1()*b.size1() by a.size2()*b.size2()
    %with the Kronecker product of the sparsity patterns.
    %
    %::
    %
    %  >> kron(DM([1 2]), DM([1; 10]))
    %  [[1, 2],
    %   [10, 20]]
    %  >> kron(DM.eye(2), DM([1 2; 3 4]))
    %  [[1, 2, 00, 00],
    %   [3, 4, 00, 00],
    %   [00, 00, 1, 2],
    %   [00, 00, 3, 4]]
    %  >> size(kron(MX.sym('a', 2, 2), MX.sym('b', 1, 2)))
    %  2 4
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_47
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L2096
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L2096-L2098
    %
    %
     [varargout{1:nargout}] = casadiMEX(71, varargin{:});
    end
    function varargout = repmat(varargin)
    %REPMAT Repeat matrix A n times vertically and m times horizontally.
    %
    %  Sparsity = REPMAT(Sparsity A, int n, int m)
    %  Sparsity = REPMAT(Sparsity A, [int,int] rc)
    %  DM = REPMAT(DM A, int n, int m)
    %  DM = REPMAT(DM A, [int,int] rc)
    %  SX = REPMAT(SX A, int n, int m)
    %  SX = REPMAT(SX A, [int,int] rc)
    %  MX = REPMAT(MX A, int n, int m)
    %  MX = REPMAT(MX A, [int,int] rc)
    %
    %
    %Tiles ``A`` into an n-by-m grid of copies; the sparsity pattern is tiled
    %along. A zero count gives an empty matrix with the remaining dimension kept.
    %For MX the horizontal repetition is a single node, the vertical one a
    %vertcat of ``n`` references.
    %
    %
    %
    %Parameters:
    %    A: Matrix (or Sparsity) to tile; any shape
    %    n: Number of vertical repetitions, non-negative
    %    m: Number of horizontal repetitions, non-negative
    %
    %::
    %
    %  >> repmat(DM([1 2]), 2, 2)
    %  [[1, 2, 1, 2],
    %   [1, 2, 1, 2]]
    %  >> repmat(DM.eye(2), 1, 2)
    %  [[1, 00, 1, 00],
    %   [00, 1, 00, 1]]
    %  >> repmat(MX.sym('x', 2), 1, 3)
    %  repmat(x, 3)
    %  >> repmat(MX.sym('x', 2), 3, 1)
    %  vertcat(x, x, x)
    %  >> size(repmat(DM.ones(2, 3), 0, 2))
    %  0 6
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_48
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L2166
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L2166-L2168
    %
    %
     [varargout{1:nargout}] = casadiMEX(72, varargin{:});
    end
    function varargout = sum2(varargin)
    %SUM2 Sum the elements of every row.
    %
    %  Sparsity = SUM2(Sparsity x)
    %  DM = SUM2(DM x)
    %  SX = SUM2(SX x)
    %  MX = SUM2(MX x)
    %
    %
    %Returns a column vector with the sum over the columns, as MATLAB sum(x, 2);
    %implemented as the product x * ones(size2, 1). A row of structural zeros
    %sums to a structural zero.
    %
    %::
    %
    %  >> sum2(DM([1 2 3; 4 5 6]))
    %  [6, 15]
    %  >> sum(DM([1 2 3; 4 5 6]), 2)
    %  [6, 15]
    %  >> sum2(SX.sym('x', 2, 2))
    %  [(x_0+x_2), (x_1+x_3)]
    %  >> sum2(DM(3, 3))
    %  [00, 00, 00]
    %  
    %
    %See also: sum1, sum
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_4q
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L2439
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L2439-L2439
    %
    %
     [varargout{1:nargout}] = casadiMEX(73, varargin{:});
    end
    function varargout = sum1(varargin)
    %SUM1 Sum the elements of every column.
    %
    %  Sparsity = SUM1(Sparsity x)
    %  DM = SUM1(DM x)
    %  SX = SUM1(SX x)
    %  MX = SUM1(MX x)
    %
    %
    %Returns a row vector with the sum over the rows, as MATLAB sum(x, 1);
    %implemented as the product ones(1, size1) * x, so it is a mtimes node for
    %MX. A column of structural zeros sums to a structural zero. For Sparsity
    %only the pattern is computed.
    %
    %::
    %
    %  >> sum1(DM([1 2 3; 4 5 6]))
    %  [[5, 7, 9]]
    %  >> sum(DM([1 2 3; 4 5 6]), 1)
    %  [[5, 7, 9]]
    %  >> sum1(SX.sym('x', 2, 2))
    %  [[(x_0+x_1), (x_2+x_3)]]
    %  >> sum1(MX.sym('x', 2, 3))
    %  mac(ones(1x2),x,zeros(1x3))
    %  >> sum1(DM(0, 3))
    %  [[00, 00, 00]]
    %  
    %
    %See also: sum2, sum
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_4p
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L2394
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L2394-L2394
    %
    %
     [varargout{1:nargout}] = casadiMEX(74, varargin{:});
    end
    function varargout = reshape(varargin)
    %RESHAPE Returns a reshaped version of the matrix.
    %
    %  Sparsity = RESHAPE(Sparsity a, [int,int] rc)
    %  Sparsity = RESHAPE(Sparsity a, Sparsity sp)
    %  DM = RESHAPE(DM a, [int,int] rc)
    %  DM = RESHAPE(DM a, Sparsity sp)
    %  SX = RESHAPE(SX a, [int,int] rc)
    %  SX = RESHAPE(SX a, Sparsity sp)
    %  MX = RESHAPE(MX a, [int,int] rc)
    %  MX = RESHAPE(MX a, Sparsity sp)
    %  Sparsity = RESHAPE(Sparsity a, int nrow, int ncol)
    %  Sparsity = RESHAPE(Sparsity a, int nrow, [int] ncol)
    %  Sparsity = RESHAPE(Sparsity a, [int] nrow, int ncol)
    %  DM = RESHAPE(DM a, int nrow, int ncol)
    %  DM = RESHAPE(DM a, int nrow, [int] ncol)
    %  DM = RESHAPE(DM a, [int] nrow, int ncol)
    %  SX = RESHAPE(SX a, int nrow, int ncol)
    %  SX = RESHAPE(SX a, int nrow, [int] ncol)
    %  SX = RESHAPE(SX a, [int] nrow, int ncol)
    %  MX = RESHAPE(MX a, int nrow, int ncol)
    %  MX = RESHAPE(MX a, int nrow, [int] ncol)
    %  MX = RESHAPE(MX a, [int] nrow, int ncol)
    %
    %
    %Reinterprets the entries of ``x`` in column-major order as a matrix of
    %``nrow`` by ``ncol``, as reshape does in MATLAB and numpy with order='F'.
    %The number of elements must not change, otherwise an error is raised. One of
    %the dimensions can be -1, it is then inferred from the other. The sparsity
    %pattern is reshaped along; no entries are densified. For MX this is a cheap
    %reordering node.
    %
    %
    %
    %Parameters:
    %    x: Matrix (or Sparsity) to reshape; any shape
    %    nrow: Number of rows of the result, or -1
    %    ncol: Number of columns of the result, or -1
    %
    %::
    %
    %  >> x = DM([1 2 3; 4 5 6]);
    %  >> reshape(x, 3, 2)
    %  [[1, 5],
    %   [4, 3],
    %   [2, 6]]
    %  >> reshape(x, -1, 1)
    %  [1, 4, 2, 5, 3, 6]
    %  >> reshape(DM.eye(2), 1, 4)
    %  [[1, 00, 00, 1]]
    %  >> reshape(MX.sym('x', 2, 3), 3, 2)
    %  reshape(x)
    %  >> try, reshape(x, 4, 2); catch e, disp(e.message); end
    %  ...number of elements must remain the same...
    %  
    %
    %See also: vec, sparsity_cast, transpose
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_40
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1669
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L1669-L1671
    %
    %
     [varargout{1:nargout}] = casadiMEX(75, varargin{:});
    end
    function varargout = length(varargin)
    %LENGTH 
    %
    %  int = LENGTH(Sparsity v)
    %  int = LENGTH(DM v)
    %  int = LENGTH(SX v)
    %  int = LENGTH(MX v)
    %
    %
     [varargout{1:nargout}] = casadiMEX(76, varargin{:});
    end
    function varargout = sum(varargin)
    %SUM Sum all elements.
    %
    %  Sparsity = SUM(Sparsity x)
    %  DM = SUM(DM x)
    %  SX = SUM(SX x)
    %  MX = SUM(MX x)
    %  Sparsity = SUM(Sparsity x, int dim)
    %  Sparsity = SUM(Sparsity x, char dim)
    %  DM = SUM(DM x, int dim)
    %  DM = SUM(DM x, char dim)
    %  SX = SUM(SX x, int dim)
    %  SX = SUM(SX x, char dim)
    %  MX = SUM(MX x, int dim)
    %  MX = SUM(MX x, char dim)
    %
    %
    %Returns a 1-by-1 matrix with the sum of all elements, combining sum1 and
    %sum2. An empty matrix sums to a structural zero.
    %
    %::
    %
    %  >> sum(DM([1 2 3; 4 5 6]), 'all')
    %  21
    %  >> sum(DM([1 2 3; 4 5 6]))
    %  [[5, 7, 9]]
    %  >> sum(SX.sym('x', 3))
    %  ((x_0+x_1)+x_2)
    %  >> sum(DM(3, 0), 'all')
    %  00
    %  
    %
    %See also: sum1, sum2
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2d6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L2490
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/sparsity_interface.hpp#L2490-L2503
    %
    %
     [varargout{1:nargout}] = casadiMEX(77, varargin{:});
    end
    function self = SparsityInterfaceCommon(varargin)
    %SPARSITYINTERFACECOMMON 
    %
    %  new_obj = SPARSITYINTERFACECOMMON()
    %
    %
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(78, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
  end
  methods(Static)
  end
end
