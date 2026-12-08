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
  [varargout{1:nargout}] = casadiMEX(992, varargin);
end
