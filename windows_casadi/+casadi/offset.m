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
  [varargout{1:nargout}] = casadiMEX(991, varargin{:});
end
