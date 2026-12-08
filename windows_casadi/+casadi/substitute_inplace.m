function varargout = substitute_inplace(varargin)
    %SUBSTITUTE_INPLACE Inplace substitution with piggyback expressions.
    %
    %  [{DM} INOUT1, {DM} INOUT2] = SUBSTITUTE_INPLACE({DM} v, bool reverse)
    %  [{SX} INOUT1, {SX} INOUT2] = SUBSTITUTE_INPLACE({SX} v, bool reverse)
    %  [{MX} INOUT1, {MX} INOUT2] = SUBSTITUTE_INPLACE({MX} v, bool reverse)
    %
    %
    %Substitute variables ``v`` out of the expressions ``vdef`` sequentially, as
    %well as out of a number of other expressions piggyback
    %
    %Interprets vdef[k] as the definition of the symbol v[k] and resolves the
    %definitions into each other, so that afterwards neither ``vdef`` nor ``ex``
    %contain any of the symbols ``v``. Both ``vdef`` and ``ex`` are modified in
    %place (and returned, in Python). ``v`` must consist of symbolic primitives
    %with the shapes of ``vdef``. ``reverse`` is only accepted for SX; MX raises
    %"Not implemented".
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> [vdef, ex] = substitute_inplace({x, y}, {y + 1, 3}, {x*y});
    %  >> vdef{1}, vdef{2}, ex{1}
    %  4
    %  3
    %  12
    %  >> X = MX.sym('X'); Y = MX.sym('Y');
    %  >> [vdef, ex] = substitute_inplace({X, Y}, {Y + 1, 3}, {X*Y});
    %  >> vdef{1}, vdef{2}, ex{1}
    %  1
    %  3
    %  00
    %  
    %
    %See also: substitute
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cn
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3024
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3024-L3028
    %
    %
  [varargout{1:nargout}] = casadiMEX(1000, varargin{:});
end
