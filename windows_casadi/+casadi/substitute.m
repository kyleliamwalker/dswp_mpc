function varargout = substitute(varargin)
    %SUBSTITUTE Substitute variable v with expression vdef in an expression ex.
    %
    %  DM = SUBSTITUTE(DM ex, DM v, DM vdef)
    %  {DM} = SUBSTITUTE({DM} ex, {DM} v, {DM} vdef)
    %  SX = SUBSTITUTE(SX ex, SX v, SX vdef)
    %  {SX} = SUBSTITUTE({SX} ex, {SX} v, {SX} vdef)
    %  MX = SUBSTITUTE(MX ex, MX v, MX vdef)
    %  {MX} = SUBSTITUTE({MX} ex, {MX} v, {MX} vdef)
    %
    %
    %``v`` must be symbolic and have the same shape as ``vdef`` (for SX also the
    %same sparsity). For MX, ``v`` must be a symbolic primitive as created by
    %MX.sym; an element of such a primitive is rejected. Substituting a symbol
    %that does not occur in ``ex`` is a no-op. Not defined for DM.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y'); z = SX.sym('z');
    %  >> substitute(x*y + x, x, 2)
    %  ((2.*y)+2)
    %  >> substitute(x*y + x, x, z^2)
    %  @1=sq(z), ((@1*y)+@1)
    %  >> p = SX.sym('p', 2);
    %  >> substitute(sumsqr(p), p, DM([1; 2]))
    %  5
    %  >> X = MX.sym('X'); Y = MX.sym('Y');
    %  >> substitute(X*Y + X, X, Y)
    %  (sq(Y)+Y)
    %  
    %
    %See also: substitute_inplace, graph_substitute, Function
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cl
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2917
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L2917-L2920
    %
    %
  [varargout{1:nargout}] = casadiMEX(999, varargin{:});
end
