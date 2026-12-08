function varargout = cse(varargin)
    %CSE Common subexpression elimination.
    %
    %  DM = CSE(DM e)
    %  {DM} = CSE({DM} e)
    %  {SX} = CSE({SX} e)
    %  SX = CSE(SX e)
    %  MX = CSE(MX e)
    %  {MX} = CSE({MX} e)
    %
    %
    %Returns an equivalent expression in which identical subexpressions that were
    %built separately share a single node, reducing the number of nodes and the
    %evaluation cost. The shape is preserved. DM is returned unchanged.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> e = sin(x + y)*cos(x + y);
    %  >> cse(e)
    %  @1=(x+y), (sin(@1)*cos(@1))
    %  >> fprintf('%d %d\\n', n_nodes(e), n_nodes(cse(e)))
    %  7 6
    %  
    %
    %See also: n_nodes, shared, extract
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1co
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3072
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3072-L3074
    %
    %
  [varargout{1:nargout}] = casadiMEX(994, varargin{:});
end
