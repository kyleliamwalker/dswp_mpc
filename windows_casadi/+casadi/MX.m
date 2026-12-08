classdef  MX < casadi.GenericExpressionCommon & casadi.PrintableCommon & casadi.GenMX & casadi.SharedObject
    %MX MX - Matrix expression.
    %
    %
    %
    %The MX class is used to build up trees made up from MXNodes. It is a more
    %general graph representation than the scalar expression, SX, and much less
    %efficient for small objects. On the other hand, the class allows much more
    %general operations than does SX, in particular matrix valued operations and
    %calls to arbitrary differentiable functions.
    %
    %The MX class is designed to have identical syntax with the Matrix<> template
    %class, and uses DM (i.e. Matrix<double>) as its internal representation of
    %the values at a node. By keeping the syntaxes identical, it is possible to
    %switch from one class to the other, as well as inlining MX functions to
    %SXElem functions.
    %
    %Note that an operation is always "lazy", making a matrix multiplication
    %will create a matrix multiplication node, not perform the actual
    %multiplication.
    %
    %Each node is a matrix-valued operation (symbolic primitive, constant, binary
    %operation, concatenation, matrix product, call to a Function, ...), so an
    %expression such as A +1 is a small number of nodes regardless of the matrix
    %sizes. The graph is immutable: every operation creates new nodes. Symbolic
    %primitives are created with MX.sym; MX(...) creates constants.
    %
    %::
    %
    %  >> x = MX.sym('x', 2); A = MX.sym('A', 2, 2);
    %  >> e = A*x + 1;
    %  >> e
    %  (ones(2x1)+mac(A,x,zeros(2x1)))
    %  >> size(e), e.n_dep(), e.is_symbolic()
    %  2 1
    %  2
    %  0
    %  >> f = Function('f', {A, x}, {e});
    %  >> f(DM([1 2; 3 4]), DM([1; 1]))
    %  [4, 8]
    %  
    %
    %See also: SX, DM, Function
    %
    %
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_py
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(652, self);
          self.SwigClear();
        end
    end
    function varargout = nonzero(self,varargin)
    %NONZERO Truth value of a 1-by-1 constant.
    %
    %  bool = NONZERO(self)
    %
    %
    %Nonzero constants are true, zero is false. Symbolic expressions and non-
    %scalar constants raise an error: use a Function or evalf to evaluate first.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pp
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L618
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L146-L148 
    %
      [varargout{1:nargout}] = casadiMEX(653, self, varargin{:});
    end
    function varargout = sparsity(self,varargin)
    %SPARSITY Get an owning reference to the sparsity pattern.
    %
    %  Sparsity = SPARSITY(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qd
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L623
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L623-L623 
    %
      [varargout{1:nargout}] = casadiMEX(654, self, varargin{:});
    end
    function varargout = nonzeros(self,varargin)
    %NONZEROS Get the nonzeros as a list of 1-by-1 expressions.
    %
    %  {MX} = NONZEROS(self)
    %
    %
    %Since an MX is not a container, each entry is an expression that selects one
    %nonzero of this expression. When the expression satisfies is_valid_input,
    %the entries are the scalar primitives themselves: for vertcat(x, y) with
    %scalar symbols x and y the result is [x, y]. The list has nnz() entries, in
    %column-major order.
    %
    %
    %
    %See also: x.nz[:], primitives
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2bh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L635
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L633-L649 
    %
      [varargout{1:nargout}] = casadiMEX(655, self, varargin{:});
    end
    function varargout = erase(self,varargin)
    %ERASE Erase elements (leaving structural zeros in their place)
    %
    %  ERASE(self, [int] rr, bool ind1)
    %  ERASE(self, [int] rr, [int] cc, bool ind1)
    %
    %
    %Same as the two-index overload, but ``rr`` holds linear (column-major)
    %element indices.
    %
    %::
    %
    %  >> B = MX.sym('B', 3, 3);
    %  >> B.erase([1, 5], true);
    %  >> B.sparsity()
    %  3x3,7nz
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L714
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L651-L663 
    %
    %.......
    %
    %::
    %
    %  ERASE(self, [int] rr, bool ind1)
    %
    %
    %
    %Erase elements (leaving structural zeros in their place)
    %
    %Same as the two-index overload, but ``rr`` holds linear (column-major)
    %element indices.
    %
    %::
    %
    %  >> B = MX.sym('B', 3, 3);
    %  >> B.erase([1, 5], true);
    %  >> B.sparsity()
    %  3x3,7nz
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L714
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L651-L663 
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
    %Erase a submatrix (leaving structural zeros in its place)
    %
    %Removes the nonzeros at the intersection of rows ``rr`` and columns ``cc``
    %from the sparsity pattern. The shape is unchanged. Modifies the expression
    %in place by replacing it with a new node that references the remaining
    %nonzeros.
    %
    %
    %
    %Parameters:
    %    rr: Row indices to erase; out-of-range values raise an error
    %    cc: Column indices to erase
    %    ind1: True for 1-based indices (MATLAB), default 0-based
    %
    %::
    %
    %  >> B = MX.sym('B', 3, 3);
    %  >> B.erase(1, 2, true);
    %  >> B.sparsity(), size(B)
    %  3x3,8nz
    %  3 3
    %  
    %
    %See also: enlarge, Sparsity.erase
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qe
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L678
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L619-L631 
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(656, self, varargin{:});
    end
    function varargout = enlarge(self,varargin)
    %ENLARGE Enlarge matrix.
    %
    %  ENLARGE(self, int nrow, int ncol, [int] rr, [int] cc, bool ind1)
    %
    %
    %Makes the matrix ``nrow-by-ncolby`` inserting empty rows and columns,
    %keeping the existing nonzeros. Modifies the expression in place.
    %
    %
    %
    %Parameters:
    %    nrow: New number of rows
    %    ncol: New number of columns
    %    rr: Rows of the new matrix that receive the existing rows; one entry per existing row
    %    cc: Columns of the new matrix that receive the existing columns; one entry per existing column
    %    ind1: True for 1-based indices (MATLAB), default 0-based
    %
    %::
    %
    %  >> B = MX.sym('B', 2, 2);
    %  >> B.enlarge(3, 3, [1, 3], [1, 3], true);
    %  >> size(B), B.nnz(), B.sparsity().row()
    %  3 3
    %  4
    %  0 2 0 2
    %  
    %
    %See also: erase, Sparsity.enlarge
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L761
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L665-L673 
    %
      [varargout{1:nargout}] = casadiMEX(657, self, varargin{:});
    end
    function varargout = uminus(self,varargin)
    %UMINUS 
    %
    %  MX = UMINUS(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(658, self, varargin{:});
    end
    function varargout = uplus(self,varargin)
    %UPLUS 
    %
    %  MX = UPLUS(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(659, self, varargin{:});
    end
    function varargout = dep(self,varargin)
    %DEP Get the ``ch-th`` dependency (child node) of this node.
    %
    %  MX = DEP(self, int ch)
    %
    %
    %Together with n_dep, op and is_op this allows walking the expression graph.
    %Symbolic primitives and constants have no dependencies.
    %
    %
    %
    %Parameters:
    %    ch: Index in [0, n_dep()); out of range raises an error
    %
    %::
    %
    %  >> x = MX.sym('x'); y = MX.sym('y');
    %  >> e = x*y + 1;
    %  >> e.n_dep(), e.dep(0), e.dep(1)
    %  2
    %  1
    %  (x*y)
    %  >> e.dep(1).dep(0), x.n_dep()
    %  x
    %  0
    %  
    %
    %See also: n_dep, op, is_op
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L884
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L786-L788 
    %
      [varargout{1:nargout}] = casadiMEX(660, self, varargin{:});
    end
    function varargout = n_out(self,varargin)
    %N_OUT Number of outputs of this node.
    %
    %  int = N_OUT(self)
    %
    %
    %Greater than one only for multiple-output nodes, i.e. a call to a Function
    %with several outputs. Every other node, including the OutputNode that
    %selects one output of such a call, reports 1.
    %
    %::
    %
    %  >> a = SX.sym('a');
    %  >> f = Function('f', {a}, {a + 1, 2*a});
    %  >> x = MX.sym('x');
    %  >> [r0, r1] = f(x);
    %  >> call = r0.dep(0);
    %  >> call, call.n_out(), r0.n_out()
    %  f(x)
    %  2
    %  1
    %  
    %
    %See also: get_output, has_output, is_output
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L933
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L901-L903 
    %
      [varargout{1:nargout}] = casadiMEX(661, self, varargin{:});
    end
    function varargout = get_output(self,varargin)
    %GET_OUTPUT Get an output of a multiple-output node.
    %
    %  MX = GET_OUTPUT(self, int oind)
    %
    %
    %For a multiple-output node (a Function call), returns the OutputNode
    %selecting output ``oind``. For any other node only ``oind`` == 0 is valid
    %and the node itself is returned.
    %
    %::
    %
    %  >> a = SX.sym('a');
    %  >> f = Function('f', {a}, {a + 1, 2*a});
    %  >> x = MX.sym('x');
    %  >> [r0, r1] = f(x);
    %  >> call = r0.dep(0);
    %  >> call.get_output(1), is_equal(call.get_output(0), r0)
    %  f(x){1}
    %  1
    %  >> x.get_output(0)
    %  x
    %  
    %
    %See also: n_out, which_output
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ql
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L987
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L905-L907 
    %
      [varargout{1:nargout}] = casadiMEX(662, self, varargin{:});
    end
    function varargout = n_dep(self,varargin)
    %N_DEP Get the number of dependencies (child nodes) of this node.
    %
    %  int = N_DEP(self)
    %
    %
    %Zero for symbolic primitives and constants, one for unary operations and
    %projections, two for binary operations, the number of arguments for
    %concatenations and Function calls.
    %
    %::
    %
    %  >> x = MX.sym('x'); A = MX.sym('A', 2, 2);
    %  >> e = x + 1; v = vertcat(x, x, x);
    %  >> x.n_dep(), sin(x).n_dep(), e.n_dep(), v.n_dep()
    %  0
    %  1
    %  2
    %  3
    %  >> P = A*A; a = A(1, 1);
    %  >> P.n_dep(), a.n_dep(), MX(1).n_dep()
    %  3
    %  1
    %  0
    %  
    %
    %See also: dep
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qm
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1036
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L790-L792 
    %
      [varargout{1:nargout}] = casadiMEX(663, self, varargin{:});
    end
    function varargout = name(self,varargin)
    %NAME Get the name of a symbolic primitive.
    %
    %  char = NAME(self)
    %
    %
    %Only defined for nodes created by MX.sym; any other node raises an error.
    %Check with is_symbolic first.
    %
    %::
    %
    %  >> x = MX.sym('x', 2);
    %  >> x.name()
    %  x
    %  >> e = x + 1;
    %  >> try, e.name(); catch err, disp('error'); end
    %  error
    %  
    %
    %See also: is_symbolic, symvar
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pr
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1084
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L794-L796 
    %
      [varargout{1:nargout}] = casadiMEX(664, self, varargin{:});
    end
    function varargout = to_double(self,varargin)
    %TO_DOUBLE 
    %
    %  double = TO_DOUBLE(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(665, self, varargin{:});
    end
    function varargout = to_DM(self,varargin)
    %TO_DM 
    %
    %  DM = TO_DM(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(666, self, varargin{:});
    end
    function varargout = is_symbolic(self,varargin)
    %IS_SYMBOLIC Check if the node is a symbolic primitive (created by MX.sym)
    %
    %  bool = IS_SYMBOLIC(self)
    %
    %
    %False for any expression built from primitives, including concatenations of
    %primitives (use is_valid_input for those). A symbol without nonzeros, e.g.
    %MX.sym("x", 2, 0), is stored as an empty constant and is not symbolic.
    %
    %::
    %
    %  >> x = MX.sym('x'); e = x + 1; v = vertcat(x, x);
    %  >> x.is_symbolic(), e.is_symbolic(), v.is_symbolic()
    %  1
    %  0
    %  0
    %  >> MX.sym('e', 2, 0).is_symbolic()
    %  0
    %  
    %
    %See also: is_constant, is_valid_input, name
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pu
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1221
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L798-L800 
    %
      [varargout{1:nargout}] = casadiMEX(667, self, varargin{:});
    end
    function varargout = is_constant(self,varargin)
    %IS_CONSTANT Check if the node is a constant.
    %
    %  bool = IS_CONSTANT(self)
    %
    %
    %True only for constant nodes. Operations between constants are folded into a
    %new constant where possible, but an expression without symbols is not
    %constant in general (e.g. a Function call with constant arguments); use
    %evalf to evaluate it.
    %
    %::
    %
    %  >> MX(1).is_constant(), MX(2, 2).is_constant(), MX.sym('x').is_constant()
    %  1
    %  1
    %  0
    %  >> e = MX(1) + MX(2);
    %  >> e.is_constant()
    %  1
    %  
    %
    %See also: is_symbolic, to_DM, evalf
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1262
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L802-L804 
    %
      [varargout{1:nargout}] = casadiMEX(668, self, varargin{:});
    end
    function varargout = is_integer(self,varargin)
    %IS_INTEGER Check if the node is a constant with integer-valued nonzeros.
    %
    %  bool = IS_INTEGER(self)
    %
    %
    %False for non-constant nodes.
    %
    %::
    %
    %  >> MX(3).is_integer(), MX(3.5).is_integer(), MX.sym('x').is_integer()
    %  1
    %  0
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1292
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1081-L1083 
    %
      [varargout{1:nargout}] = casadiMEX(669, self, varargin{:});
    end
    function varargout = is_doubled(self,varargin)
    %IS_DOUBLED Check if the node is the sum of two equal expressions, or 2*x.
    %
    %  bool = IS_DOUBLED(self)
    %
    %
    %True for x + x (which is stored as a doubling node) and for 2*x, and for a
    %sum whose two operands compare equal up to get_max_depth.
    %
    %::
    %
    %  >> x = MX.sym('x'); y = MX.sym('y');
    %  >> a = x + x; b = 2*x; c = x + y;
    %  >> a.is_doubled(), b.is_doubled(), c.is_doubled()
    %  1
    %  1
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2e0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1328
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1085-L1088 
    %
      [varargout{1:nargout}] = casadiMEX(670, self, varargin{:});
    end
    function varargout = is_call(self,varargin)
    %IS_CALL Check if the node is a call to a Function.
    %
    %  bool = IS_CALL(self)
    %
    %
    %A call to a Function with several outputs is a single call node; the values
    %you get back from calling the Function are OutputNodes that reference it
    %(see is_output). MX Functions are inlined when called with MX arguments
    %unless never_inline is set, so no call node appears in that case.
    %
    %::
    %
    %  >> a = SX.sym('a');
    %  >> f = Function('f', {a}, {a + 1, 2*a});
    %  >> x = MX.sym('x');
    %  >> [r0, r1] = f(x);
    %  >> call = r0.dep(0);
    %  >> r0.is_call(), r0.is_output(), call.is_call()
    %  0
    %  1
    %  1
    %  >> call.which_function().name()
    %  f
    %  
    %
    %See also: which_function, is_output, which_output, n_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2px
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1382
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L806-L808 
    %
      [varargout{1:nargout}] = casadiMEX(671, self, varargin{:});
    end
    function varargout = which_function(self,varargin)
    %WHICH_FUNCTION Get the Function of a call node.
    %
    %  Function = WHICH_FUNCTION(self)
    %
    %
    %Only valid when is_call() is true; raises an error otherwise, also for the
    %OutputNode of a call (use dep(0) to reach the call node).
    %
    %::
    %
    %  >> a = SX.sym('a');
    %  >> f = Function('f', {a}, {2*a});
    %  >> x = MX.sym('x');
    %  >> r = f(x);
    %  >> call = r.dep(0);
    %  >> call.which_function().name()
    %  f
    %  >> try, r.which_function(); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: is_call
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2py
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1439
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L810-L812 
    %
      [varargout{1:nargout}] = casadiMEX(672, self, varargin{:});
    end
    function varargout = is_output(self,varargin)
    %IS_OUTPUT Check if the node selects one output of a multiple-output node.
    %
    %  bool = IS_OUTPUT(self)
    %
    %
    %The expressions obtained by calling a Function with several outputs are
    %OutputNodes: they have one dependency, the call node, and which_output gives
    %the index.
    %
    %::
    %
    %  >> a = SX.sym('a');
    %  >> f = Function('f', {a}, {a + 1, 2*a});
    %  >> x = MX.sym('x');
    %  >> [r0, r1] = f(x);
    %  >> r1, r1.is_output(), r1.which_output(), r1.dep(0)
    %  f(x){1}
    %  1
    %  1
    %  f(x)
    %  >> e = x + 1;
    %  >> x.is_output(), e.is_output()
    %  0
    %  0
    %  
    %
    %See also: which_output, is_call, has_output
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1493
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L814-L816 
    %
      [varargout{1:nargout}] = casadiMEX(673, self, varargin{:});
    end
    function varargout = has_output(self,varargin)
    %HAS_OUTPUT Check if this is a multiple-output node.
    %
    %  bool = HAS_OUTPUT(self)
    %
    %
    %True for the call node of a Function with several outputs. Such a node
    %cannot be used directly in expressions; select an output with get_output.
    %
    %::
    %
    %  >> a = SX.sym('a');
    %  >> f = Function('f', {a}, {a + 1, 2*a});
    %  >> x = MX.sym('x');
    %  >> [r0, r1] = f(x);
    %  >> call = r0.dep(0);
    %  >> call.has_output(), r0.has_output(), x.has_output()
    %  1
    %  0
    %  0
    %  
    %
    %See also: n_out, get_output, is_output
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_284
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1539
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L818-L820 
    %
      [varargout{1:nargout}] = casadiMEX(674, self, varargin{:});
    end
    function varargout = which_output(self,varargin)
    %WHICH_OUTPUT Get the output index of an OutputNode.
    %
    %  int = WHICH_OUTPUT(self)
    %
    %
    %Only valid when is_output() is true; raises an error otherwise.
    %
    %::
    %
    %  >> a = SX.sym('a');
    %  >> f = Function('f', {a}, {a + 1, 2*a});
    %  >> x = MX.sym('x');
    %  >> [r0, r1] = f(x);
    %  >> r0.which_output(), r1.which_output()
    %  0
    %  1
    %  
    %
    %See also: is_output
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2q0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1582
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L822-L824 
    %
      [varargout{1:nargout}] = casadiMEX(675, self, varargin{:});
    end
    function varargout = is_op(self,varargin)
    %IS_OP Check if the node is a certain operation.
    %
    %  bool = IS_OP(self, int op)
    %
    %
    %
    %
    %Parameters:
    %    op: One of the OP_* constants (OP_ADD, OP_SIN, OP_CALL, OP_GETNONZEROS,...)
    %
    %::
    %
    %  >> x = MX.sym('x', 2);
    %  >> a = x + 1; b = sin(x);
    %  >> a.is_op(OP_ADD), b.is_op(OP_SIN), x.is_op(OP_PARAMETER)
    %  1
    %  1
    %  1
    %  >> c = x(1);
    %  >> c.is_op(OP_GETNONZEROS), MX(1).is_op(OP_CONST)
    %  1
    %  1
    %  
    %
    %See also: op
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2q1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1627
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L826-L828 
    %
      [varargout{1:nargout}] = casadiMEX(676, self, varargin{:});
    end
    function varargout = is_multiplication(self,varargin)
    %IS_MULTIPLICATION Check if the node is a matrix product (mtimes)
    %
    %  bool = IS_MULTIPLICATION(self)
    %
    %
    %Elementwise multiplication does not count.
    %
    %::
    %
    %  >> A = MX.sym('A', 2, 2);
    %  >> a = A*A; b = A.*A;
    %  >> a.is_multiplication(), b.is_multiplication()
    %  1
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2q2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1660
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L830-L832 
    %
      [varargout{1:nargout}] = casadiMEX(677, self, varargin{:});
    end
    function varargout = is_commutative(self,varargin)
    %IS_COMMUTATIVE Check if a binary operation is commutative.
    %
    %  bool = IS_COMMUTATIVE(self)
    %
    %
    %Unary operations count as commutative. Any other node raises an error.
    %
    %::
    %
    %  >> x = MX.sym('x'); y = MX.sym('y');
    %  >> a = x + y; b = x - y;
    %  >> a.is_commutative(), b.is_commutative()
    %  1
    %  0
    %  
    %
    %See also: is_binary, is_unary
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2q3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1696
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L882-L887 
    %
      [varargout{1:nargout}] = casadiMEX(678, self, varargin{:});
    end
    function varargout = is_norm(self,varargin)
    %IS_NORM Check if the node is a norm (norm_1, norm_2, norm_inf or norm_fro)
    %
    %  bool = IS_NORM(self)
    %
    %
    %::
    %
    %  >> A = MX.sym('A', 2, 2);
    %  >> a = norm_2(A); b = norm_fro(A); c = sqrt(dot(A, A));
    %  >> a.is_norm(), b.is_norm(), c.is_norm()
    %  1
    %  1
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2q4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1728
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L834-L836 
    %
      [varargout{1:nargout}] = casadiMEX(679, self, varargin{:});
    end
    function varargout = is_valid_input(self,varargin)
    %IS_VALID_INPUT Check if the expression can be used as a Function input.
    %
    %  bool = IS_VALID_INPUT(self)
    %
    %
    %Valid inputs are symbolic primitives, reshapes and transposes of them, and
    %(nested) concatenations of valid inputs. Constants without nonzeros are also
    %accepted. An expression that is not a valid input raises an error when
    %passed as a Function input.
    %
    %::
    %
    %  >> x = MX.sym('x', 2); y = MX.sym('y', 3);
    %  >> v = [x; y]; vt = v';
    %  >> v.is_valid_input(), vt.is_valid_input()
    %  1
    %  1
    %  >> e = x + 1;
    %  >> e.is_valid_input(), MX(1).is_valid_input(), MX(2, 2).is_valid_input()
    %  0
    %  0
    %  1
    %  
    %
    %See also: primitives, n_primitives, is_symbolic
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qn
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1776
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L957-L959 
    %
      [varargout{1:nargout}] = casadiMEX(680, self, varargin{:});
    end
    function varargout = n_primitives(self,varargin)
    %N_PRIMITIVES Get the number of symbolic primitives in a valid Function input.
    %
    %  int = N_PRIMITIVES(self)
    %
    %
    %For an expression that is not a valid input the count is 1 (the expression
    %itself); check is_valid_input first.
    %
    %::
    %
    %  >> x = MX.sym('x', 2); y = MX.sym('y', 3);
    %  >> v = [x; y];
    %  >> v.n_primitives(), x.n_primitives()
    %  2
    %  1
    %  
    %
    %See also: primitives, is_valid_input
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qo
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1813
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L961-L963 
    %
      [varargout{1:nargout}] = casadiMEX(681, self, varargin{:});
    end
    function varargout = primitives(self,varargin)
    %PRIMITIVES Get the symbolic primitives of a valid Function input.
    %
    %  {MX} = PRIMITIVES(self)
    %
    %
    %Returns the symbolic primitives in the order in which they appear in the
    %concatenation. For an expression that is not a valid input, the expression
    %itself is returned.
    %
    %::
    %
    %  >> x = MX.sym('x', 2); y = MX.sym('y', 3);
    %  >> v = [x; y];
    %  >> p = v.primitives();
    %  >> numel(p), p{1}, p{2}
    %  2
    %  x
    %  y
    %  >> p = reshape(x, 1, 2).primitives();
    %  >> numel(p), p{1}
    %  1
    %  x
    %  
    %
    %See also: n_primitives, split_primitives, join_primitives, is_valid_input
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qp
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1864
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L965-L971 
    %
      [varargout{1:nargout}] = casadiMEX(682, self, varargin{:});
    end
    function varargout = split_primitives(self,varargin)
    %SPLIT_PRIMITIVES 
    %
    %  {DM} = SPLIT_PRIMITIVES(self, DM x)
    %  {SX} = SPLIT_PRIMITIVES(self, SX x)
    %  {MX} = SPLIT_PRIMITIVES(self, MX x)
    %
    %
    %.......
    %
    %::
    %
    %  SPLIT_PRIMITIVES(self, DM x)
    %  SPLIT_PRIMITIVES(self, SX x)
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
    %  SPLIT_PRIMITIVES(self, MX x)
    %
    %
    %
    %Split a value along the symbolic primitives of this expression.
    %
    %Uses this expression (a valid Function input, see is_valid_input) as a
    %template: ``x`` must have the same shape and is cut into one piece per
    %primitive, each with the shape of that primitive. The typical use is to
    %split a solver result back into the variables it was concatenated from.
    %Works with numeric (DM), SX and MX values. A shape mismatch raises an error.
    %
    %::
    %
    %  >> x = MX.sym('x', 2); y = MX.sym('y', 3);
    %  >> X = [x; y];
    %  >> parts = X.split_primitives(DM([1; 2; 3; 4; 5]));
    %  >> parts{1}, parts{2}
    %  [1, 2]
    %  [3, 4, 5]
    %  >> parts = X.split_primitives(SX.sym('z', 5));
    %  >> parts{1}, parts{2}
    %  [z_0, z_1]
    %  [z_2, z_3, z_4]
    %  
    %
    %See also: join_primitives, primitives
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1920
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L973-L979 
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(683, self, varargin{:});
    end
    function varargout = join_primitives(self,varargin)
    %JOIN_PRIMITIVES 
    %
    %  DM = JOIN_PRIMITIVES(self, {DM} v)
    %  SX = JOIN_PRIMITIVES(self, {SX} v)
    %  MX = JOIN_PRIMITIVES(self, {MX} v)
    %
    %
    %.......
    %
    %::
    %
    %  JOIN_PRIMITIVES(self, {DM} v)
    %  JOIN_PRIMITIVES(self, {SX} v)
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
    %  JOIN_PRIMITIVES(self, {MX} v)
    %
    %
    %
    %Join values along the symbolic primitives of this expression.
    %
    %Inverse of split_primitives: ``v`` holds one value per primitive, with the
    %shape of that primitive, and the result has the shape of this expression. A
    %wrong number of pieces raises an error.
    %
    %::
    %
    %  >> x = MX.sym('x', 2); y = MX.sym('y', 3);
    %  >> X = [x; y];
    %  >> X.join_primitives({DM([1; 2]), DM([3; 4; 5])})
    %  [1, 2, 3, 4, 5]
    %  >> try, X.join_primitives({DM([1; 2])}); catch e, disp('wrong number of primitives'); end
    %  wrong number of primitives
    %  
    %
    %See also: split_primitives, primitives
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qr
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L1976
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L997-L1003 
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(684, self, varargin{:});
    end
    function varargout = has_duplicates(self,varargin)
    %HAS_DUPLICATES 
    %
    %  bool = HAS_DUPLICATES(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(685, self, varargin{:});
    end
    function varargout = reset_input(self,varargin)
    %RESET_INPUT 
    %
    %  RESET_INPUT(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(686, self, varargin{:});
    end
    function varargout = is_eye(self,varargin)
    %IS_EYE Check if the node is a constant identity matrix.
    %
    %  bool = IS_EYE(self)
    %
    %
    %Only recognizes constants created as an identity (MX.eye, DM.eye); a dense
    %constant that happens to equal the identity is not detected. A 1-by-1
    %constant one counts.
    %
    %::
    %
    %  >> MX.eye(2).is_eye(), MX(DM([1 0; 0 1])).is_eye(), MX(1).is_eye()
    %  1
    %  0
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qu
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2065
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1029-L1031 
    %
      [varargout{1:nargout}] = casadiMEX(687, self, varargin{:});
    end
    function varargout = is_zero(self,varargin)
    %IS_ZERO Check if the node is a constant zero (false negatives are possible)
    %
    %  bool = IS_ZERO(self)
    %
    %
    %True for constants with all nonzeros zero and for any matrix without
    %nonzeros, whether symbolic or not. Expressions that simplify to zero (x - x,
    %0*x) are folded to a constant at construction and therefore report true.
    %
    %::
    %
    %  >> x = MX.sym('x'); e = x - x;
    %  >> MX(0).is_zero(), MX(2, 2).is_zero(), e.is_zero(), x.is_zero()
    %  1
    %  1
    %  1
    %  0
    %  >> MX.sym('e', 2, 0).is_zero()
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2107
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1033-L1039 
    %
      [varargout{1:nargout}] = casadiMEX(688, self, varargin{:});
    end
    function varargout = is_one(self,varargin)
    %IS_ONE Check if the node is a constant with all nonzeros one (false negatives
    %
    %  bool = IS_ONE(self)
    %
    %possible)
    %
    %Structural zeros are ignored: MX(Sparsity.lower(2)) is not "one" because
    %it has structural zeros that would be zero when densified.
    %
    %::
    %
    %  >> MX(1).is_one(), MX.ones(2, 2).is_one(), MX(Sparsity.lower(2)).is_one()
    %  1
    %  1
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2139
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1041-L1043 
    %
      [varargout{1:nargout}] = casadiMEX(689, self, varargin{:});
    end
    function varargout = is_minus_one(self,varargin)
    %IS_MINUS_ONE Check if the node is a constant with all nonzeros -1 (false negatives
    %
    %  bool = IS_MINUS_ONE(self)
    %
    %possible)
    %
    %::
    %
    %  >> m = -MX(1);
    %  >> MX(-1).is_minus_one(), m.is_minus_one(), MX(1).is_minus_one()
    %  1
    %  1
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qx
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2168
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1045-L1047 
    %
      [varargout{1:nargout}] = casadiMEX(690, self, varargin{:});
    end
    function varargout = is_half(self,varargin)
    %IS_HALF Check if the node is a constant with all nonzeros 0.5 (false negatives
    %
    %  bool = IS_HALF(self)
    %
    %possible)
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ep
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2173
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1049-L1051 
    %
      [varargout{1:nargout}] = casadiMEX(691, self, varargin{:});
    end
    function varargout = is_value(self,varargin)
    %IS_VALUE Check if the node is a constant with all nonzeros equal to ``val``.
    %
    %  bool = IS_VALUE(self, double val)
    %
    %
    %False negatives are possible: only constant nodes are inspected; symbolic
    %expressions always give false.
    %
    %::
    %
    %  >> MX(3).is_value(3), MX(DM([3; 3])).is_value(3)
    %  1
    %  1
    %  >> MX(DM([3; 4])).is_value(3)
    %  0
    %  >> MX.sym('x').is_value(3)
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2eq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2212
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1053-L1055 
    %
      [varargout{1:nargout}] = casadiMEX(692, self, varargin{:});
    end
    function varargout = is_inf(self,varargin)
    %IS_INF Check if the node is a constant with all nonzeros +inf (false negatives
    %
    %  bool = IS_INF(self)
    %
    %possible)
    %
    %::
    %
    %  >> MX.inf().is_inf(), MX.inf(2, 2).is_inf(), MX(1).is_inf()
    %  1
    %  1
    %  0
    %  
    %
    %See also: is_minus_inf, MX.inf
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2e1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2242
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1073-L1075 
    %
      [varargout{1:nargout}] = casadiMEX(693, self, varargin{:});
    end
    function varargout = is_minus_inf(self,varargin)
    %IS_MINUS_INF Check if the node is a constant with all nonzeros -inf (false negatives
    %
    %  bool = IS_MINUS_INF(self)
    %
    %possible)
    %
    %::
    %
    %  >> m = -MX.inf();
    %  >> m.is_minus_inf(), MX.inf().is_minus_inf()
    %  1
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2e2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2270
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1077-L1079 
    %
      [varargout{1:nargout}] = casadiMEX(694, self, varargin{:});
    end
    function varargout = is_transpose(self,varargin)
    %IS_TRANSPOSE Check if the node is a transpose operation.
    %
    %  bool = IS_TRANSPOSE(self)
    %
    %
    %The transpose of a scalar is the scalar itself and that of a vector is a
    %reshape, so only transposes of genuine matrices create a transpose node.
    %
    %::
    %
    %  >> A = MX.sym('A', 2, 2); At = A'; vt = MX.sym('v', 2)';
    %  >> At.is_transpose(), A.is_transpose(), vt.is_transpose()
    %  1
    %  0
    %  0
    %  
    %
    %See also: T
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qy
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2306
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1061-L1063 
    %
      [varargout{1:nargout}] = casadiMEX(695, self, varargin{:});
    end
    function varargout = is_regular(self,varargin)
    %IS_REGULAR Check that a constant node contains neither NaN nor Inf.
    %
    %  bool = IS_REGULAR(self)
    %
    %
    %Only defined for constant nodes; a symbolic expression raises an error.
    %
    %::
    %
    %  >> MX(1).is_regular(), MX.inf().is_regular()
    %  1
    %  0
    %  >> MX(DM([1; nan])).is_regular()
    %  0
    %  >> try, MX.sym('x').is_regular(); catch e, disp('error'); end
    %  error
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2q5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2350
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1065-L1071 
    %
      [varargout{1:nargout}] = casadiMEX(696, self, varargin{:});
    end
    function varargout = is_binary(self,varargin)
    %IS_BINARY Check if the node is an elementwise binary operation.
    %
    %  bool = IS_BINARY(self)
    %
    %
    %Elementwise operations with two operands (OP_ADD, OP_MUL, OP_POW,
    %comparisons, ...). Matrix products, concatenations and calls are not binary
    %nodes. Note that x + x and x*x are stored as unary nodes (doubling, square).
    %
    %::
    %
    %  >> x = MX.sym('x'); y = MX.sym('y'); A = MX.sym('A', 2, 2);
    %  >> a = x + y; b = x^y; c = A*A; d = x + x;
    %  >> a.is_binary(), b.is_binary(), c.is_binary(), d.is_binary()
    %  1
    %  1
    %  0
    %  0
    %  
    %
    %See also: is_unary, op
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2q6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2391
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L846-L848 
    %
      [varargout{1:nargout}] = casadiMEX(697, self, varargin{:});
    end
    function varargout = is_nonnegative(self,varargin)
    %IS_NONNEGATIVE Check if a value is always nonnegative (false negatives are allowed)
    %
    %  bool = IS_NONNEGATIVE(self)
    %
    %
    %Recognizes nonnegative constants and operations with a nonnegative range
    %such as squares, absolute values, exponentials and square roots.
    %
    %::
    %
    %  >> x = MX.sym('x');
    %  >> a = x^2; b = abs(x); c = exp(x);
    %  >> a.is_nonnegative(), b.is_nonnegative(), c.is_nonnegative()
    %  1
    %  1
    %  1
    %  >> x.is_nonnegative(), MX(-3).is_nonnegative(), MX(0).is_nonnegative()
    %  0
    %  0
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2e3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2434
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1057-L1059 
    %
      [varargout{1:nargout}] = casadiMEX(698, self, varargin{:});
    end
    function varargout = is_unary(self,varargin)
    %IS_UNARY Check if the node is an elementwise unary operation.
    %
    %  bool = IS_UNARY(self)
    %
    %
    %OP_SIN, OP_NEG, OP_SQ, ... Transposes, reshapes and projections are not
    %unary nodes even though they have one dependency.
    %
    %::
    %
    %  >> x = MX.sym('x'); A = MX.sym('A', 2, 2);
    %  >> a = sin(x); b = -x; c = A';
    %  >> a.is_unary(), b.is_unary(), x.is_unary(), c.is_unary()
    %  1
    %  1
    %  0
    %  0
    %  
    %
    %See also: is_binary, op
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2q7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2473
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L850-L852 
    %
      [varargout{1:nargout}] = casadiMEX(699, self, varargin{:});
    end
    function varargout = op(self,varargin)
    %OP Get the operation type of the node.
    %
    %  int = OP(self)
    %
    %
    %Returns one of the OP_* constants. Every node, not only elementwise
    %operations, has an operation code (OP_PARAMETER, OP_CONST, OP_CALL,
    %OP_MTIMES, OP_GETNONZEROS, ...). Function print_operator shows the symbol of
    %an operation.
    %
    %::
    %
    %  >> x = MX.sym('x'); e = x + 1;
    %  >> x.op() == OP_PARAMETER, e.op() == OP_ADD, MX(1).op() == OP_CONST
    %  1
    %  1
    %  1
    %  >> print_operator(x + 1, {'a', 'b'})
    %  (a+b)
    %  
    %
    %See also: is_op, print_operator
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2q8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2517
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L854-L856 
    %
      [varargout{1:nargout}] = casadiMEX(700, self, varargin{:});
    end
    function varargout = info(self,varargin)
    %INFO Obtain information about the node as a dictionary.
    %
    %  struct = INFO(self)
    %
    %
    %The contents depend on the node type; most nodes return an empty dictionary.
    %For example, a slicing node reports the slice it takes.
    %
    %::
    %
    %  >> X = MX.sym('X', 2, 2);
    %  >> e = X(1, 2); s = e.info();
    %  >> s.slice
    %  start: 2
    %  step: 1
    %  stop: 3
    %  >> isempty(fieldnames(X.info()))
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2q9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2559
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L858-L860 
    %
      [varargout{1:nargout}] = casadiMEX(701, self, varargin{:});
    end
    function varargout = serialize(self,varargin)
    %SERIALIZE Serialize the expression to a stream.
    %
    %  SERIALIZE(self, casadi::SerializingStream & s)
    %
    %
    %From Python, serialize through StringSerializer, FileSerializer or pickle
    %within a pickle context; the stream object is not constructed directly.
    %
    %::
    %
    %  >> x = MX.sym('x');
    %  >> s = StringSerializer();
    %  >> s.pack(x + 1);
    %  >> d = StringDeserializer(s.encode());
    %  >> d.unpack()
    %  (1+x)
    %  
    %
    %See also: deserialize, StringSerializer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_qz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2602
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L862-L864 
    %
      [varargout{1:nargout}] = casadiMEX(702, self, varargin{:});
    end
    function varargout = get_temp(self,varargin)
    %GET_TEMP 
    %
    %  int = GET_TEMP(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(704, self, varargin{:});
    end
    function varargout = set_temp(self,varargin)
    %SET_TEMP 
    %
    %  SET_TEMP(self, int t)
    %
    %
      [varargout{1:nargout}] = casadiMEX(705, self, varargin{:});
    end
    function varargout = nzref(self,varargin)
    %NZREF 
    %
    %  MX = NZREF(self, Sparsity sp, [int] nz)
    %
    %
      [varargout{1:nargout}] = casadiMEX(711, self, varargin{:});
    end
    function varargout = get(self,varargin)
    %GET 
    %
    %  MX = GET(self, bool ind1, int rr)
    %  MX = GET(self, bool ind1, Sparsity sp)
    %  MX = GET(self, bool ind1, Slice rr)
    %  MX = GET(self, bool ind1, IM rr)
    %  MX = GET(self, bool ind1, MX rr)
    %  MX = GET(self, bool ind1, int rr, int cc)
    %  MX = GET(self, bool ind1, int rr, Slice cc)
    %  MX = GET(self, bool ind1, Slice rr, int cc)
    %  MX = GET(self, bool ind1, Slice rr, Slice cc)
    %  MX = GET(self, bool ind1, Slice rr, IM cc)
    %  MX = GET(self, bool ind1, Slice rr, MX cc)
    %  MX = GET(self, bool ind1, IM rr, Slice cc)
    %  MX = GET(self, bool ind1, IM rr, IM cc)
    %  MX = GET(self, bool ind1, MX rr, Slice cc)
    %  MX = GET(self, bool ind1, MX rr, MX cc)
    %
    %
    %.......
    %
    %::
    %
    %  GET(self, bool ind1, int rr)
    %  GET(self, bool ind1, Sparsity sp)
    %  GET(self, bool ind1, IM rr)
    %  GET(self, bool ind1, MX rr)
    %  GET(self, bool ind1, int rr, int cc)
    %  GET(self, bool ind1, int rr, Slice cc)
    %  GET(self, bool ind1, Slice rr, int cc)
    %  GET(self, bool ind1, Slice rr, IM cc)
    %  GET(self, bool ind1, Slice rr, MX cc)
    %  GET(self, bool ind1, IM rr, Slice cc)
    %  GET(self, bool ind1, IM rr, IM cc)
    %  GET(self, bool ind1, MX rr, Slice cc)
    %  GET(self, bool ind1, MX rr, MX cc)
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
    %Get a submatrix by linear index (what x[k] does)
    %
    %Backs single-index subscripting. Elements are addressed in column- major
    %order over all numel() entries, including structural zeros. Indices may be
    %negative (counted from the end); out-of-range indices raise an error. The
    %result is a new GetNonzeros node referencing the selected nonzeros of this
    %expression; a structural zero is returned as an empty-sparsity constant.
    %Accepted index types: integer, slice, list of integers, list of booleans
    %(mask), integer DM, Sparsity pattern of the same shape (returns the
    %projection on that pattern) and MX (a symbolic index into the nonzeros of a
    %dense expression, evaluated at run time with truncation and NaN for out-of-
    %range values).
    %
    %
    %
    %Parameters:
    %    ind1: True for 1-based indices (MATLAB), false for 0-based
    %    rr: Element indices
    %
    %::
    %
    %  >> X = MX.sym('X', 3, 3);
    %  >> a = X(5); b = X(end); c = X([1, 5]); d = X([2; 3]);
    %  >> a, b, c, size(d)
    %  X[4]
    %  X[8]
    %  X[:8:4]
    %  2 1
    %  >> try, X(10); catch e, disp('out of bounds'); end
    %  out of bounds
    %  >> S = MX.sym('S', Sparsity.lower(2));
    %  >> e = S(3);
    %  >> e, e.nnz()
    %  00
    %  0
    %  >> X(Sparsity.lower(3))
    %  project(X)
    %  >> k = MX.sym('k'); v = MX.sym('v', 4);
    %  >> f = Function('f', {v, k}, {v(k)});
    %  >> v(k), f(DM([10; 20; 30; 40]), 2.7)
    %  v[(k-1)]
    %  20
    %  
    %
    %See also: set, get_nz, nz
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2qa
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2887
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L184-L187 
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
    %Get a submatrix by row and column index (what x[i, j] does)
    %
    %Backs two-index subscripting. ``rr`` and ``cc`` select rows and columns
    %(integer, slice, list, integer DM); the result has shape len(rr)-by-len(cc)
    %and the corresponding part of the sparsity pattern. Out-of-range indices
    %raise an error. An MX index is only allowed for dense expressions and
    %selects at run time.
    %
    %::
    %
    %  >> X = MX.sym('X', 3, 3);
    %  >> a = X(1, 2); b = X(2, :); c = X([1 3], [1 3]);
    %  >> a, size(b), size(c)
    %  X[3]
    %  1 3
    %  2 2
    %  >> S = MX.sym('S', Sparsity.lower(3));
    %  >> a = S(:, 1); b = S(1, 3);
    %  >> a.sparsity(), b.nnz()
    %  3x1
    %  0
    %  >> k = MX.sym('k');
    %  >> X(k, 2)
    %  X[((k-1);3)]
    %  
    %
    %See also: set
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2qb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2951
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L154-L157 
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(712, self, varargin{:});
    end
    function varargout = set(self,varargin)
    %SET 
    %
    %  SET(self, MX m, bool ind1, Sparsity sp)
    %  SET(self, MX m, bool ind1, Slice rr)
    %  SET(self, MX m, bool ind1, IM rr)
    %  SET(self, MX m, bool ind1, Slice rr, Slice cc)
    %  SET(self, MX m, bool ind1, Slice rr, IM cc)
    %  SET(self, MX m, bool ind1, IM rr, Slice cc)
    %  SET(self, MX m, bool ind1, IM rr, IM cc)
    %
    %
    %.......
    %
    %::
    %
    %  SET(self, MX m, bool ind1, Sparsity sp)
    %  SET(self, MX m, bool ind1, IM rr)
    %  SET(self, MX m, bool ind1, Slice rr, IM cc)
    %  SET(self, MX m, bool ind1, IM rr, Slice cc)
    %  SET(self, MX m, bool ind1, IM rr, IM cc)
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
    %  SET(self, MX m, bool ind1, Slice rr)
    %
    %
    %
    %Assign to a submatrix by linear index (what x[k] = m does)
    %
    %Expressions are immutable: assignment rebinds this object to a new
    %SetNonzeros node whose dependencies are the old expression and ``m``.
    %Expressions built earlier from the old value are unaffected, but a second
    %name bound to the same object (Y0 = Y) sees the new node; copy the handle
    %with MX(Y) to keep the old value. The sparsity pattern grows to include the
    %assigned elements; assigning a sparse ``m`` first erases the targeted
    %elements. ``m`` must have the shape of the index set, be a scalar
    %(broadcast), or be its transpose when the index set is a vector; anything
    %else raises a dimension mismatch error. A Sparsity index assigns to the
    %nonzero positions of that pattern. An MX index is only supported for the
    %nonzero (x.nz[k]) form.
    %
    %::
    %
    %  >> Y = MX.sym('Y', 3, 3);
    %  >> alias = Y; copy = MX(Y); twice = 2*Y;
    %  >> Y(5) = 5;
    %  >> Y, Y.n_dep(), Y.dep(0), Y.dep(1)
    %  (Y[4] = 5)
    %  2
    %  Y
    %  5
    %  >> alias, copy, twice
    %  (Y[4] = 5)
    %  Y
    %  (2.*Y)
    %  >> Z = MX(3, 3);
    %  >> Z([1, 9]) = MX.sym('a', 2);
    %  >> Z.sparsity()
    %  3x3,2nz
    %  >> Y = MX.sym('Y', 3, 3);
    %  >> Y(Sparsity.lower(3)) = 1;
    %  >> Y
    %  (Y[0, 1, 2, 4, 5, 8] = ones(6x1))
    %  
    %
    %See also: get, set_nz
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2qc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L3049
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L316-L319 
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SET(self, MX m, bool ind1, Slice rr, Slice cc)
    %
    %
    %
    %Assign to a submatrix by row and column index (what x[i, j] = m does)
    %
    %Same semantics as the single-index form. ``m`` must be len(rr)-by-len(cc), a
    %scalar, or the transpose of a vector block.
    %
    %::
    %
    %  >> Y = MX.sym('Y', 3, 3);
    %  >> Y(:, 1) = MX.sym('c', 1, 3);
    %  >> Y
    %  (Y[:3] = c')
    %  >> Y(1:2, 1:2) = 0;
    %  >> Y.sparsity()
    %  3x3
    %  >> try, Y(:, 1) = MX.sym('d', 2); catch e, disp('dimension mismatch'); end
    %  dimension mismatch
    %  
    %
    %See also: get
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2qd
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L3112
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L237-L240 
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(713, self, varargin{:});
    end
    function varargout = get_nz(self,varargin)
    %GET_NZ 
    %
    %  MX = GET_NZ(self, bool ind1, int kk)
    %  MX = GET_NZ(self, bool ind1, Slice kk)
    %  MX = GET_NZ(self, bool ind1, IM kk)
    %  MX = GET_NZ(self, bool ind1, MX kk)
    %  MX = GET_NZ(self, bool ind1, Slice inner, MX outer)
    %  MX = GET_NZ(self, bool ind1, MX inner, Slice outer)
    %  MX = GET_NZ(self, bool ind1, MX inner, MX outer)
    %
    %
    %.......
    %
    %::
    %
    %  GET_NZ(self, bool ind1, int kk)
    %  GET_NZ(self, bool ind1, IM kk)
    %  GET_NZ(self, bool ind1, MX kk)
    %  GET_NZ(self, bool ind1, Slice inner, MX outer)
    %  GET_NZ(self, bool ind1, MX inner, Slice outer)
    %  GET_NZ(self, bool ind1, MX inner, MX outer)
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
    %  GET_NZ(self, bool ind1, Slice kk)
    %
    %
    %
    %Get a set of nonzeros (what x.nz[k] does)
    %
    %Indexes the nnz() nonzeros directly, skipping structural zeros, in column-
    %major order. Negative indices count from the end; out-of-range indices raise
    %an error. An MX index (or an inner/outer pair of indices) creates a
    %parametric lookup that is resolved at evaluation time; such a node has no
    %derivative with respect to the index. For dense expressions x[k] and x.nz[k]
    %coincide.
    %
    %::
    %
    %  >> S = MX.sym('S', Sparsity.lower(3));
    %  >> a = S.get_nz(true, 2); b = S.get_nz(true, Slice());
    %  >> a, size(b), S.nnz()
    %  S[1]
    %  6 1
    %  6
    %  >> k = MX.sym('k');
    %  >> S.get_nz(true, k)
    %  S[(k-1)]
    %  >> size(MX.sym('x', 2, 2).get_nz(true, []))
    %  0 0
    %  
    %
    %See also: set_nz, get
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2qe
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L3172
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L406-L409 
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(714, self, varargin{:});
    end
    function varargout = set_nz(self,varargin)
    %SET_NZ 
    %
    %  SET_NZ(self, MX m, bool ind1, int kk)
    %  SET_NZ(self, MX m, bool ind1, Slice kk)
    %  SET_NZ(self, MX m, bool ind1, IM kk)
    %  SET_NZ(self, MX m, bool ind1, MX kk)
    %
    %
    %.......
    %
    %::
    %
    %  SET_NZ(self, MX m, bool ind1, int kk)
    %  SET_NZ(self, MX m, bool ind1, IM kk)
    %  SET_NZ(self, MX m, bool ind1, MX kk)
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
    %  SET_NZ(self, MX m, bool ind1, Slice kk)
    %
    %
    %
    %Assign to a set of nonzeros (what x.nz[k] = m does)
    %
    %Rebinds this object to a SetNonzeros node; the sparsity pattern is
    %unchanged. ``m`` must have as many nonzeros as the index set or be a scalar.
    %With an MX index the assignment is parametric and resolved at evaluation
    %time.
    %
    %::
    %
    %  >> Y = MX.sym('Y', 3, 3);
    %  >> Y.set_nz(7, true, 1);
    %  >> Y
    %  (Y[0] = 7)
    %  >> k = MX.sym('k');
    %  >> Y.set_nz(8, true, k);
    %  >> Y, Y.is_op(OP_SETNONZEROS_PARAM)
    %  ((Y[0] = 7)[(k-1)] = 8)
    %  1
    %  
    %
    %See also: get_nz, set
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2qf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L3235
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L464-L467 
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(715, self, varargin{:});
    end
    function varargout = printme(self,varargin)
    %PRINTME Return the expression with the side effect of printing its value with a tag.
    %
    %  MX = PRINTME(self, MX b)
    %
    %
    %Returns an expression equal to this one; when it is evaluated, every nonzero
    %is printed to standard output as "|> b : value", where ``b`` is a scalar
    %expression evaluated alongside it (an identifier for the print). Useful to
    %trace values inside a Function. The printing is not part of the returned
    %value and not seen by the doctest runner's output capture.
    %
    %::
    %
    %  >> x = MX.sym('x'); y = MX.sym('y');
    %  >> e = x.printme(y);
    %  >> e, e.is_op(OP_PRINTME)
    %  printme(x,y)
    %  1
    %  
    %
    %See also: monitor, attachAssert
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2qh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L3667
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L742-L744 
    %
      [varargout{1:nargout}] = casadiMEX(721, self, varargin{:});
    end
    function varargout = attachAssert(self,varargin)
    %ATTACHASSERT Return the expression with a run-time assertion attached.
    %
    %  MX = ATTACHASSERT(self, MX y, char fail_message)
    %
    %
    %The result is equal to this expression, but when it is evaluated the scalar
    %expression ``y`` is evaluated too and a runtime error with ``fail_message``
    %is raised unless ``y`` equals 1. Useful to check preconditions inside a
    %Function. A non-scalar ``y`` raises an error at construction.
    %
    %::
    %
    %  >> x = MX.sym('x');
    %  >> e = x.attachAssert(x > 0, 'x must be positive');
    %  >> e
    %  assertion(x, (0<x))
    %  >> f = Function('f', {x}, {e});
    %  >> f(1)
    %  1
    %  >> try, f(-1); catch err, disp('assertion error'); end
    %  assertion error
    %  
    %
    %See also: monitor, printme
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_rg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4740
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L746-L751 
    %
      [varargout{1:nargout}] = casadiMEX(722, self, varargin{:});
    end
    function varargout = monitor(self,varargin)
    %MONITOR Return the expression with the side effect of printing its value.
    %
    %  MX = MONITOR(self, char comment)
    %
    %
    %When the returned expression is evaluated, ``comment`` followed by the
    %nonzeros is printed to standard output. The value is unchanged. A matrix
    %without nonzeros is returned as is.
    %
    %::
    %
    %  >> x = MX.sym('x');
    %  >> e = x.monitor('value of x');
    %  >> e, e.is_op(OP_MONITOR)
    %  monitor(x, value of x)
    %  1
    %  
    %
    %See also: printme, dump, attachAssert
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_rh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4779
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L753-L755 
    %
      [varargout{1:nargout}] = casadiMEX(723, self, varargin{:});
    end
    function varargout = dump(self,varargin)
    %DUMP Return the expression with the side effect of writing its value to a file.
    %
    %  MX = DUMP(self, char base_filename, struct opts)
    %
    %
    %Each evaluation writes the value to a new file named after ``base_filename``
    %and a running counter. The value is unchanged. A matrix without nonzeros is
    %returned as is.
    %
    %
    %
    %Parameters:
    %    base_filename: Prefix of the file names
    %    opts: "dir" (directory, default "."), "format" (file format, default "mtx", Matrix Market), "verbose" (print the file name on each dump, default false). Unknown keys raise an error.
    %
    %
    %
    %See also: monitor, reset_dump_count
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2f9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4795
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L757-L759 
    %
      [varargout{1:nargout}] = casadiMEX(724, self, varargin{:});
    end
    function varargout = reset_dump_count(self,varargin)
    %RESET_DUMP_COUNT Reset the file counter of a dump node; raises an error on any other node.
    %
    %  RESET_DUMP_COUNT(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4798
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L761-L764 
    %
      [varargout{1:nargout}] = casadiMEX(725, self, varargin{:});
    end
    function varargout = T(self,varargin)
    %T Transpose the matrix.
    %
    %  MX = T(self)
    %
    %
    %In Python use the property x.T. Scalars are returned as is, vectors become a
    %reshape node and matrices a transpose node. Transposing twice returns the
    %original node.
    %
    %::
    %
    %  >> A = MX.sym('A', 2, 3);
    %  >> At = A';
    %  >> At, size(At), At'
    %  A'
    %  3 2
    %  A
    %  
    %
    %See also: is_transpose, transpose
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2qn
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4836
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1098-L1100 
    %
      [varargout{1:nargout}] = casadiMEX(726, self, varargin{:});
    end
    function varargout = mapping(self,varargin)
    %MAPPING Get the nonzero mapping of a GetNonzeros or SetNonzeros node.
    %
    %  IM = MAPPING(self)
    %
    %
    %For a slicing node (x[...], x.nz[...]) returns the indices of the nonzeros
    %of the dependency that make up the result; for an assignment node, the
    %target indices. Any other node raises an error.
    %
    %::
    %
    %  >> X = MX.sym('X', 3, 3);
    %  >> a = X(1, 2); b = X(:, 2);
    %  >> a.mapping(), b.mapping()
    %  3
    %  [3, 4, 5]
    %  >> try, X.mapping(); catch e, disp('error'); end
    %  error
    %  
    %
    %See also: info
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ri
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4886
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L889-L891 
    %
      [varargout{1:nargout}] = casadiMEX(727, self, varargin{:});
    end
    function varargout = eval_mx(self,varargin)
    %EVAL_MX Re-apply the operation of this node to new dependencies.
    %
    %  {MX} = EVAL_MX(self, {MX} arg, [bool] unique)
    %
    %
    %Creates the same operation as this node, applied to ``arg`` instead of the
    %node's own dependencies, with the usual simplifications. ``arg`` must have
    %exactly n_dep() entries of matching shapes; a mismatch is a developer error.
    %Symbolic primitives and constants return the node itself. Call nodes are re-
    %called with the new arguments; OutputNodes cannot be evaluated this way.
    %Mainly useful for writing graph transformations.
    %
    %
    %
    %Parameters:
    %    arg: New dependencies
    %    unique: Internal hints that the arguments are not referenced elsewhere; leave empty
    %
    %
    %
    %Returns:
    %    List with n_out() results
    %
    %::
    %
    %  >> x = MX.sym('x'); y = MX.sym('y');
    %  >> e = x * y; r = e.eval_mx({MX(2), MX(3)});
    %  >> numel(r), r{1}
    %  1
    %  6
    %  >> e = x + y; r = e.eval_mx({y, x});
    %  >> r{1}
    %  (y+x)
    %  >> v = MX.sym('v', 3); e = v(2); r = e.eval_mx({MX([4; 5; 6])});
    %  >> r{1}
    %  [4, 5, 6][1]
    %  
    %
    %See also: dep, n_dep, graph_substitute
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_rn
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L5110
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L3216-L3226 
    %
      [varargout{1:nargout}] = casadiMEX(733, self, varargin{:});
    end
    function varargout = paren_asgn(self,varargin)
    %PAREN_ASGN 
    %
    %  PAREN_ASGN(self, MX m, Sparsity sp)
    %  PAREN_ASGN(self, MX m, IM rr)
    %  PAREN_ASGN(self, MX m, char rr)
    %  PAREN_ASGN(self, MX m, IM rr, IM cc)
    %  PAREN_ASGN(self, MX m, IM rr, char cc)
    %  PAREN_ASGN(self, MX m, char rr, IM cc)
    %  PAREN_ASGN(self, MX m, char rr, char cc)
    %
    %
      [varargout{1:nargout}] = casadiMEX(734, self, varargin{:});
    end
    function varargout = setbrace(self,varargin)
    %SETBRACE 
    %
    %  SETBRACE(self, MX m, IM rr)
    %  SETBRACE(self, MX m, char rr)
    %
    %
      [varargout{1:nargout}] = casadiMEX(735, self, varargin{:});
    end
    function varargout = end(self,varargin)
    %END 
    %
    %  int = END(self, int i, int n)
    %
    %
      [varargout{1:nargout}] = casadiMEX(736, self, varargin{:});
    end
    function varargout = ctranspose(self,varargin)
    %CTRANSPOSE 
    %
    %  MX = CTRANSPOSE(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(737, self, varargin{:});
    end
    function varargout = find(varargin)
    %FIND Find the index of the first nonzero entry of a vector.
    %
    %  MX = FIND(MX x)
    %
    %
    %Returns a 1-by-1 expression that evaluates to the index of the first entry
    %of ``x`` whose value is not zero, or to the length of ``x`` when all entries
    %are zero. Structural zeros are skipped. The result is piecewise constant, so
    %its derivative is zero. ``x`` must be a column or row vector; matrices raise
    %an error.
    %
    %::
    %
    %  >> v = MX.sym('v', 3);
    %  >> f = Function('f', {v}, {find(v)});
    %  >> size(find(v)), f(DM([0; 3; 1])), f(DM([0; 0; 0]))
    %  1 1
    %  1
    %  3
    %  >> evalf(find(MX(DM(Sparsity.unit(3, 2), 1))))
    %  2
    %  >> try, find(MX.sym('A', 2, 2)); catch e, disp('argument must be vector'); end
    %  argument must be vector
    %  
    %
    %See also: low
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_r7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L3732
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L3732-L3734 
    %
     [varargout{1:nargout}] = casadiMEX(738, varargin{:});
    end
    function varargout = low(varargin)
    %LOW Find the interval of a sorted grid that contains each query value.
    %
    %  MX = LOW(MX v, MX p, struct options)
    %
    %
    %For each entry p_i of ``p``, returns the index k such that v[k] <= p_i <
    %v[k+1] for the ascending grid ``v``, clipped to [0, len(v)-2] so that values
    %outside the grid map to the first or last interval. This is the lookup step
    %of linear interpolation. The result has the shape of ``p`` and is piecewise
    %constant, so its derivative is zero.
    %
    %
    %
    %Parameters:
    %    v: Dense ascending grid, vector
    %    p: Query values, dense vector
    %    options: "lookup_mode": "linear" (scan), "binary" (bisection), "exact" (assumes an equidistant grid and computes the index arithmetically) or "auto" (default: "binary" for grids longer than 100 entries, else "linear"). Any other key or mode raises an error.
    %
    %::
    %
    %  >> g = MX.sym('g', 4); p = MX.sym('p', 5);
    %  >> f = Function('f', {g, p}, {low(g, p)});
    %  >> f(DM([0; 1; 2; 3]), DM([-1; 0; 1.5; 3; 4]))
    %  [0, 0, 1, 2, 2]
    %  >> J = jacobian(low(g, p), p);
    %  >> J.nnz()
    %  0
    %  >> try, low(g, p, struct('lookup_mode', 'foo')); catch e, disp('invalid lookup mode'); end
    %  invalid lookup mode
    %  
    %
    %See also: find, interpn_linear, interpolant
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_r8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L3802
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L3802-L3804 
    %
     [varargout{1:nargout}] = casadiMEX(739, varargin{:});
    end
    function varargout = inv_node(varargin)
    %INV_NODE Symbolic matrix inverse node.
    %
    %  MX = INV_NODE(MX x)
    %
    %
    %Creates a single node representing the inverse of the square matrix ``x``.
    %The node defines its derivatives (via -inv(x) dx inv(x)) but cannot be
    %evaluated numerically or expanded to SX; it is meant as a placeholder in
    %symbolic manipulations. For an inverse that can be evaluated use inv or
    %solve.
    %
    %::
    %
    %  >> A = MX.sym('A', 2, 2);
    %  >> e = inv_node(A); J = jacobian(e, A);
    %  >> e, e.is_op(OP_INVERSE), size(J)
    %  inv(A)
    %  1
    %  4 4
    %  >> try, inv_node(MX.sym('B', 2, 3)); catch e, disp('must be square'); end
    %  must be square
    %  
    %
    %See also: inv, solve
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_re
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4393
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4393-L4395 
    %
     [varargout{1:nargout}] = casadiMEX(740, varargin{:});
    end
    function varargout = brace(self,varargin)
    %BRACE 
    %
    %  MX = BRACE(self, IM rr)
    %  MX = BRACE(self, MX rr)
    %  MX = BRACE(self, char rr)
    %
    %
      [varargout{1:nargout}] = casadiMEX(741, self, varargin{:});
    end
    function varargout = brace_asgn(self,varargin)
    %BRACE_ASGN 
    %
    %  BRACE_ASGN(self, MX m, MX rr)
    %
    %
      [varargout{1:nargout}] = casadiMEX(742, self, varargin{:});
    end
    function varargout = paren(self,varargin)
    %PAREN 
    %
    %  MX = PAREN(self, Sparsity sp)
    %  MX = PAREN(self, IM rr)
    %  MX = PAREN(self, MX rr)
    %  MX = PAREN(self, char rr)
    %  MX = PAREN(self, IM rr, IM cc)
    %  MX = PAREN(self, IM rr, char cc)
    %  MX = PAREN(self, MX rr, MX cc)
    %  MX = PAREN(self, MX rr, char cc)
    %  MX = PAREN(self, char rr, IM cc)
    %  MX = PAREN(self, char rr, MX cc)
    %  MX = PAREN(self, char rr, char cc)
    %
    %
      [varargout{1:nargout}] = casadiMEX(743, self, varargin{:});
    end
    function varargout = numel(self,varargin)
    %NUMEL 
    %
    %  int = NUMEL(self)
    %  int = NUMEL(self, int k)
    %  int = NUMEL(self, [int] k)
    %  int = NUMEL(self, MX k)
    %  int = NUMEL(self, char rr)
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
    %  NUMEL(self, MX k)
    %  NUMEL(self, char rr)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(744, self, varargin{:});
    end
    function self = MX(varargin)
    %MX 
    %
    %  new_obj = MX()
    %  new_obj = MX(Sparsity sp)
    %  new_obj = MX(double x)
    %  new_obj = MX(DM x)
    %  new_obj = MX(int nrow, int ncol)
    %  new_obj = MX(Sparsity sp, MX val)
    %  new_obj = MX(Sparsity sp, char fname)
    %  new_obj = MX(DM val, char name)
    %
    %
    %.......
    %
    %::
    %
    %  MX()
    %
    %
    %
    %Default constructor: a 0-by-0 constant.
    %
    %The result is an empty constant, not a symbolic primitive (use MX.sym for
    %that).
    %
    %::
    %
    %  >> MX(), size(MX()), MX().is_constant()
    %  0x0
    %  0 0
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_q0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L180
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L61-L63 
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  MX(Sparsity sp)
    %
    %
    %
    %Create a constant with a given sparsity pattern and all nonzeros equal to
    %one.
    %
    %Same as MX::ones(sp).
    %
    %::
    %
    %  >> MX(Sparsity.lower(2))
    %  ones(2x2,3nz)
    %  >> evalf(MX(Sparsity.lower(2)))
    %  [[1, 00],
    %   [1, 1]]
    %  
    %
    %See also: MX.ones
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_q3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L274
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L107-L109 
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  MX(double x)
    %
    %
    %
    %Create a 1-by-1 constant (also used for implicit conversion from a number)
    %
    %::
    %
    %  >> c = MX(3.5);
    %  >> c, c.is_constant(), size(c), c.to_double()
    %  3.5
    %  1
    %  1 1
    %  3.5000
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_q6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L455
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L73-L75 
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  MX(DM x)
    %  MX(DM val, char name)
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
    %  MX(int nrow, int ncol)
    %
    %
    %
    %Create a sparse matrix with all structural zeros.
    %
    %The result is a constant of shape ``nrow-by-ncolwithout`` any nonzeros. It
    %is the usual starting point for building a matrix by assignment: assigning
    %to an element grows the sparsity pattern.
    %
    %::
    %
    %  >> Z = MX(2, 3);
    %  >> Z, Z.nnz(), Z.is_zero()
    %  zeros(2x3,0nz)
    %  0
    %  1
    %  >> Z(2, 3) = MX.sym('x');
    %  >> Z.sparsity()
    %  2x3,1nz
    %  
    %
    %See also: MX.zeros, MX.sym
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_q1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L226
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L111-L113 
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  MX(Sparsity sp, MX val)
    %
    %
    %
    %Construct a matrix with a given sparsity pattern and given nonzeros.
    %
    %
    %
    %Parameters:
    %    sp: Sparsity pattern of the result
    %    val: Either a scalar, which is repeated over all nonzeros of ``sp``, or a column vector with exactly sp.nnz() entries, which become the nonzeros of the result in column-major order. A matrix whose shape is a reshape of ``sp`` is reshaped. Anything else is an error.
    %
    %``val`` may be symbolic; the result is then an expression, not a constant.
    %
    %::
    %
    %  >> v = MX.sym('v', 3);
    %  >> L = MX(Sparsity.lower(2), v);
    %  >> L.sparsity(), L.is_constant()
    %  2x2,3nz
    %  0
    %  >> f = Function('f', {v}, {L});
    %  >> f(DM([1; 2; 3]))
    %  [[1, 00],
    %   [2, 3]]
    %  >> evalf(MX(Sparsity.lower(2), MX(7)))
    %  [[7, 00],
    %   [7, 7]]
    %  
    %
    %See also: MX.sym, sparsity_cast
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_q4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L340
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L85-L105 
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  MX(Sparsity sp, char fname)
    %
    %
    %
    %Construct a constant whose nonzeros are read from a text file.
    %
    %The file must contain exactly sp.nnz() whitespace-separated numbers, giving
    %the nonzeros in column-major order; otherwise an error is raised. In
    %generated C code the file is read at initialization time rather than
    %embedded in the source. The node cannot be converted with to_DM.
    %
    %
    %
    %Parameters:
    %    fname: Path of the file, read when the constructor runs
    %
    %::
    %
    %  >> try, MX(Sparsity.lower(2), 'no_such_file.txt'); catch e, disp('cannot open file'); end
    %  cannot open file
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_q5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L380
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L123-L125 
    %
    %.............
    %
    %
      self@casadi.GenericExpressionCommon(SwigRef.Null);
      self@casadi.PrintableCommon(SwigRef.Null);
      self@casadi.GenMX(SwigRef.Null);
      self@casadi.SharedObject(SwigRef.Null);
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(745, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
  end
  methods(Static)
    function varargout = type_name(varargin)
    %TYPE_NAME Get type name.
    %
    %  char = TYPE_NAME()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_pz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L150
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L150-L150 
    %
     [varargout{1:nargout}] = casadiMEX(651, varargin{:});
    end
    function varargout = deserialize(varargin)
    %DESERIALIZE Deserialize an expression from a stream, with type disambiguation.
    %
    %  MX = DESERIALIZE(casadi::DeserializingStream & s)
    %
    %
    %Counterpart of serialize; use StringDeserializer.unpack from Python.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_r0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2609
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L866-L868 
    %
     [varargout{1:nargout}] = casadiMEX(703, varargin{:});
    end
    function varargout = binary(varargin)
    %BINARY Create an elementwise binary or unary node from an operation code.
    %
    %  MX = BINARY(int op, MX x, MX y, bool unique_x, bool unique_y)
    %
    %
    %Low-level constructors behind the operators: MX.binary(OP_ADD, x, y) is x +
    %y. Operands must have the same shape, or one of them is a scalar, or one is
    %a horizontal repetition of the other (which is repmat-ed). The usual
    %simplifications are applied. An invalid operation code is not checked.
    %
    %
    %
    %Parameters:
    %    op: One of the OP_* constants
    %    unique_x, unique_y: Internal hints for in-place simplification; leave false
    %
    %::
    %
    %  >> x = MX.sym('x'); y = MX.sym('y');
    %  >> MX.binary(OP_ADD, x, y), MX.unary(OP_SIN, x)
    %  (x+y)
    %  sin(x)
    %  >> MX.binary(OP_ADD, MX.sym('V', 2, 4), MX.sym('W', 2, 2))
    %  (V+repmat(W, 2))
    %  >> v = MX.sym('v', 2); w = MX.sym('w', 3);
    %  >> try, MX.binary(OP_ADD, v, w); catch e, disp('dimension mismatch'); end
    %  dimension mismatch
    %  
    %
    %See also: op
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_r1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2679
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L534-L560 
    %
     [varargout{1:nargout}] = casadiMEX(706, varargin{:});
    end
    function varargout = unary(varargin)
    %UNARY Create an elementwise binary or unary node from an operation code.
    %
    %  MX = UNARY(int op, MX x, bool unique)
    %
    %
    %Low-level constructors behind the operators: MX.binary(OP_ADD, x, y) is x +
    %y. Operands must have the same shape, or one of them is a scalar, or one is
    %a horizontal repetition of the other (which is repmat-ed). The usual
    %simplifications are applied. An invalid operation code is not checked.
    %
    %
    %
    %Parameters:
    %    op: One of the OP_* constants
    %    unique_x, unique_y: Internal hints for in-place simplification; leave false
    %
    %::
    %
    %  >> x = MX.sym('x'); y = MX.sym('y');
    %  >> MX.binary(OP_ADD, x, y), MX.unary(OP_SIN, x)
    %  (x+y)
    %  sin(x)
    %  >> MX.binary(OP_ADD, MX.sym('V', 2, 4), MX.sym('W', 2, 2))
    %  (V+repmat(W, 2))
    %  >> v = MX.sym('v', 2); w = MX.sym('w', 3);
    %  >> try, MX.binary(OP_ADD, v, w); catch e, disp('dimension mismatch'); end
    %  dimension mismatch
    %  
    %
    %See also: op
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_r1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2681
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L562-L565 
    %
     [varargout{1:nargout}] = casadiMEX(707, varargin{:});
    end
    function varargout = inf(varargin)
    %INF 
    %
    %  MX = INF(int nrow, int ncol)
    %  MX = INF([int,int] rc)
    %  MX = INF(Sparsity sp)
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
    %Create a constant with all nonzeros +inf.
    %
    %Dense ``nrow-by-ncol``(default 1-by-1), or with the given sparsity pattern.
    %
    %::
    %
    %  >> MX.inf(), MX.inf(2, 1), MX.inf(Sparsity.lower(2))
    %  inf
    %  inf(2x1)
    %  inf(2x2,3nz)
    %  
    %
    %See also: is_inf, nan
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_r2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2715
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L587-L589 
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(708, varargin{:});
    end
    function varargout = nan(varargin)
    %NAN 
    %
    %  MX = NAN(int nrow, int ncol)
    %  MX = NAN([int,int] rc)
    %  MX = NAN(Sparsity sp)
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
    %Create a constant with all nonzeros NaN.
    %
    %Dense ``nrow-by-ncol``(default 1-by-1), or with the given sparsity pattern.
    %
    %::
    %
    %  >> MX.nan(), MX.nan(Sparsity.lower(2))
    %  nan
    %  nan(2x2,3nz)
    %  
    %
    %See also: inf
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_r3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2750
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L599-L601 
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(709, varargin{:});
    end
    function varargout = eye(varargin)
    %EYE Identity matrix constant of size ``n-by-n,`` with a diagonal sparsity
    %
    %  MX = EYE(int n)
    %
    %pattern.
    %
    %::
    %
    %  >> MX.eye(2), MX.eye(2).is_eye()
    %  ones(2x2,2nz)
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_r4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L2780
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L603-L605 
    %
     [varargout{1:nargout}] = casadiMEX(710, varargin{:});
    end
    function varargout = simplify_ref_count(varargin)
    %SIMPLIFY_REF_COUNT 
    %
    %  bool = SIMPLIFY_REF_COUNT(std::vector< casadi::MX,std::allocator< casadi::MX > > & arg, std::vector< casadi::MX,std::allocator< casadi::MX > > & res, struct opts)
    %
    %
     [varargout{1:nargout}] = casadiMEX(716, varargin{:});
    end
    function varargout = simplify_const_folding(varargin)
    %SIMPLIFY_CONST_FOLDING 
    %
    %  bool = SIMPLIFY_CONST_FOLDING(std::vector< casadi::MX,std::allocator< casadi::MX > > & arg, std::vector< casadi::MX,std::allocator< casadi::MX > > & res, struct opts)
    %
    %
     [varargout{1:nargout}] = casadiMEX(717, varargin{:});
    end
    function varargout = simplify_combine_terms(varargin)
    %SIMPLIFY_COMBINE_TERMS 
    %
    %  bool = SIMPLIFY_COMBINE_TERMS(std::vector< casadi::MX,std::allocator< casadi::MX > > & arg, std::vector< casadi::MX,std::allocator< casadi::MX > > & res, struct opts)
    %
    %
     [varargout{1:nargout}] = casadiMEX(718, varargin{:});
    end
    function varargout = bspline_dual(varargin)
    %BSPLINE_DUAL Evaluate the B-spline basis functions at given points, see MX::bspline_dual.
    %
    %  DM = BSPLINE_DUAL([double] x, {[double]} knots, [int] degree, struct opts)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4225
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4225-L4230 
    %
     [varargout{1:nargout}] = casadiMEX(719, varargin{:});
    end
    function varargout = interpn_linear(varargin)
    %INTERPN_LINEAR Low-level inlined multilinear interpolation.
    %
    %  MX = INTERPN_LINEAR({MX} x, MX v, {MX} xq, struct opts)
    %
    %
    %Builds the interpolation as explicit MX operations (low, nonzero lookups and
    %arithmetic) instead of an interpolant Function, so that the grid and values
    %can be symbolic. Usually you want interpolant('name', 'linear', ...)
    %instead. Extrapolates linearly outside the grid.
    %
    %
    %
    %Parameters:
    %    x: Grid points, one vector per dimension
    %    v: Values on the grid, flattened in column-major order over the grid; its length must be an integer multiple m of the number of grid points, giving m outputs per query point
    %    xq: Query coordinates, one vector per dimension, all of the same length nq
    %    opts: "lookup_mode": list with one of "linear", "exact", "binary", "auto" (default) per dimension, see low
    %
    %
    %
    %Returns:
    %    nq-by-m matrix
    %
    %::
    %
    %  >> g = MX.sym('g', 3); v = MX.sym('v', 3); xq = MX.sym('xq', 2);
    %  >> e = MX.interpn_linear({g}, v, {xq});
    %  >> f = Function('f', {g, v, xq}, {e});
    %  >> f(DM([0; 1; 2]), DM([0; 10; 40]), DM([0.5; 3]))
    %  [5, 70]
    %  >> w = MX.sym('w', 4);
    %  >> try, MX.interpn_linear({g}, w, {xq}); catch e, disp('dimension mismatch'); end
    %  dimension mismatch
    %  
    %
    %See also: interpolant, low
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_r6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L3624
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L3138-L3193 
    %
     [varargout{1:nargout}] = casadiMEX(720, varargin{:});
    end
    function varargout = set_max_depth(varargin)
    %SET_MAX_DEPTH Set the depth to which equalities are checked for simplifications.
    %
    %  SET_MAX_DEPTH(int eq_depth)
    %
    %
    %Global setting (default 1) used when building expressions: operations such
    %as x - y or x/y test whether their operands are equal up to this depth with
    %is_equal and simplify to 0 or 1 when they are. Depth 0 compares node
    %identity only; each extra level compares the operation and recurses into the
    %dependencies. Larger depths find more simplifications at a cost per created
    %node. Calling without an argument restores the default.
    %
    %::
    %
    %  >> x = MX.sym('x'); y = MX.sym('y');
    %  >> MX.get_max_depth(), (x + y) - (x + y)
    %  1
    %  0
    %  >> MX.set_max_depth(0);
    %  >> (x + y) - (x + y)
    %  ((x+y)-(x+y))
    %  >> MX.set_max_depth();
    %  >> MX.get_max_depth()
    %  1
    %  
    %
    %See also: get_max_depth, is_equal
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_rj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4944
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L941-L943 
    %
     [varargout{1:nargout}] = casadiMEX(728, varargin{:});
    end
    function varargout = get_max_depth(varargin)
    %GET_MAX_DEPTH Get the depth to which equalities are checked for simplifications.
    %
    %  int = GET_MAX_DEPTH()
    %
    %
    %
    %
    %See also: set_max_depth
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_rk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4951
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L945-L947 
    %
     [varargout{1:nargout}] = casadiMEX(729, varargin{:});
    end
    function varargout = test_cast(varargin)
    %TEST_CAST Check if a SharedObjectInternal pointer refers to an MX node (C++ only)
    %
    %  bool = TEST_CAST(casadi::SharedObjectInternal const * ptr)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4954
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L1102-L1104 
    %
     [varargout{1:nargout}] = casadiMEX(730, varargin{:});
    end
    function varargout = get_input(varargin)
    %GET_INPUT Get the symbolic inputs of a Function, as MX.
    %
    %  {MX} = GET_INPUT(Function f)
    %
    %
    %Same as f.mx_in(). For an MXFunction these are the original input
    %expressions; for other Functions fresh symbols with the input names and
    %sparsities.
    %
    %::
    %
    %  >> x = MX.sym('x');
    %  >> f = Function('f', {x}, {2*x});
    %  >> v = MX.get_input(f);
    %  >> numel(v), v{1}, is_equal(v{1}, x)
    %  1
    %  x
    %  1
    %  
    %
    %See also: Function.mx_in, get_free
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_rl
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4994
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L3195-L3197 
    %
     [varargout{1:nargout}] = casadiMEX(731, varargin{:});
    end
    function varargout = get_free(varargin)
    %GET_FREE Get the free variables of a Function.
    %
    %  {MX} = GET_FREE(Function f)
    %
    %
    %Same as f.free_mx(): the symbolic primitives that occur in the outputs of an
    %MXFunction without being an input. Such a Function can only be created with
    %the option "allow_free" and cannot be evaluated until the free variables
    %are bound.
    %
    %::
    %
    %  >> x = MX.sym('x'); y = MX.sym('y');
    %  >> f = Function('f', {x}, {x + y}, struct('allow_free', true));
    %  >> v = MX.get_free(f);
    %  >> numel(v), v{1}
    %  1
    %  y
    %  >> numel(MX.get_free(Function('g', {x}, {x})))
    %  0
    %  >> try, Function('f', {x}, {x + y}); catch e, disp('free variables'); end
    %  free variables
    %  
    %
    %See also: Function.free_mx, symvar
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_rm
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L5050
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L3199-L3201 
    %
     [varargout{1:nargout}] = casadiMEX(732, varargin{:});
    end
  end
end
