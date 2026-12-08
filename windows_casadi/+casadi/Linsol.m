classdef  Linsol < casadi.SharedObject & casadi.PrintableCommon & SwigRef
    %LINSOL Linear solver.
    %
    %
    %
    %Solves the square linear system A*X = B or A'*X = B for X with a sparse
    %direct solver plugin. A Linsol is created for a fixed sparsity pattern of A;
    %the numerical values are given at every call. A matrix with another sparsity
    %pattern is projected onto the fixed one (entries outside it are dropped).
    %The solve is split in a symbolic factorization (sfact, pivot selection from
    %the pattern), a numeric factorization (nfact) and the triangular solves
    %(solve); solve(A, B) performs all three. A numerically singular matrix makes
    %nfact (or solve) raise an error for most plugins; for a symbolic (MX) A,
    %solve returns an expression node that is differentiable with respect to A
    %and B.
    %
    %Available plugins include "qr" and "ldl" (sparse direct QR and LDL,
    %codegen support), "symbolicqr" (QR as a symbolic expression), "csparse",
    %"csparsecholesky", "lapacklu", "lapackqr", "ma27", "mumps". neig
    %and rank are only implemented by "ldl", det by "qr" and "csparse". The
    %constructor raises an error for a non-square pattern only when the plugin
    %checks it; otherwise the solve fails.
    %
    %::
    %
    %  >> A = DM([3 1; 1 2]); b = DM([4; 3]);
    %  >> L = Linsol('L', 'qr', A.sparsity());
    %  >> L.plugin_name(), L.sparsity()
    %  qr
    %  2x2
    %  >> L.solve(A, b), L.solve(DM([1 2; 0 1]), DM([1; 1]), true)
    %  [1, 1]
    %  [1, -1]
    %  >> L.solve(A, DM([4 1; 3 0]))
    %  [[1, 0.4],
    %   [1, -0.2]]
    %  >> L.det(A)
    %  5
    %  >> try, L.solve(DM([1 1; 1 1]), b); catch e, msg = e.message; end
    %  >> contains(msg, '''nfact'' failed')
    %  1
    %  >> Am = MX.sym('A', A.sparsity()); bm = MX.sym('b', 2);
    %  >> f = Function('f', {Am, bm}, {L.solve(Am, bm), L.det(Am)});
    %  >> [xs, d] = f(A, b); disp(xs), disp(d)
    %  [1, 1]
    %  5
    %  
    %
    %General informationList of plugins
    %- csparsecholesky
    %
    %- csparse
    %
    %- ma27
    %
    %- lapacklu
    %
    %- lapackqr
    %
    %- mumps
    %
    %- ldl
    %
    %- qr
    %
    %- tridiag
    %
    %- symbolicqr
    %
    %Note: some of the plugins in this list might not be available on your
    %system.  Also, there might be extra plugins available to you that are not
    %listed here. You can obtain their documentation with
    %``Linsol.doc("myextraplugin")``
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %csparsecholesky
    %---------------
    %
    %
    %
    %Linsol with CSparseCholesky Interface
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_21u
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %csparse
    %-------
    %
    %
    %
    %Linsol with CSparse Interface
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_21t
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %ma27
    %----
    %
    %
    %
    %Interface to the sparse direct linear solver MA27 Works for symmetric
    %indefinite systems Partly adopted from qpOASES 3.2
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_229
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %lapacklu
    %--------
    %
    %
    %
    %This class solves the linear system ``A.x=b`` by making an LU factorization
    %of A: ``A = L.U``, with L lower and U upper triangular
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_22h
    %
    %>List of available options
    %
    %+-----------------------------+---------+----------------------------------+
    %|             Id              |  Type   |           Description            |
    %+=============================+=========+==================================+
    %| allow_equilibration_failure | OT_BOOL | Non-fatal error when             |
    %|                             |         | equilibration fails              |
    %+-----------------------------+---------+----------------------------------+
    %| equilibration               | OT_BOOL | Equilibrate the matrix           |
    %+-----------------------------+---------+----------------------------------+
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %lapackqr
    %--------
    %
    %
    %
    %This class solves the linear system ``A.x=b`` by making an QR factorization
    %of A: ``A = Q.R``, with Q orthogonal and R upper triangular
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_22g
    %
    %>List of available options
    %
    %+----------+--------+------------------------------------------------------+
    %|    Id    |  Type  |                     Description                      |
    %+==========+========+======================================================+
    %| max_nrhs | OT_INT | Maximum number of right-hand-sides that get          |
    %|          |        | processed in a single pass [default:10].             |
    %+----------+--------+------------------------------------------------------+
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %mumps
    %-----
    %
    %
    %
    %Interface to the sparse direct linear solver MUMPS Works for symmetric
    %indefinite systems
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_22t
    %
    %>List of available options
    %
    %+-----------+---------+-------------------+
    %|    Id     |  Type   |    Description    |
    %+===========+=========+===================+
    %| posdef    | OT_BOOL | Positive definite |
    %+-----------+---------+-------------------+
    %| symmetric | OT_BOOL | Symmetric matrix  |
    %+-----------+---------+-------------------+
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %ldl
    %---
    %
    %
    %
    %Linear solver using sparse direct LDL factorization
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_233
    %
    %>List of available options
    %
    %+-------------+---------+-----------------------------------------------+
    %|     Id      |  Type   |                  Description                  |
    %+=============+=========+===============================================+
    %| incomplete  | OT_BOOL | Incomplete factorization, without any fill-in |
    %+-------------+---------+-----------------------------------------------+
    %| preordering | OT_BOOL | Approximate minimal degree (AMD) preordering  |
    %+-------------+---------+-----------------------------------------------+
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %qr --
    %
    %
    %
    %Linear solver using sparse direct QR factorization
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_22z
    %
    %>List of available options
    %
    %+-------+-----------+------------------------------------------------------+
    %|  Id   |   Type    |                     Description                      |
    %+=======+===========+======================================================+
    %| cache | OT_DOUBLE | Amount of factorisations to remember (thread-local)  |
    %|       |           | [0]                                                  |
    %+-------+-----------+------------------------------------------------------+
    %| eps   | OT_DOUBLE | Minimum R entry before singularity is declared       |
    %|       |           | [1e-12]                                              |
    %+-------+-----------+------------------------------------------------------+
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %tridiag
    %-------
    %
    %
    %
    %Linear solver for tridiagonal matrices
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_22v
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %symbolicqr
    %----------
    %
    %
    %
    %Linear solver for sparse least-squares problems Inspired from
    %https://github.com/scipy/scipy/blob/v0.14.0/scipy/sparse/linalg/isolve/lsqr.py#L96
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_230
    %
    %Linsol based on QR factorization with sparsity pattern based reordering
    %without partial pivoting
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_231
    %
    %>List of available options
    %
    %+-------+---------+----------------------------------------------------+
    %|  Id   |  Type   |                    Description                     |
    %+=======+=========+====================================================+
    %| fopts | OT_DICT | Options to be passed to generated function objects |
    %+-------+---------+----------------------------------------------------+
    %
    %
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1kh
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function varargout = plugin_name(self,varargin)
    %PLUGIN_NAME Query plugin name.
    %
    %  char = PLUGIN_NAME(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L315
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L65-L67 
    %
      [varargout{1:nargout}] = casadiMEX(943, self, varargin{:});
    end
    function varargout = sparsity(self,varargin)
    %SPARSITY Get the sparsity pattern of A fixed at construction.
    %
    %  Sparsity = SPARSITY(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L318
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L69-L71 
    %
      [varargout{1:nargout}] = casadiMEX(944, self, varargin{:});
    end
    function varargout = sfact(self,varargin)
    %SFACT Symbolic factorization of the linear system, e.g. selecting pivots.
    %
    %  SFACT(self, DM A)
    %
    %
    %Only uses the sparsity pattern of ``A``. Called automatically by nfact and
    %solve when needed; raises an error when the plugin fails.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pi
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L326
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L108-L114
    %
    %
      [varargout{1:nargout}] = casadiMEX(945, self, varargin{:});
    end
    function varargout = nfact(self,varargin)
    %NFACT Numeric factorization of the linear system.
    %
    %  NFACT(self, DM A)
    %
    %
    %Factorizes the values of ``A`` (after sfact if not done yet), so that neig,
    %rank and the low-level solve can use the factorization. Raises an error when
    %the factorization fails with option "regularity_check" set; otherwise a
    %failure is only reported by solve.
    %
    %::
    %
    %  >> A = DM([3 1; 1 2]); L = Linsol('L', 'ldl', A.sparsity());
    %  >> L.nfact(A); fprintf('%d %d\\n', L.neig(A), L.rank(A))
    %  0 2
    %  >> B = DM([-1 0; 0 1]); L.nfact(B); disp(L.neig(B))
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L371
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L133-L139
    %
    %
      [varargout{1:nargout}] = casadiMEX(946, self, varargin{:});
    end
    function varargout = solve(self,varargin)
    %SOLVE 
    %
    %  DM = SOLVE(self, DM A, DM B, bool tr)
    %  MX = SOLVE(self, MX A, MX B, bool tr)
    %
    %
    %.......
    %
    %::
    %
    %  SOLVE(self, DM A, DM B, bool tr)
    %
    %
    %
    %Solve the linear system A*X = B (or A'*X = B with ``tr`` true)
    %
    %For DM arguments, factorizes ``A`` and solves for all columns of ``B`` at
    %once; the result is dense. For MX arguments, returns an expression node that
    %is differentiable. The row count of ``A`` and ``B`` must match.
    %
    %
    %
    %Parameters:
    %    A: Square matrix with the sparsity pattern given at construction (projected onto it otherwise)
    %    B: Right-hand side, one column per system to solve
    %    tr: Solve with the transpose of ``A`` instead
    %
    %
    %
    %Returns:
    %    X with the shape of ``B``
    %
    %::
    %
    %  >> L = Linsol('L', 'qr', Sparsity.dense(2, 2));
    %  >> L.solve(DM([3 1; 1 2]), DM([4; 3]))
    %  [1, 1]
    %  >> try, L.solve(DM([3 1; 1 2]), DM([1; 2; 3])); catch e, msg = e.message; end
    %  >> contains(msg, 'matching row count')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L425
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L73-L102
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SOLVE(self, MX A, MX B, bool tr)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(947, self, varargin{:});
    end
    function varargout = neig(self,varargin)
    %NEIG Number of negative eigenvalues.
    %
    %  int = NEIG(self, DM A)
    %
    %
    %Not available for all solvers (only "ldl"); uses the factorization of the
    %most recent nfact call, which must have been made with the same matrix.
    %
    %::
    %
    %  >> A = DM([-2 0; 0 1]); L = Linsol('L', 'ldl', A.sparsity());
    %  >> L.nfact(A); disp(L.neig(A))
    %  1
    %  >> L = Linsol('L', 'qr', A.sparsity());
    %  >> try, L.neig(A); catch e, disp(contains(e.message, '''neig'' not defined')); end
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1kk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L477
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L180-L185
    %
    %
      [varargout{1:nargout}] = casadiMEX(948, self, varargin{:});
    end
    function varargout = rank(self,varargin)
    %RANK Matrix rank.
    %
    %  int = RANK(self, DM A)
    %
    %
    %Not available for all solvers (only "ldl"); uses the factorization of the
    %most recent nfact call, which must have been made with the same matrix.
    %
    %A rank-deficient matrix also triggers a warning in nfact.
    %
    %::
    %
    %  >> A = DM([2 1; 1 3]); L = Linsol('L', 'ldl', A.sparsity());
    %  >> L.nfact(A); disp(L.rank(A))
    %  2
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1kl
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L515
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L191-L196
    %
    %
      [varargout{1:nargout}] = casadiMEX(949, self, varargin{:});
    end
    function varargout = det(self,varargin)
    %DET Matrix determinant as an MX graph node.
    %
    %  double = DET(self, DM A)
    %  MX = DET(self, MX A)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L562
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L206-L208
    %
    %
    %.......
    %
    %::
    %
    %  DET(self, DM A)
    %
    %
    %
    %Matrix determinant.
    %
    %Not available for all solvers ("qr" and "csparse"); factorizes ``A``
    %first.
    %
    %::
    %
    %  >> A = DM([3 1; 1 2]); L = Linsol('L', 'qr', A.sparsity()); disp(L.det(A))
    %  5
    %  >> L = Linsol('L', 'ldl', A.sparsity());
    %  >> try, L.det(A); catch e, disp(contains(e.message, '''det'' not defined')); end
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2hw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L559
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L198-L204
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DET(self, MX A)
    %
    %
    %
    %Matrix determinant as an MX graph node.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L562
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L206-L208
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(950, self, varargin{:});
    end
    function varargout = stats(self,varargin)
    %STATS Get all statistics obtained at the end of the last evaluate call.
    %
    %  struct = STATS(self, int mem)
    %
    %
    %Plugin-specific; empty for most plugins. Raises an error before the first
    %solve. With the option "record_time" set, it holds call counts and timings
    %(n_call_*, t_proc_*, t_wall_*) of sfact, nfact and solve.
    %
    %::
    %
    %  >> L = Linsol('L', 'qr', Sparsity.dense(1, 1));
    %  >> try, L.stats(); catch e, disp(contains(e.message, 'did not solve a problem yet')); end
    %  1
    %  >> L.solve(DM(2), DM(4)), isempty(fieldnames(L.stats()))
    %  2
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pl
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L616
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L244-L248
    %
    %
      [varargout{1:nargout}] = casadiMEX(951, self, varargin{:});
    end
    function self = Linsol(varargin)
    %LINSOL 
    %
    %  new_obj = LINSOL()
    %  new_obj = LINSOL(char name, char solver, Sparsity sp, struct opts)
    %
    %
    %.......
    %
    %::
    %
    %  LINSOL()
    %
    %
    %
    %Default constructor (a null object)
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L152
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L32-L33 
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  LINSOL(char name, char solver, Sparsity sp, struct opts)
    %
    %
    %
    %Create a linear solver.
    %
    %
    %
    %Parameters:
    %    name: Name of the solver object
    %    solver: Plugin name, e.g. "qr", "ldl", "csparse"; see has_linsol
    %    sp: Sparsity pattern of A (square); the numerical values are given at every call
    %    opts: Options; an unknown option raises an error
    %
    %::
    %
    %  >> L = Linsol('L', 'ldl', Sparsity.dense(2, 2)); disp(L)
    %  Linear solver LinsolLdl
    %  >> opts = struct('no_such_option', 1);
    %  >> try, Linsol('L', 'qr', Sparsity.dense(2, 2), opts); catch e, msg = e.message; end
    %  >> contains(msg, 'Unknown option')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pe
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L200
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L35-L39 
    %
    %.............
    %
    %
      self@casadi.SharedObject(SwigRef.Null);
      self@casadi.PrintableCommon(SwigRef.Null);
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(952, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(953, self);
          self.SwigClear();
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
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ki
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L149
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L149-L149
    %
    %
     [varargout{1:nargout}] = casadiMEX(939, varargin{:});
    end
    function varargout = has_plugin(varargin)
    %HAS_PLUGIN Check if a plugin is available.
    %
    %  bool = HAS_PLUGIN(char name)
    %
    %
    %Same as has_linsol.
    %
    %::
    %
    %  >> Linsol.has_plugin('qr'), Linsol.has_plugin('no_such_plugin')
    %  1
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L248
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L53-L55 
    %
     [varargout{1:nargout}] = casadiMEX(940, varargin{:});
    end
    function varargout = load_plugin(varargin)
    %LOAD_PLUGIN Explicitly load a plugin dynamically.
    %
    %  LOAD_PLUGIN(char name)
    %
    %
    %Same as load_linsol; raises an error when the plugin cannot be found.
    %
    %::
    %
    %  >> try, Linsol.load_plugin('no_such_plugin'); catch e, msg = e.message; end
    %  >> contains(msg, 'no_such_plugin')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L284
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L57-L59 
    %
     [varargout{1:nargout}] = casadiMEX(941, varargin{:});
    end
    function varargout = doc(varargin)
    %DOC Get solver specific documentation.
    %
    %  char = DOC(char name)
    %
    %
    %Same as doc_linsol.
    %
    %::
    %
    %  >> contains(Linsol.doc('ldl'), 'LDL')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ph
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L312
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L61-L63 
    %
     [varargout{1:nargout}] = casadiMEX(942, varargin{:});
    end
  end
end
