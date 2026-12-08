function varargout = integrator(varargin)
    %INTEGRATOR 
    %
    %  Function = INTEGRATOR(char name, char solver, struct:SX dae, struct opts)
    %  Function = INTEGRATOR(char name, char solver, struct:MX dae, struct opts)
    %  Function = INTEGRATOR(char name, char solver, Function dae, struct opts)
    %  Function = INTEGRATOR(char name, char solver, struct:SX dae, double t0, [double] tout, struct opts)
    %  Function = INTEGRATOR(char name, char solver, struct:MX dae, double t0, [double] tout, struct opts)
    %  Function = INTEGRATOR(char name, char solver, Function dae, double t0, [double] tout, struct opts)
    %
    %
    %.......
    %
    %::
    %
    %  INTEGRATOR(char name, char solver, struct:SX dae, struct opts)
    %
    %
    %
    %
    %
    %Create an ODE/DAE integrator Solves an initial value problem (IVP) coupled
    %to a terminal value problem with differential equation given as an implicit
    %ODE coupled to an algebraic equation and a set of quadratures:
    %
    %
    %
    %::
    %
    %  Initial conditions at t=t0
    %  x(t0)  = x0
    %  q(t0)  = 0
    %  
    %  Forward integration from t=t0 to t=tf
    %  der(x) = fx(x, z, p, u, t)                  Forward ODE
    %  0 = fz(x, z, p, u, t)                  Forward algebraic equations
    %  der(q) = fq(x, z, p, u, t)                  Forward quadratures
    %  
    %  Terminal conditions at t=tf
    %  rx(tf)  = rx0
    %  rq(tf)  = 0
    %  
    %  Backward integration from t=tf to t=t0
    %  der(rx) = gx(rx, rz, rp, x, z, p, t)        Backward ODE
    %  0 = gz(rx, rz, rp, x, z, p, t)        Backward algebraic equations
    %  der(rq) = gq(rx, rz, rp, x, z, p, t)        Backward quadratures
    %  
    %  where we assume that both the forward and backwards integrations are index-1
    %  (i.e. dfz/dz, dgz/drz are invertible) and furthermore that
    %  gx, gz and gq have a linear dependency on rx, rz and rp.
    %
    %
    %
    %The DAE is given as a dictionary with the fields "x" (differential state),
    %"ode" (its right-hand side, same size as "x") and optionally "t"
    %(time, scalar), "z" (algebraic variables) with "alg" (residual, same
    %size as "z"), "p" (parameters), "u" (controls, piecewise constant on
    %the output grid), "quad" (quadrature right-hand side) and "zero" (event
    %indicators, experimental). Every entry must be a dense vector; row vectors
    %are flattened to columns. Any other field name is an error, as is a symbol
    %in an output that is not an input. The DAE can also be given as a Function
    %with the full input scheme t, x, z, p, u and output scheme ode, alg, quad,
    %zero (see dyn_in and dyn_out), empty where unused. The pure ODE integrators
    %(cvodes, rk, erk, rosenbrock) reject a problem with "z".
    %
    %Time grid: integrator(name, solver, dae, opts) integrates from t0 = 0 to tf
    %= 1; integrator(name, solver, dae, t0, tf, opts) to a single output time tf;
    %and integrator(name, solver, dae, t0, tout, opts) returns the solution at
    %every time in the list ``tout``. The grid must be increasing but need not
    %contain t0; including it gives the initial state as the first output column.
    %t0 > tf integrates backwards in time. The legacy options "t0", "tf",
    %"grid" and "output_t0" are deprecated and emit a warning.
    %
    %The returned Function has inputs x0, z0, p, u, adj_xf, adj_zf, adj_qf (see
    %integrator_in) and outputs xf, zf, qf, adj_x0, adj_z0, adj_p, adj_u (see
    %integrator_out). With N output times, x0, z0 and p are column vectors, u has
    %one column per output time (the control on the interval ending at that time;
    %a single column is broadcast), and xf, zf, qf have one column per output
    %time. z0 is the initial guess for the algebraic variables; it must be
    %consistent for the Sundials solvers to converge. Omitted inputs are zero.
    %The adj_* inputs and outputs are empty unless option "nadj" is positive:
    %then adj_xf, adj_zf and adj_qf take one adjoint seed per output time and
    %adj_x0, adj_p and adj_u return the corresponding adjoint sensitivities, i.e.
    %adj_x0 is the gradient of sum(adj_xf .* xf) + sum(adj_qf .* qf) with respect
    %to x0. Option "nfwd" adds, in the same way, forward sensitivity columns to
    %every input and output. Without these options derivatives are obtained by
    %embedding the call in an MX expression and differentiating (sensitivity
    %equations are created on demand).
    %
    %Options common to all plugins (the plugin options follow in the tables
    %below):
    %
    %- "nfwd", "nadj": number of forward and adjoint sensitivity directions built into the Function (default 0).
    %- "expand": convert an MX DAE to SX before creating derivative functions (default false).
    %- "print_stats": print integrator statistics after each call; stats() returns them.
    %- "transition", "max_event_iter", "max_events", "event_tol": event handling for a DAE with "zero" indicators (experimental, see event_in and event_out).
    %- "augmented_options": options passed to the integrator created for sensitivities.
    %- "print_time", "verbose", "monitor", "common_options", "specific_options": diagnostics and options of the generated derivative functions, as for nlpsol.
    %
    %::
    %
    %  >> x = SX.sym('x'); p = SX.sym('p');
    %  >> dae = struct('x', x, 'p', p, 'ode', -p*x, 'quad', x);
    %  >> F = integrator('F', 'cvodes', dae); disp(F)
    %  F:(x0,z0[0],p,u[0],adj_xf[],adj_zf[],adj_qf[])->(xf,zf[0],qf,adj_x0[],...,adj_u[]) ...
    %  >> r = F('x0', 1, 'p', 1); r.xf, r.qf
    %  0.3679
    %  0.6321
    %  >> F = integrator('F', 'rk', dae, 0, [1, 2, 3]);
    %  >> r = F('x0', 1, 'p', 1); r.xf
    %  [[0.3679, 0.1353, 0.0498]]
    %  >> [xf, zf, qf, adj_x0, adj_z0, adj_p, adj_u] = F(1, 0, 1, 0, 0, 0, 0);
    %  >> size(xf), size(zf), size(adj_x0)
    %  1 3
    %  0 3
    %  0 0
    %  
    %
    %::
    %
    %  >> x = SX.sym('x'); z = SX.sym('z'); u = SX.sym('u');
    %  >> F = integrator('F', 'idas', struct('x', x, 'z', z, 'ode', -z, 'alg', z^2 - x));
    %  >> r = F('x0', 1, 'z0', 1); r.xf, r.zf
    %  0.25
    %  0.5
    %  >> r = F('x0', 1, 'z0', -1); r.zf
    %  -1.5
    %  >> F = integrator('F', 'rk', struct('x', x, 'u', u, 'ode', u), 0, [1, 2, 3]);
    %  >> r = F('x0', 0, 'u', [1 2 3]); disp(r.xf)
    %  [[1, 3, 6]]
    %  >> r = F('x0', 0, 'u', 1); disp(r.xf)
    %  [[1, 2, 3]]
    %  >> dae = struct('x', x, 'z', z, 'ode', -z, 'alg', z - x);
    %  >> try, integrator('F', 'cvodes', dae); catch e, msg = e.message; end
    %  >> contains(msg, 'does not support algebraic variables')
    %  1
    %  >> dae = struct('x', x, 'ode', [x; x]);
    %  >> try, integrator('F', 'cvodes', dae); catch e, msg = e.message; end
    %  >> contains(msg, 'Dimension mismatch for ''ode''')
    %  1
    %  
    %
    %::
    %
    %  >> x = SX.sym('x'); p = SX.sym('p');
    %  >> dae = struct('x', x, 'p', p, 'ode', -p*x, 'quad', x);
    %  >> F = integrator('F', 'cvodes', dae, struct('nadj', 1)); disp(F)
    %  F:(x0,z0[0],p,u[0],adj_xf,adj_zf[0],adj_qf)->(xf,zf[0],qf,adj_x0,...,adj_p,adj_u[0]) ...
    %  >> r = F('x0', 1, 'p', 1, 'adj_xf', 1); r.adj_x0, r.adj_p
    %  0.3679
    %  -0.3679
    %  >> F = integrator('F', 'cvodes', dae); pm = MX.sym('p'); r = F('x0', 1, 'p', pm);
    %  >> J = Function('J', {pm}, {jacobian(r.xf, pm)}); J(1)
    %  -0.3679
    %  
    %
    %General information
    %
    %>List of available options
    %
    %+------------------+-----------------+------------------+------------------+
    %|        Id        |      Type       |   Description    |     Used in      |
    %+==================+=================+==================+==================+
    %| ad_weight        | OT_DOUBLE       | Weighting factor | casadi::Function |
    %|                  |                 | for derivative   | Internal         |
    %|                  |                 | calculation.When |                  |
    %|                  |                 | there is an      |                  |
    %|                  |                 | option of either |                  |
    %|                  |                 | using forward or |                  |
    %|                  |                 | reverse mode     |                  |
    %|                  |                 | directional      |                  |
    %|                  |                 | derivatives, the |                  |
    %|                  |                 | condition ad_wei |                  |
    %|                  |                 | ght*nf<=(1-      |                  |
    %|                  |                 | ad_weight)*na is |                  |
    %|                  |                 | used where nf    |                  |
    %|                  |                 | and na are       |                  |
    %|                  |                 | estimates of the |                  |
    %|                  |                 | number of        |                  |
    %|                  |                 | forward/reverse  |                  |
    %|                  |                 | mode directional |                  |
    %|                  |                 | derivatives      |                  |
    %|                  |                 | needed. By       |                  |
    %|                  |                 | default,         |                  |
    %|                  |                 | ad_weight is     |                  |
    %|                  |                 | calculated       |                  |
    %|                  |                 | automatically,   |                  |
    %|                  |                 | but this can be  |                  |
    %|                  |                 | overridden by    |                  |
    %|                  |                 | setting this     |                  |
    %|                  |                 | option. In       |                  |
    %|                  |                 | particular, 0    |                  |
    %|                  |                 | means forcing    |                  |
    %|                  |                 | forward mode and |                  |
    %|                  |                 | 1 forcing        |                  |
    %|                  |                 | reverse mode.    |                  |
    %|                  |                 | Leave unset for  |                  |
    %|                  |                 | (class specific) |                  |
    %|                  |                 | heuristics.      |                  |
    %+------------------+-----------------+------------------+------------------+
    %| ad_weight_sp     | OT_DOUBLE       | Weighting factor | casadi::Function |
    %|                  |                 | for sparsity     | Internal         |
    %|                  |                 | pattern          |                  |
    %|                  |                 | calculation calc |                  |
    %|                  |                 | ulation.Override |                  |
    %|                  |                 | s default        |                  |
    %|                  |                 | behavior. Set to |                  |
    %|                  |                 | 0 and 1 to force |                  |
    %|                  |                 | forward and      |                  |
    %|                  |                 | reverse mode     |                  |
    %|                  |                 | respectively.    |                  |
    %|                  |                 | Cf. option       |                  |
    %|                  |                 | "ad_weight".     |                  |
    %|                  |                 | When set to -1,  |                  |
    %|                  |                 | sparsity is      |                  |
    %|                  |                 | completely       |                  |
    %|                  |                 | ignored and      |                  |
    %|                  |                 | dense matrices   |                  |
    %|                  |                 | are used.        |                  |
    %+------------------+-----------------+------------------+------------------+
    %| always_inline    | OT_BOOL         | Force inlining.  | casadi::Function |
    %|                  |                 |                  | Internal         |
    %+------------------+-----------------+------------------+------------------+
    %| augmented_option | OT_DICT         | Options to be    | casadi::Integrat |
    %| s                |                 | passed down to   | or               |
    %|                  |                 | the augmented    |                  |
    %|                  |                 | integrator, if   |                  |
    %|                  |                 | one is           |                  |
    %|                  |                 | constructed      |                  |
    %+------------------+-----------------+------------------+------------------+
    %| cache            | OT_DICT         | Prepopulate the  | casadi::Function |
    %|                  |                 | function cache.  | Internal         |
    %|                  |                 | Default: empty   |                  |
    %+------------------+-----------------+------------------+------------------+
    %| codegen_options  | OT_DICT         | Options to be    | casadi::Function |
    %|                  |                 | passed to the    | Internal         |
    %|                  |                 | code generator   |                  |
    %|                  |                 | of jit, e.g.     |                  |
    %|                  |                 | {"stats": true}  |                  |
    %|                  |                 | to record        |                  |
    %|                  |                 | statistics       |                  |
    %|                  |                 | inside the       |                  |
    %|                  |                 | compiled code.   |                  |
    %|                  |                 | Default: none    |                  |
    %+------------------+-----------------+------------------+------------------+
    %| common_options   | OT_DICT         | Options for      | casadi::OracleFu |
    %|                  |                 | auto-generated   | nction           |
    %|                  |                 | functions        |                  |
    %+------------------+-----------------+------------------+------------------+
    %| compiler         | OT_STRING       | Just-in-time     | casadi::Function |
    %|                  |                 | compiler plugin  | Internal         |
    %|                  |                 | to be used.      |                  |
    %+------------------+-----------------+------------------+------------------+
    %| custom_jacobian  | OT_FUNCTION     | Override         | casadi::Function |
    %|                  |                 | CasADi's AD. Use | Internal         |
    %|                  |                 | together with    |                  |
    %|                  |                 | 'jac_penalty':   |                  |
    %|                  |                 | 0. Note: Highly  |                  |
    %|                  |                 | experimental.    |                  |
    %|                  |                 | Syntax may break |                  |
    %|                  |                 | often.           |                  |
    %+------------------+-----------------+------------------+------------------+
    %| der_options      | OT_DICT         | Default options  | casadi::Function |
    %|                  |                 | to be used to    | Internal         |
    %|                  |                 | populate         |                  |
    %|                  |                 | forward_options, |                  |
    %|                  |                 | reverse_options, |                  |
    %|                  |                 | and              |                  |
    %|                  |                 | jacobian_options |                  |
    %|                  |                 | before those     |                  |
    %|                  |                 | options are      |                  |
    %|                  |                 | merged in.       |                  |
    %+------------------+-----------------+------------------+------------------+
    %| derivative_of    | OT_FUNCTION     | The function is  | casadi::Function |
    %|                  |                 | a derivative of  | Internal         |
    %|                  |                 | another          |                  |
    %|                  |                 | function. The    |                  |
    %|                  |                 | type of          |                  |
    %|                  |                 | derivative       |                  |
    %|                  |                 | (directional     |                  |
    %|                  |                 | derivative,      |                  |
    %|                  |                 | Jacobian) is     |                  |
    %|                  |                 | inferred from    |                  |
    %|                  |                 | the function     |                  |
    %|                  |                 | name.            |                  |
    %+------------------+-----------------+------------------+------------------+
    %| dump             | OT_BOOL         | Dump function to | casadi::Function |
    %|                  |                 | file upon first  | Internal         |
    %|                  |                 | evaluation.      |                  |
    %|                  |                 | [false]          |                  |
    %+------------------+-----------------+------------------+------------------+
    %| dump_dir         | OT_STRING       | Directory to     | casadi::Function |
    %|                  |                 | dump             | Internal         |
    %|                  |                 | inputs/outputs   |                  |
    %|                  |                 | and traces to.   |                  |
    %|                  |                 | Make sure the    |                  |
    %|                  |                 | directory exists |                  |
    %|                  |                 | [.]              |                  |
    %+------------------+-----------------+------------------+------------------+
    %| dump_format      | OT_STRING       | Choose file      | casadi::Function |
    %|                  |                 | format to dump   | Internal         |
    %|                  |                 | matrices. See    |                  |
    %|                  |                 | DM.from_file     |                  |
    %|                  |                 | [mtx]            |                  |
    %+------------------+-----------------+------------------+------------------+
    %| dump_in          | OT_BOOL         | Dump numerical   | casadi::Function |
    %|                  |                 | values of inputs | Internal         |
    %|                  |                 | to file          |                  |
    %|                  |                 | (readable with   |                  |
    %|                  |                 | DM.from_file)    |                  |
    %|                  |                 | [default: false] |                  |
    %|                  |                 | A counter is     |                  |
    %|                  |                 | used to generate |                  |
    %|                  |                 | unique names.    |                  |
    %|                  |                 | The counter may  |                  |
    %|                  |                 | be reset using r |                  |
    %|                  |                 | eset_dump_count. |                  |
    %+------------------+-----------------+------------------+------------------+
    %| dump_out         | OT_BOOL         | Dump numerical   | casadi::Function |
    %|                  |                 | values of        | Internal         |
    %|                  |                 | outputs to file  |                  |
    %|                  |                 | (readable with   |                  |
    %|                  |                 | DM.from_file)    |                  |
    %|                  |                 | [default: false] |                  |
    %|                  |                 | A counter is     |                  |
    %|                  |                 | used to generate |                  |
    %|                  |                 | unique names.    |                  |
    %|                  |                 | The counter may  |                  |
    %|                  |                 | be reset using r |                  |
    %|                  |                 | eset_dump_count. |                  |
    %+------------------+-----------------+------------------+------------------+
    %| enable_fd        | OT_BOOL         | Enable           | casadi::Function |
    %|                  |                 | derivative       | Internal         |
    %|                  |                 | calculation by   |                  |
    %|                  |                 | finite           |                  |
    %|                  |                 | differencing.    |                  |
    %|                  |                 | [default:        |                  |
    %|                  |                 | false]]          |                  |
    %+------------------+-----------------+------------------+------------------+
    %| enable_forward   | OT_BOOL         | Enable           | casadi::Function |
    %|                  |                 | derivative       | Internal         |
    %|                  |                 | calculation      |                  |
    %|                  |                 | using generated  |                  |
    %|                  |                 | functions for    |                  |
    %|                  |                 | Jacobian-times-  |                  |
    %|                  |                 | vector products  |                  |
    %|                  |                 | - typically      |                  |
    %|                  |                 | using forward    |                  |
    %|                  |                 | mode AD - if     |                  |
    %|                  |                 | available.       |                  |
    %|                  |                 | [default: true]  |                  |
    %+------------------+-----------------+------------------+------------------+
    %| enable_jacobian  | OT_BOOL         | Enable           | casadi::Function |
    %|                  |                 | derivative       | Internal         |
    %|                  |                 | calculation      |                  |
    %|                  |                 | using generated  |                  |
    %|                  |                 | functions for    |                  |
    %|                  |                 | Jacobians of all |                  |
    %|                  |                 | differentiable   |                  |
    %|                  |                 | outputs with     |                  |
    %|                  |                 | respect to all   |                  |
    %|                  |                 | differentiable   |                  |
    %|                  |                 | inputs - if      |                  |
    %|                  |                 | available.       |                  |
    %|                  |                 | [default: true]  |                  |
    %+------------------+-----------------+------------------+------------------+
    %| enable_reverse   | OT_BOOL         | Enable           | casadi::Function |
    %|                  |                 | derivative       | Internal         |
    %|                  |                 | calculation      |                  |
    %|                  |                 | using generated  |                  |
    %|                  |                 | functions for    |                  |
    %|                  |                 | transposed       |                  |
    %|                  |                 | Jacobian-times-  |                  |
    %|                  |                 | vector products  |                  |
    %|                  |                 | - typically      |                  |
    %|                  |                 | using reverse    |                  |
    %|                  |                 | mode AD - if     |                  |
    %|                  |                 | available.       |                  |
    %|                  |                 | [default: true]  |                  |
    %+------------------+-----------------+------------------+------------------+
    %| error_on_fail    | OT_BOOL         | Throw exceptions | casadi::ProtoFun |
    %|                  |                 | when function    | ction            |
    %|                  |                 | evaluation fails |                  |
    %|                  |                 | (default true).  |                  |
    %+------------------+-----------------+------------------+------------------+
    %| event_tol        | OT_DOUBLE       | Termination      | casadi::Integrat |
    %|                  |                 | tolerance for    | or               |
    %|                  |                 | the event        |                  |
    %|                  |                 | iteration        |                  |
    %+------------------+-----------------+------------------+------------------+
    %| expand           | OT_BOOL         | Replace MX with  | casadi::OracleFu |
    %|                  |                 | SX expressions   | nction           |
    %|                  |                 | in problem       |                  |
    %|                  |                 | formulation      |                  |
    %|                  |                 | [false] This     |                  |
    %|                  |                 | happens before   |                  |
    %|                  |                 | creating         |                  |
    %|                  |                 | derivatives      |                  |
    %|                  |                 | unless indicated |                  |
    %|                  |                 | by               |                  |
    %|                  |                 | postpone_expand  |                  |
    %+------------------+-----------------+------------------+------------------+
    %| external_transfo | OT_VECTORVECTOR | List of external | casadi::Function |
    %| rm               |                 | _transform       | Internal         |
    %|                  |                 | instruction      |                  |
    %|                  |                 | arguments.       |                  |
    %|                  |                 | Default: empty   |                  |
    %+------------------+-----------------+------------------+------------------+
    %| fd_method        | OT_STRING       | Method for       | casadi::Function |
    %|                  |                 | finite           | Internal         |
    %|                  |                 | differencing     |                  |
    %|                  |                 | [default         |                  |
    %|                  |                 | 'central']       |                  |
    %+------------------+-----------------+------------------+------------------+
    %| fd_options       | OT_DICT         | Options to be    | casadi::Function |
    %|                  |                 | passed to the    | Internal         |
    %|                  |                 | finite           |                  |
    %|                  |                 | difference       |                  |
    %|                  |                 | instance         |                  |
    %+------------------+-----------------+------------------+------------------+
    %| forward_options  | OT_DICT         | Options to be    | casadi::Function |
    %|                  |                 | passed to a      | Internal         |
    %|                  |                 | forward mode     |                  |
    %|                  |                 | constructor      |                  |
    %+------------------+-----------------+------------------+------------------+
    %| gather_stats     | OT_BOOL         | Deprecated       | casadi::Function |
    %|                  |                 | option           | Internal         |
    %|                  |                 | (ignored):       |                  |
    %|                  |                 | Statistics are   |                  |
    %|                  |                 | now always       |                  |
    %|                  |                 | collected.       |                  |
    %+------------------+-----------------+------------------+------------------+
    %| grid             | OT_DOUBLEVECTOR | [DEPRECATED]     | casadi::Integrat |
    %|                  |                 | Time grid        | or               |
    %+------------------+-----------------+------------------+------------------+
    %| inputs_check     | OT_BOOL         | Throw exceptions | casadi::Function |
    %|                  |                 | when the         | Internal         |
    %|                  |                 | numerical values |                  |
    %|                  |                 | of the inputs    |                  |
    %|                  |                 | don't make sense |                  |
    %+------------------+-----------------+------------------+------------------+
    %| is_diff_in       | OT_BOOLVECTOR   | Indicate for     | casadi::Function |
    %|                  |                 | each input if it | Internal         |
    %|                  |                 | should be        |                  |
    %|                  |                 | differentiable.  |                  |
    %+------------------+-----------------+------------------+------------------+
    %| is_diff_out      | OT_BOOLVECTOR   | Indicate for     | casadi::Function |
    %|                  |                 | each output if   | Internal         |
    %|                  |                 | it should be     |                  |
    %|                  |                 | differentiable.  |                  |
    %+------------------+-----------------+------------------+------------------+
    %| jac_penalty      | OT_DOUBLE       | When requested   | casadi::Function |
    %|                  |                 | for a number of  | Internal         |
    %|                  |                 | forward/reverse  |                  |
    %|                  |                 | directions, it   |                  |
    %|                  |                 | may be cheaper   |                  |
    %|                  |                 | to compute first |                  |
    %|                  |                 | the full         |                  |
    %|                  |                 | jacobian and     |                  |
    %|                  |                 | then multiply    |                  |
    %|                  |                 | with seeds,      |                  |
    %|                  |                 | rather than      |                  |
    %|                  |                 | obtain the       |                  |
    %|                  |                 | requested        |                  |
    %|                  |                 | directions in a  |                  |
    %|                  |                 | straightforward  |                  |
    %|                  |                 | manner. Casadi   |                  |
    %|                  |                 | uses a heuristic |                  |
    %|                  |                 | to decide which  |                  |
    %|                  |                 | is cheaper. A    |                  |
    %|                  |                 | high value of    |                  |
    %|                  |                 | 'jac_penalty'    |                  |
    %|                  |                 | makes it less    |                  |
    %|                  |                 | likely for the   |                  |
    %|                  |                 | heurstic to      |                  |
    %|                  |                 | chose the full   |                  |
    %|                  |                 | Jacobian         |                  |
    %|                  |                 | strategy. The    |                  |
    %|                  |                 | special value -1 |                  |
    %|                  |                 | indicates never  |                  |
    %|                  |                 | to use the full  |                  |
    %|                  |                 | Jacobian         |                  |
    %|                  |                 | strategy         |                  |
    %+------------------+-----------------+------------------+------------------+
    %| jacobian_options | OT_DICT         | Options to be    | casadi::Function |
    %|                  |                 | passed to a      | Internal         |
    %|                  |                 | Jacobian         |                  |
    %|                  |                 | constructor      |                  |
    %+------------------+-----------------+------------------+------------------+
    %| jit              | OT_BOOL         | Use just-in-time | casadi::Function |
    %|                  |                 | compiler to      | Internal         |
    %|                  |                 | speed up the     |                  |
    %|                  |                 | evaluation       |                  |
    %+------------------+-----------------+------------------+------------------+
    %| jit_cleanup      | OT_BOOL         | Cleanup up the   | casadi::Function |
    %|                  |                 | temporary source | Internal         |
    %|                  |                 | file that jit    |                  |
    %|                  |                 | creates.         |                  |
    %|                  |                 | Default: true    |                  |
    %+------------------+-----------------+------------------+------------------+
    %| jit_name         | OT_STRING       | The file name    | casadi::Function |
    %|                  |                 | used to write    | Internal         |
    %|                  |                 | out code. The    |                  |
    %|                  |                 | actual file      |                  |
    %|                  |                 | names used       |                  |
    %|                  |                 | depend on 'jit_t |                  |
    %|                  |                 | emp_suffix' and  |                  |
    %|                  |                 | include          |                  |
    %|                  |                 | extensions.      |                  |
    %|                  |                 | Default:         |                  |
    %|                  |                 | 'jit_tmp'        |                  |
    %+------------------+-----------------+------------------+------------------+
    %| jit_options      | OT_DICT         | Options to be    | casadi::Function |
    %|                  |                 | passed to the    | Internal         |
    %|                  |                 | jit compiler.    |                  |
    %+------------------+-----------------+------------------+------------------+
    %| jit_serialize    | OT_STRING       | Specify          | casadi::Function |
    %|                  |                 | behaviour when   | Internal         |
    %|                  |                 | serializing a    |                  |
    %|                  |                 | jitted function: |                  |
    %|                  |                 | SOURCE|link|embe |                  |
    %|                  |                 | d.               |                  |
    %+------------------+-----------------+------------------+------------------+
    %| jit_temp_suffix  | OT_BOOL         | Use a temporary  | casadi::Function |
    %|                  |                 | (seemingly       | Internal         |
    %|                  |                 | random) filename |                  |
    %|                  |                 | suffix for       |                  |
    %|                  |                 | generated code   |                  |
    %|                  |                 | and libraries.   |                  |
    %|                  |                 | This is desired  |                  |
    %|                  |                 | for thread-      |                  |
    %|                  |                 | safety. This     |                  |
    %|                  |                 | behaviour may    |                  |
    %|                  |                 | defeat caching   |                  |
    %|                  |                 | compiler         |                  |
    %|                  |                 | wrappers.        |                  |
    %|                  |                 | Default: true    |                  |
    %+------------------+-----------------+------------------+------------------+
    %| max_event_iter   | OT_INT          | Maximum number   | casadi::Integrat |
    %|                  |                 | of iterations to | or               |
    %|                  |                 | zero in on a     |                  |
    %|                  |                 | single event     |                  |
    %+------------------+-----------------+------------------+------------------+
    %| max_events       | OT_INT          | Maximum total    | casadi::Integrat |
    %|                  |                 | number of events | or               |
    %+------------------+-----------------+------------------+------------------+
    %| max_io           | OT_INT          | Acceptable       | casadi::Function |
    %|                  |                 | number of inputs | Internal         |
    %|                  |                 | and outputs.     |                  |
    %|                  |                 | Warn if          |                  |
    %|                  |                 | exceeded.        |                  |
    %+------------------+-----------------+------------------+------------------+
    %| max_num_dir      | OT_INT          | Specify the      | casadi::Function |
    %|                  |                 | maximum number   | Internal         |
    %|                  |                 | of directions    |                  |
    %|                  |                 | for derivative   |                  |
    %|                  |                 | functions.       |                  |
    %|                  |                 | Overrules the    |                  |
    %|                  |                 | builtin optimize |                  |
    %|                  |                 | d_num_dir.       |                  |
    %+------------------+-----------------+------------------+------------------+
    %| monitor          | OT_STRINGVECTOR | Set of user      | casadi::OracleFu |
    %|                  |                 | problem          | nction           |
    %|                  |                 | functions to be  |                  |
    %|                  |                 | monitored        |                  |
    %+------------------+-----------------+------------------+------------------+
    %| nadj             | OT_INT          | Number of        | casadi::Integrat |
    %|                  |                 | adjoint          | or               |
    %|                  |                 | sensitivities to |                  |
    %|                  |                 | be calculated    |                  |
    %|                  |                 | [0]              |                  |
    %+------------------+-----------------+------------------+------------------+
    %| never_inline     | OT_BOOL         | Forbid inlining. | casadi::Function |
    %|                  |                 |                  | Internal         |
    %+------------------+-----------------+------------------+------------------+
    %| nfwd             | OT_INT          | Number of        | casadi::Integrat |
    %|                  |                 | forward          | or               |
    %|                  |                 | sensitivities to |                  |
    %|                  |                 | be calculated    |                  |
    %|                  |                 | [0]              |                  |
    %+------------------+-----------------+------------------+------------------+
    %| number_of_finite | OT_INT          | Target number of | casadi::Integrat |
    %| _elements        |                 | finite elements. | or               |
    %|                  |                 | The actual       |                  |
    %|                  |                 | number may be    |                  |
    %|                  |                 | higher to        |                  |
    %|                  |                 | accommodate all  |                  |
    %|                  |                 | output times     |                  |
    %+------------------+-----------------+------------------+------------------+
    %| output_t0        | OT_BOOL         | [DEPRECATED]     | casadi::Integrat |
    %|                  |                 | Output the state | or               |
    %|                  |                 | at the initial   |                  |
    %|                  |                 | time             |                  |
    %+------------------+-----------------+------------------+------------------+
    %| post_expand      | OT_BOOL         | After            | casadi::Function |
    %|                  |                 | construction,    | Internal         |
    %|                  |                 | expand this      |                  |
    %|                  |                 | Function.        |                  |
    %|                  |                 | Default: False   |                  |
    %+------------------+-----------------+------------------+------------------+
    %| post_expand_opti | OT_DICT         | Options to be    | casadi::Function |
    %| ons              |                 | passed to post-  | Internal         |
    %|                  |                 | construction     |                  |
    %|                  |                 | expansion.       |                  |
    %|                  |                 | Default: empty   |                  |
    %+------------------+-----------------+------------------+------------------+
    %| postpone_expand  | OT_BOOL         | When expand is   | casadi::OracleFu |
    %|                  |                 | active, postpone | nction           |
    %|                  |                 | it until after   |                  |
    %|                  |                 | creation of      |                  |
    %|                  |                 | derivatives.     |                  |
    %|                  |                 | Default: False   |                  |
    %+------------------+-----------------+------------------+------------------+
    %| print_canonical  | OT_BOOL         | When printing    | casadi::Function |
    %|                  |                 | numerical        | Internal         |
    %|                  |                 | matrices, use a  |                  |
    %|                  |                 | format that is   |                  |
    %|                  |                 | exact and        |                  |
    %|                  |                 | reproducible in  |                  |
    %|                  |                 | generated C      |                  |
    %|                  |                 | code.            |                  |
    %+------------------+-----------------+------------------+------------------+
    %| print_in         | OT_BOOL         | Print numerical  | casadi::Function |
    %|                  |                 | values of inputs | Internal         |
    %|                  |                 | [default: false] |                  |
    %+------------------+-----------------+------------------+------------------+
    %| print_out        | OT_BOOL         | Print numerical  | casadi::Function |
    %|                  |                 | values of        | Internal         |
    %|                  |                 | outputs          |                  |
    %|                  |                 | [default: false] |                  |
    %+------------------+-----------------+------------------+------------------+
    %| print_stats      | OT_BOOL         | Print out        | casadi::Integrat |
    %|                  |                 | statistics after | or               |
    %|                  |                 | integration      |                  |
    %+------------------+-----------------+------------------+------------------+
    %| print_time       | OT_BOOL         | print            | casadi::ProtoFun |
    %|                  |                 | information      | ction            |
    %|                  |                 | about execution  |                  |
    %|                  |                 | time. Implies    |                  |
    %|                  |                 | record_time.     |                  |
    %+------------------+-----------------+------------------+------------------+
    %| record_time      | OT_BOOL         | record           | casadi::ProtoFun |
    %|                  |                 | information      | ction            |
    %|                  |                 | about execution  |                  |
    %|                  |                 | time, for        |                  |
    %|                  |                 | retrieval with   |                  |
    %|                  |                 | stats().         |                  |
    %+------------------+-----------------+------------------+------------------+
    %| regularity_check | OT_BOOL         | Throw exceptions | casadi::ProtoFun |
    %|                  |                 | when NaN or Inf  | ction            |
    %|                  |                 | appears during   |                  |
    %|                  |                 | evaluation       |                  |
    %+------------------+-----------------+------------------+------------------+
    %| reverse_options  | OT_DICT         | Options to be    | casadi::Function |
    %|                  |                 | passed to a      | Internal         |
    %|                  |                 | reverse mode     |                  |
    %|                  |                 | constructor      |                  |
    %+------------------+-----------------+------------------+------------------+
    %| rootfinder       | OT_STRING       | An implicit      | casadi::Integrat |
    %|                  |                 | function solver  | or               |
    %+------------------+-----------------+------------------+------------------+
    %| rootfinder_optio | OT_DICT         | Options to be    | casadi::Integrat |
    %| ns               |                 | passed to the    | or               |
    %|                  |                 | NLP Solver       |                  |
    %+------------------+-----------------+------------------+------------------+
    %| show_eval_warnin | OT_BOOL         | Show warnings    | casadi::OracleFu |
    %| gs               |                 | generated from   | nction           |
    %|                  |                 | function         |                  |
    %|                  |                 | evaluations      |                  |
    %|                  |                 | [true]           |                  |
    %+------------------+-----------------+------------------+------------------+
    %| simplify         | OT_BOOL         | Implement as MX  | casadi::Integrat |
    %|                  |                 | Function (codege | or               |
    %|                  |                 | neratable/serial |                  |
    %|                  |                 | izable) default: |                  |
    %|                  |                 | false            |                  |
    %+------------------+-----------------+------------------+------------------+
    %| simplify_options | OT_DICT         | Any options to   | casadi::Integrat |
    %|                  |                 | pass to          | or               |
    %|                  |                 | simplified form  |                  |
    %|                  |                 | Function         |                  |
    %|                  |                 | constructor      |                  |
    %+------------------+-----------------+------------------+------------------+
    %| specific_options | OT_DICT         | Options for      | casadi::OracleFu |
    %|                  |                 | specific auto-   | nction           |
    %|                  |                 | generated        |                  |
    %|                  |                 | functions,       |                  |
    %|                  |                 | overwriting the  |                  |
    %|                  |                 | defaults from    |                  |
    %|                  |                 | common_options.  |                  |
    %|                  |                 | Nested           |                  |
    %|                  |                 | dictionary.      |                  |
    %+------------------+-----------------+------------------+------------------+
    %| t0               | OT_DOUBLE       | [DEPRECATED]     | casadi::Integrat |
    %|                  |                 | Beginning of the | or               |
    %|                  |                 | time horizon     |                  |
    %+------------------+-----------------+------------------+------------------+
    %| tf               | OT_DOUBLE       | [DEPRECATED] End | casadi::Integrat |
    %|                  |                 | of the time      | or               |
    %|                  |                 | horizon          |                  |
    %+------------------+-----------------+------------------+------------------+
    %| transition       | OT_FUNCTION     | Function to be   | casadi::Integrat |
    %|                  |                 | called a zero-   | or               |
    %|                  |                 | crossing events  |                  |
    %+------------------+-----------------+------------------+------------------+
    %| user_data        | OT_VOIDPTR      | A user-defined   | casadi::Function |
    %|                  |                 | field that can   | Internal         |
    %|                  |                 | be used to       |                  |
    %|                  |                 | identify the     |                  |
    %|                  |                 | function or pass |                  |
    %|                  |                 | additional       |                  |
    %|                  |                 | information      |                  |
    %+------------------+-----------------+------------------+------------------+
    %| verbose          | OT_BOOL         | Verbose          | casadi::ProtoFun |
    %|                  |                 | evaluation  for  | ction            |
    %|                  |                 | debugging        |                  |
    %+------------------+-----------------+------------------+------------------+
    %
    %>Input scheme: casadi::IntegratorInput (INTEGRATOR_NUM_IN = 7)
    %
    %+-------------------+--------+---------------------------------------------+
    %|     Full name     | Short  |                 Description                 |
    %+===================+========+=============================================+
    %| INTEGRATOR_X0     | x0     | Differential state at the initial time.     |
    %+-------------------+--------+---------------------------------------------+
    %| INTEGRATOR_Z0     | z0     | Initial guess for the algebraic variable at |
    %|                   |        | the initial time.                           |
    %+-------------------+--------+---------------------------------------------+
    %| INTEGRATOR_P      | p      | Parameters.                                 |
    %+-------------------+--------+---------------------------------------------+
    %| INTEGRATOR_U      | u      | Piecewise constant control, a new control   |
    %|                   |        | interval starts at each output time.        |
    %+-------------------+--------+---------------------------------------------+
    %| INTEGRATOR_ADJ_XF | adj_xf | Adjoint seeds corresponding to the states   |
    %|                   |        | at the output times.                        |
    %+-------------------+--------+---------------------------------------------+
    %| INTEGRATOR_ADJ_ZF | adj_zf | Adjoint seeds corresponding to the          |
    %|                   |        | algebraic variables at the output times.    |
    %+-------------------+--------+---------------------------------------------+
    %| INTEGRATOR_ADJ_QF | adj_qf | Adjoint seeds corresponding to the          |
    %|                   |        | quadratures at the output times.            |
    %+-------------------+--------+---------------------------------------------+
    %
    %>Output scheme: casadi::IntegratorOutput (INTEGRATOR_NUM_OUT = 7)
    %
    %+-------------------+--------+---------------------------------------------+
    %|     Full name     | Short  |                 Description                 |
    %+===================+========+=============================================+
    %| INTEGRATOR_XF     | xf     | Differential state at all output times.     |
    %+-------------------+--------+---------------------------------------------+
    %| INTEGRATOR_ZF     | zf     | Algebraic variable at all output times.     |
    %+-------------------+--------+---------------------------------------------+
    %| INTEGRATOR_QF     | qf     | Quadrature state at all output times.       |
    %+-------------------+--------+---------------------------------------------+
    %| INTEGRATOR_ADJ_X0 | adj_x0 | Adjoint sensitivities corresponding to the  |
    %|                   |        | initial state.                              |
    %+-------------------+--------+---------------------------------------------+
    %| INTEGRATOR_ADJ_Z0 | adj_z0 | Adjoint sensitivities corresponding to the  |
    %|                   |        | algebraic variable guess.                   |
    %+-------------------+--------+---------------------------------------------+
    %| INTEGRATOR_ADJ_P  | adj_p  | Adjoint sensitivities corresponding to the  |
    %|                   |        | parameter vector.                           |
    %+-------------------+--------+---------------------------------------------+
    %| INTEGRATOR_ADJ_U  | adj_u  | Adjoint sensitivities corresponding to the  |
    %|                   |        | control vector.                             |
    %+-------------------+--------+---------------------------------------------+
    %
    %List of plugins
    %- cvodes
    %
    %- idas
    %
    %- collocation
    %
    %- erk
    %
    %- rosenbrock
    %
    %- rk
    %
    %Note: some of the plugins in this list might not be available on your
    %system.  Also, there might be extra plugins available to you that are not
    %listed here. You can obtain their documentation with
    %``Integrator.doc("myextraplugin")``
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %cvodes
    %------
    %
    %
    %
    %Interface to CVodes from the Sundials suite.
    %
    %A call to evaluate will integrate to the end.
    %
    %You can retrieve the entire state trajectory as follows, after the evaluate
    %call: Call reset. Then call integrate(t_i) and getOuput for a series of
    %times t_i.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_228
    %
    %>List of available options
    %
    %+-----------------------------+-----------+--------------------------------+
    %|             Id              |   Type    |          Description           |
    %+=============================+===========+================================+
    %| abstol                      | OT_DOUBLE | Absolute tolerence for the IVP |
    %|                             |           | solution                       |
    %+-----------------------------+-----------+--------------------------------+
    %| always_recalculate_jacobian | OT_BOOL   | Recalculate Jacobian before    |
    %|                             |           | factorizations, even if        |
    %|                             |           | Jacobian is current [default:  |
    %|                             |           | true]                          |
    %+-----------------------------+-----------+--------------------------------+
    %| disable_internal_warnings   | OT_BOOL   | Disable SUNDIALS internal      |
    %|                             |           | warning messages               |
    %+-----------------------------+-----------+--------------------------------+
    %| fsens_all_at_once           | OT_BOOL   | Calculate all right hand sides |
    %|                             |           | of the sensitivity equations   |
    %|                             |           | at once                        |
    %+-----------------------------+-----------+--------------------------------+
    %| fsens_err_con               | OT_BOOL   | include the forward            |
    %|                             |           | sensitivities in all error     |
    %|                             |           | controls                       |
    %+-----------------------------+-----------+--------------------------------+
    %| interpolation_type          | OT_STRING | Type of interpolation for the  |
    %|                             |           | adjoint sensitivities          |
    %+-----------------------------+-----------+--------------------------------+
    %| linear_multistep_method     | OT_STRING | Integrator scheme: BDF|adams   |
    %+-----------------------------+-----------+--------------------------------+
    %| linear_solver               | OT_STRING | A custom linear solver creator |
    %|                             |           | function [default: qr]         |
    %+-----------------------------+-----------+--------------------------------+
    %| linear_solver_options       | OT_DICT   | Options to be passed to the    |
    %|                             |           | linear solver                  |
    %+-----------------------------+-----------+--------------------------------+
    %| max_krylov                  | OT_INT    | Maximum Krylov subspace size   |
    %+-----------------------------+-----------+--------------------------------+
    %| max_multistep_order         | OT_INT    | Maximum order for the          |
    %|                             |           | (variable-order) multistep     |
    %|                             |           | method                         |
    %+-----------------------------+-----------+--------------------------------+
    %| max_num_steps               | OT_INT    | Maximum number of integrator   |
    %|                             |           | steps                          |
    %+-----------------------------+-----------+--------------------------------+
    %| max_order                   | OT_DOUBLE | Maximum order                  |
    %+-----------------------------+-----------+--------------------------------+
    %| max_step_size               | OT_DOUBLE | Max step size [default: 0/inf] |
    %+-----------------------------+-----------+--------------------------------+
    %| min_step_size               | OT_DOUBLE | Min step size [default: 0/0.0] |
    %+-----------------------------+-----------+--------------------------------+
    %| newton_scheme               | OT_STRING | Linear solver scheme in the    |
    %|                             |           | Newton method:                 |
    %|                             |           | DIRECT|gmres|bcgstab|tfqmr     |
    %+-----------------------------+-----------+--------------------------------+
    %| nonlin_conv_coeff           | OT_DOUBLE | Coefficient in the nonlinear   |
    %|                             |           | convergence test               |
    %+-----------------------------+-----------+--------------------------------+
    %| nonlinear_solver_iteration  | OT_STRING | Nonlinear solver type:         |
    %|                             |           | NEWTON|functional              |
    %+-----------------------------+-----------+--------------------------------+
    %| quad_err_con                | OT_BOOL   | Should the quadratures affect  |
    %|                             |           | the step size control          |
    %+-----------------------------+-----------+--------------------------------+
    %| reltol                      | OT_DOUBLE | Relative tolerence for the IVP |
    %|                             |           | solution                       |
    %+-----------------------------+-----------+--------------------------------+
    %| scale_abstol                | OT_BOOL   | Scale absolute tolerance by    |
    %|                             |           | nominal value                  |
    %+-----------------------------+-----------+--------------------------------+
    %| second_order_correction     | OT_BOOL   | Second order correction in the |
    %|                             |           | augmented system Jacobian      |
    %|                             |           | [true]                         |
    %+-----------------------------+-----------+--------------------------------+
    %| sensitivity_method          | OT_STRING | Sensitivity method:            |
    %|                             |           | SIMULTANEOUS|staggered         |
    %+-----------------------------+-----------+--------------------------------+
    %| step0                       | OT_DOUBLE | initial step size [default:    |
    %|                             |           | 0/estimated]                   |
    %+-----------------------------+-----------+--------------------------------+
    %| steps_per_checkpoint        | OT_INT    | Number of steps between two    |
    %|                             |           | consecutive checkpoints        |
    %+-----------------------------+-----------+--------------------------------+
    %| stop_at_end                 | OT_BOOL   | [DEPRECATED] Stop the          |
    %|                             |           | integrator at the end of the   |
    %|                             |           | interval                       |
    %+-----------------------------+-----------+--------------------------------+
    %| use_preconditioner          | OT_BOOL   | Precondition the iterative     |
    %|                             |           | solver [default: true]         |
    %+-----------------------------+-----------+--------------------------------+
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %idas
    %----
    %
    %
    %
    %Interface to IDAS from the Sundials suite.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_225
    %
    %>List of available options
    %
    %+---------------------------+-----------------+----------------------------+
    %|            Id             |      Type       |        Description         |
    %+===========================+=================+============================+
    %| abstol                    | OT_DOUBLE       | Absolute tolerence for the |
    %|                           |                 | IVP solution               |
    %+---------------------------+-----------------+----------------------------+
    %| abstolv                   | OT_DOUBLEVECTOR | Absolute tolerarance for   |
    %|                           |                 | each component             |
    %+---------------------------+-----------------+----------------------------+
    %| calc_ic                   | OT_BOOL         | Use IDACalcIC to get       |
    %|                           |                 | consistent initial         |
    %|                           |                 | conditions.                |
    %+---------------------------+-----------------+----------------------------+
    %| calc_icB                  | OT_BOOL         | Use IDACalcIC to get       |
    %|                           |                 | consistent initial         |
    %|                           |                 | conditions for backwards   |
    %|                           |                 | system [default: equal to  |
    %|                           |                 | calc_ic].                  |
    %+---------------------------+-----------------+----------------------------+
    %| cj_scaling                | OT_BOOL         | IDAS scaling on cj for the |
    %|                           |                 | user-defined linear solver |
    %|                           |                 | module                     |
    %+---------------------------+-----------------+----------------------------+
    %| constraints               | OT_INTVECTOR    | Constrain the solution     |
    %|                           |                 | y=[x,z]. 0 (default): no   |
    %|                           |                 | constraint on yi, 1: yi >= |
    %|                           |                 | 0.0, -1: yi <= 0.0, 2: yi  |
    %|                           |                 | > 0.0, -2: yi < 0.0.       |
    %+---------------------------+-----------------+----------------------------+
    %| disable_internal_warnings | OT_BOOL         | Disable SUNDIALS internal  |
    %|                           |                 | warning messages           |
    %+---------------------------+-----------------+----------------------------+
    %| first_time                | OT_DOUBLE       | First requested time as a  |
    %|                           |                 | fraction of the time       |
    %|                           |                 | interval                   |
    %+---------------------------+-----------------+----------------------------+
    %| fsens_err_con             | OT_BOOL         | include the forward        |
    %|                           |                 | sensitivities in all error |
    %|                           |                 | controls                   |
    %+---------------------------+-----------------+----------------------------+
    %| init_xdot                 | OT_DOUBLEVECTOR | Initial values for the     |
    %|                           |                 | state derivatives          |
    %+---------------------------+-----------------+----------------------------+
    %| interpolation_type        | OT_STRING       | Type of interpolation for  |
    %|                           |                 | the adjoint sensitivities  |
    %+---------------------------+-----------------+----------------------------+
    %| linear_solver             | OT_STRING       | A custom linear solver     |
    %|                           |                 | creator function [default: |
    %|                           |                 | qr]                        |
    %+---------------------------+-----------------+----------------------------+
    %| linear_solver_options     | OT_DICT         | Options to be passed to    |
    %|                           |                 | the linear solver          |
    %+---------------------------+-----------------+----------------------------+
    %| max_krylov                | OT_INT          | Maximum Krylov subspace    |
    %|                           |                 | size                       |
    %+---------------------------+-----------------+----------------------------+
    %| max_multistep_order       | OT_INT          | Maximum order for the      |
    %|                           |                 | (variable-order) multistep |
    %|                           |                 | method                     |
    %+---------------------------+-----------------+----------------------------+
    %| max_num_steps             | OT_INT          | Maximum number of          |
    %|                           |                 | integrator steps           |
    %+---------------------------+-----------------+----------------------------+
    %| max_order                 | OT_DOUBLE       | Maximum order              |
    %+---------------------------+-----------------+----------------------------+
    %| max_step_size             | OT_DOUBLE       | Maximim step size          |
    %+---------------------------+-----------------+----------------------------+
    %| newton_scheme             | OT_STRING       | Linear solver scheme in    |
    %|                           |                 | the Newton method:         |
    %|                           |                 | DIRECT|gmres|bcgstab|tfqmr |
    %+---------------------------+-----------------+----------------------------+
    %| nonlin_conv_coeff         | OT_DOUBLE       | Coefficient in the         |
    %|                           |                 | nonlinear convergence test |
    %+---------------------------+-----------------+----------------------------+
    %| quad_err_con              | OT_BOOL         | Should the quadratures     |
    %|                           |                 | affect the step size       |
    %|                           |                 | control                    |
    %+---------------------------+-----------------+----------------------------+
    %| reltol                    | OT_DOUBLE       | Relative tolerence for the |
    %|                           |                 | IVP solution               |
    %+---------------------------+-----------------+----------------------------+
    %| scale_abstol              | OT_BOOL         | Scale absolute tolerance   |
    %|                           |                 | by nominal value           |
    %+---------------------------+-----------------+----------------------------+
    %| second_order_correction   | OT_BOOL         | Second order correction in |
    %|                           |                 | the augmented system       |
    %|                           |                 | Jacobian [true]            |
    %+---------------------------+-----------------+----------------------------+
    %| sensitivity_method        | OT_STRING       | Sensitivity method:        |
    %|                           |                 | SIMULTANEOUS|staggered     |
    %+---------------------------+-----------------+----------------------------+
    %| step0                     | OT_DOUBLE       | initial step size          |
    %|                           |                 | [default: 0/estimated]     |
    %+---------------------------+-----------------+----------------------------+
    %| steps_per_checkpoint      | OT_INT          | Number of steps between    |
    %|                           |                 | two consecutive            |
    %|                           |                 | checkpoints                |
    %+---------------------------+-----------------+----------------------------+
    %| stop_at_end               | OT_BOOL         | [DEPRECATED] Stop the      |
    %|                           |                 | integrator at the end of   |
    %|                           |                 | the interval               |
    %+---------------------------+-----------------+----------------------------+
    %| suppress_algebraic        | OT_BOOL         | Suppress algebraic         |
    %|                           |                 | variables in the error     |
    %|                           |                 | testing                    |
    %+---------------------------+-----------------+----------------------------+
    %| use_preconditioner        | OT_BOOL         | Precondition the iterative |
    %|                           |                 | solver [default: true]     |
    %+---------------------------+-----------------+----------------------------+
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %collocation
    %-----------
    %
    %
    %
    %Fixed-step implicit Runge-Kutta integrator ODE/DAE integrator based on
    %collocation schemes
    %
    %The method is still under development
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_234
    %
    %>List of available options
    %
    %+---------------------------+-----------+----------------------------------+
    %|            Id             |   Type    |           Description            |
    %+===========================+===========+==================================+
    %| collocation_scheme        | OT_STRING | Collocation scheme:              |
    %|                           |           | radau|legendre                   |
    %+---------------------------+-----------+----------------------------------+
    %| interpolation_order       | OT_INT    | Order of the interpolating       |
    %|                           |           | polynomials                      |
    %+---------------------------+-----------+----------------------------------+
    %| number_of_finite_elements | OT_INT    | Target number of finite          |
    %|                           |           | elements. The actual number may  |
    %|                           |           | be higher to accommodate all     |
    %|                           |           | output times                     |
    %+---------------------------+-----------+----------------------------------+
    %| rootfinder                | OT_STRING | An implicit function solver      |
    %+---------------------------+-----------+----------------------------------+
    %| rootfinder_options        | OT_DICT   | Options to be passed to the NLP  |
    %|                           |           | Solver                           |
    %+---------------------------+-----------+----------------------------------+
    %| simplify                  | OT_BOOL   | Implement as MX  Function        |
    %|                           |           | (codegeneratable/serializable)   |
    %|                           |           | default: false                   |
    %+---------------------------+-----------+----------------------------------+
    %| simplify_options          | OT_DICT   | Any options to pass to           |
    %|                           |           | simplified form Function         |
    %|                           |           | constructor                      |
    %+---------------------------+-----------+----------------------------------+
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %erk
    %---
    %
    %
    %
    %Explicit Runge-Kutta integrator for ODEs: a pair of order 5(4) with adaptive
    %or fixed steps, or the classical method of order 4 with fixed steps.
    %
    %Steps are independent of the output times. Adaptive steps are chosen by
    %error control on the nominal states; with fixed steps, each run of steps
    %over a control group (or up to the end) is divided into equal steps of at
    %most step_size. Outputs inside a step come from a dense output (order 4 and
    %3 respectively) at no extra cost. Forward sensitivities are the exact
    %derivatives of the discrete solution and adjoint sensitivities are the exact
    %discrete adjoint of the taped steps. With fixed steps the tape has a known
    %bound, so adjoints can be code-generated; with adaptive steps, set
    %max_tape_steps.
    %
    %Zero-crossing events (DAE output zero, option transition) are located on the
    %dense output of the step in which a function becomes negative; integration
    %restarts from the state after the transition. Sensitivities, forward,
    %adjoint and forward-over-adjoint, include those of the event times.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2kb
    %
    %>List of available options
    %
    %+--------------------+--------------+--------------------------------------+
    %|         Id         |     Type     |             Description              |
    %+====================+==============+======================================+
    %| abstol             | OT_DOUBLE    | Absolute tolerance [1e-8]            |
    %+--------------------+--------------+--------------------------------------+
    %| control_group_size | OT_INTVECTOR | Number of output intervals in each   |
    %|                    |              | control group, over which the        |
    %|                    |              | controls, one column each, are       |
    %|                    |              | constant: a run of steps [default: 1 |
    %|                    |              | for each output interval]            |
    %+--------------------+--------------+--------------------------------------+
    %| max_num_steps      | OT_INT       | Adaptive steps: maximum number of    |
    %|                    |              | steps per output interval [10000]    |
    %+--------------------+--------------+--------------------------------------+
    %| max_step_size      | OT_DOUBLE    | Adaptive steps: maximum step size    |
    %|                    |              | [default: unbounded]                 |
    %+--------------------+--------------+--------------------------------------+
    %| max_tape_steps     | OT_INT       | Adaptive steps: capacity, in steps,  |
    %|                    |              | of a tape in the work vector, for    |
    %|                    |              | adjoint sensitivities; needed for    |
    %|                    |              | code generation [0: tape of          |
    %|                    |              | unbounded size]. With fixed steps,   |
    %|                    |              | the tape is sized exactly.           |
    %+--------------------+--------------+--------------------------------------+
    %| method             | OT_STRING    | Runge-Kutta method: 'rk45' (pair of  |
    %|                    |              | order 5(4), adaptive unless          |
    %|                    |              | step_size is set) or 'rk4'           |
    %|                    |              | (classical, order 4, fixed steps     |
    %|                    |              | only; default step_size (tf -        |
    %|                    |              | t0)/20) [rk45]                       |
    %+--------------------+--------------+--------------------------------------+
    %| min_step_size      | OT_DOUBLE    | Adaptive steps: minimum step size    |
    %|                    |              | [1e-14]                              |
    %+--------------------+--------------+--------------------------------------+
    %| quad_err_con       | OT_BOOL      | Adaptive steps: include the          |
    %|                    |              | quadratures in the error control     |
    %|                    |              | [true]                               |
    %+--------------------+--------------+--------------------------------------+
    %| reltol             | OT_DOUBLE    | Relative tolerance [1e-6]            |
    %+--------------------+--------------+--------------------------------------+
    %| step0              | OT_DOUBLE    | Adaptive steps: initial step size    |
    %|                    |              | [default: estimated]                 |
    %+--------------------+--------------+--------------------------------------+
    %| step_size          | OT_DOUBLE    | Fixed steps: each run of steps, over |
    %|                    |              | a control group or up to the end     |
    %|                    |              | without controls, is divided into    |
    %|                    |              | equal steps of at most step_size [0: |
    %|                    |              | adaptive steps]                      |
    %+--------------------+--------------+--------------------------------------+
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %rosenbrock
    %----------
    %
    %
    %
    %Rosenbrock-Wanner integrator for stiff ODEs and semi-explicit index-1 DAEs,
    %with adaptive or fixed steps.
    %
    %An 8-stage, stiffly accurate, L-stable method of order 5 with an embedded
    %method of order 4. Each step needs one Jacobian and one sparse QR
    %factorization; the method is linearly implicit, without Newton iterations.
    %Steps cross the output times within a control group, which are interpolated
    %by a dense output of order 4. Step sizes are chosen from the nominal
    %solution only, so forward sensitivities are the exact derivatives of the
    %discrete solution (internal numerical differentiation) and adjoint
    %sensitivities are the exact discrete adjoint of the taped steps. With
    %step_size, each run of steps over a control group is divided into equal
    %steps instead, and the tape has a known bound.
    %
    %Zero-crossing events (DAE output zero, option transition) are located on the
    %dense output of the step in which a function becomes negative; integration
    %restarts from the state after the transition. Sensitivities, forward,
    %adjoint and forward-over-adjoint, include those of the event times.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ka
    %
    %>List of available options
    %
    %+--------------------+--------------+--------------------------------------+
    %|         Id         |     Type     |             Description              |
    %+====================+==============+======================================+
    %| abstol             | OT_DOUBLE    | Absolute tolerance [1e-8]            |
    %+--------------------+--------------+--------------------------------------+
    %| control_group_size | OT_INTVECTOR | Number of output intervals in each   |
    %|                    |              | control group, over which the        |
    %|                    |              | controls, one column each, are       |
    %|                    |              | constant: a run of steps [default: 1 |
    %|                    |              | for each output interval]            |
    %+--------------------+--------------+--------------------------------------+
    %| init_max_iter      | OT_INT       | Maximum number of Newton iterations  |
    %|                    |              | for consistent algebraic states [20] |
    %+--------------------+--------------+--------------------------------------+
    %| init_tol           | OT_DOUBLE    | Tolerance on the scaled Newton step  |
    %|                    |              | when making the algebraic states     |
    %|                    |              | consistent [1e-3]                    |
    %+--------------------+--------------+--------------------------------------+
    %| max_num_steps      | OT_INT       | Adaptive steps: maximum number of    |
    %|                    |              | steps per output interval [10000]    |
    %+--------------------+--------------+--------------------------------------+
    %| max_step_size      | OT_DOUBLE    | Adaptive steps: maximum step size    |
    %|                    |              | [default: unbounded]                 |
    %+--------------------+--------------+--------------------------------------+
    %| max_tape_steps     | OT_INT       | Adaptive steps: capacity, in steps,  |
    %|                    |              | of a tape in the work vector, for    |
    %|                    |              | adjoint sensitivities; needed for    |
    %|                    |              | code generation [0: tape of          |
    %|                    |              | unbounded size]. With fixed steps,   |
    %|                    |              | the tape is sized exactly.           |
    %+--------------------+--------------+--------------------------------------+
    %| min_step_size      | OT_DOUBLE    | Adaptive steps: minimum step size    |
    %|                    |              | [1e-14]                              |
    %+--------------------+--------------+--------------------------------------+
    %| quad_err_con       | OT_BOOL      | Adaptive steps: include the          |
    %|                    |              | quadratures in the error control     |
    %|                    |              | [true]                               |
    %+--------------------+--------------+--------------------------------------+
    %| reltol             | OT_DOUBLE    | Relative tolerance [1e-6]            |
    %+--------------------+--------------+--------------------------------------+
    %| step0              | OT_DOUBLE    | Adaptive steps: initial step size    |
    %|                    |              | [default: estimated]                 |
    %+--------------------+--------------+--------------------------------------+
    %| step_size          | OT_DOUBLE    | Fixed steps: each run of steps, over |
    %|                    |              | a control group or up to the end     |
    %|                    |              | without controls, is divided into    |
    %|                    |              | equal steps of at most step_size [0: |
    %|                    |              | adaptive steps]                      |
    %+--------------------+--------------+--------------------------------------+
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %rk --
    %
    %
    %
    %Fixed-step explicit Runge-Kutta integrator for ODEs Currently implements
    %RK4.
    %
    %The method is still under development
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23a
    %
    %
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_21k
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L134
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L134-L137
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  INTEGRATOR(char name, char solver, struct:MX dae, struct opts)
    %  INTEGRATOR(char name, char solver, Function dae, struct opts)
    %  INTEGRATOR(char name, char solver, struct:SX dae, double t0, [double] tout, struct opts)
    %  INTEGRATOR(char name, char solver, struct:MX dae, double t0, [double] tout, struct opts)
    %  INTEGRATOR(char name, char solver, Function dae, double t0, [double] tout, struct opts)
    %
    %
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(865, varargin{:});
end
