classdef  Function < casadi.SharedObject & casadi.PrintableCommon & SwigRef
    %FUNCTION Function object.
    %
    %
    %
    %A Function instance is a general multiple-input, multiple-output function
    %where each input and output can be a sparse matrix. For an introduction to
    %this class, see the CasADi user guide.Function is a reference counted and
    %immutable class; copying a class instance is very cheap and its behavior
    %(with some exceptions) is not affected by calling its member functions. Each
    %input and output has a name (name_in, name_out) and a fixed sparsity pattern
    %(sparsity_in, sparsity_out). The same object can be evaluated numerically
    %(DM arguments) or symbolically (SX or MX arguments), differentiated
    %(jacobian, forward, reverse, factory), transformed (map, mapaccum, fold,
    %expand), code-generated (generate), serialized (serialize, save) and
    %inspected (print_dimensions, stats, info).
    %
    %Instances are created from expressions (the SX and MX constructors), from a
    %C body (jit), by combining other functions (conditional, if_else, map,
    %mapaccum) or by the solver constructors nlpsol, qpsol, rootfinder,
    %integrator, external. Printing shows the signature and the class name, e.g.
    %f:(x,y[2])->(r[2],s) SXFunction.
    %
    %The exceptions to immutability are options changed with change_option and
    %the cache of derivative functions.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y', 2);
    %  >> f = Function('f', {x, y}, {x*y, sin(x)}, {'x', 'y'}, {'r', 's'});
    %  >> f
    %  f:(x,y[2])->(r[2],s) SXFunction
    %  >> [r, s] = f(2, [3; 4]); disp(r), disp(s)
    %  [6, 8]
    %  0.909297
    %  >> res = f('x', 2, 'y', [3; 4]); disp(res.r), disp(res.s)
    %  [6, 8]
    %  0.909297
    %  >> z = MX.sym('z'); [r, s] = f(z, [3; 4]); disp(r), disp(s)
    %  f(z, [3, 4]){0}
    %  f(z, [3, 4]){1}
    %  
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1uw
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
    %| never_inline     | OT_BOOL         | Forbid inlining. | casadi::Function |
    %|                  |                 |                  | Internal         |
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
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(749, self);
          self.SwigClear();
        end
    end
    function varargout = expand(self,varargin)
    %EXPAND 
    %
    %  Function = EXPAND(self)
    %  Function = EXPAND(self, char name, struct opts)
    %
    %
    %.......
    %
    %::
    %
    %  EXPAND(self)
    %
    %
    %
    %Convert an MXFunction into an equivalent SXFunction.
    %
    %Evaluates the function symbolically with SX inputs and builds an SXFunction
    %from the result: every matrix node is unrolled into scalar instructions.
    %Evaluation of the result is typically faster per operation, at the cost of
    %memory proportional to the number of scalar operations. The name,
    %input/output names and the options of the original function (other than the
    %SX-specific ones given in ``opts``) are kept.
    %
    %Fails when the graph contains a node that has no scalar expansion, with
    %"eval_sx not defined for ...": for example calls to external functions or
    %linear solves (solve, inv) with a numerical plugin; use the "symbolicqr"
    %plugin for those. Fails when the function has free variables. An SXFunction
    %is returned unchanged (as a copy).
    %
    %
    %
    %Parameters:
    %    name: Name of the new function; defaults to the current name
    %    opts: Options for the SXFunction constructor, e.g. "live_variables", "cse"
    %
    %
    %
    %Returns:
    %    SXFunction
    %
    %::
    %
    %  >> x = MX.sym('x', 2);
    %  >> f = Function('f', {x}, {x'*x, 2*x}, {'x'}, {'q', 'y'});
    %  >> f, f.n_instructions()
    %  f:(x[2])->(q,y[2]) MXFunction
    %  7
    %  >> g = f.expand(); disp(g), disp(g.n_instructions())
    %  f:(x[2])->(q,y[2]) SXFunction
    %  10
    %  >> [q, y] = g([1; 2]); disp(q), disp(y)
    %  5
    %  [2, 4]
    %  >> f.expand('f_sx', struct('live_variables', false))
    %  f_sx:(x[2])->(q,y[2]) SXFunction
    %  >> A = MX.sym('A', 2, 2); h = Function('h', {A, x}, {solve(A, x)});
    %  >> try, h.expand(); catch e, disp(contains(e.message, 'eval_sx not defined')); end
    %  1
    %  >> Function('h', {A, x}, {solve(A, x, 'symbolicqr')}).expand().class_name()
    %  SXFunction
    %  
    %
    %See also: Function::Function, transform
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1v5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L608
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L312-L315
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  EXPAND(self, char name, struct opts)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(750, self, varargin{:});
    end
    function varargout = transform(self,varargin)
    %TRANSFORM 
    %
    %  Function = TRANSFORM(self, struct opts)
    %  Function = TRANSFORM(self, char fname, struct opts)
    %  Function = TRANSFORM(self, {{GenericType}} passes, struct opts)
    %  Function = TRANSFORM(self, char fname, {{GenericType}} passes, struct opts)
    %
    %
    %.......
    %
    %::
    %
    %  TRANSFORM(self, struct opts)
    %
    %
    %
    %Rebuild the function after graph simplification or other passes.
    %
    %Only defined for SXFunction and MXFunction. The result has the same
    %signature, names and options; only the expression graph differs.
    %
    %The dict form runs a single "simplify" pass whose tasks are selected with
    %boolean options, all defaulting to on except combine_terms:
    %
    %- empty_inputs: an input whose symbols do not occur in any output is replaced by an all-zero sparse matrix of the same shape (its nnz becomes 0)
    %- cse: common subexpression elimination
    %- ref_count: drop unreferenced nodes, repeated until a fixed point
    %- const_folding: evaluate constant subexpressions
    %- combine_terms: merge like terms of sums
    %
    %
    %
    %Unknown keys raise an error.
    %
    %The passes form runs an explicit list of passes in order. Each pass is a
    %list whose first entry is the verb:
    %
    %- ["simplify", task,...] with tasks from the list above; an integer before a task is its run count (N>0: N times, 0: until the graph stops shrinking)
    %- ["expand"]: expand to an SXFunction
    %- ["external", library, operation] or [..., opts]: a transform from a plugin library
    %
    %
    %
    %Here ``opts`` accepts only "verbose"; passing the boolean task options
    %raises an error. With "verbose": true the node and instruction counts
    %after each pass are printed.
    %
    %
    %
    %Parameters:
    %    fname: Name of the result; defaults to the current name
    %    passes: Explicit list of passes
    %    opts: Dict form: task booleans and "verbose"; passes form: "verbose" only
    %
    %::
    %
    %  >> z = MX.sym('z'); w = MX.sym('w');
    %  >> f = Function('f', {z, w}, {sin(z)*cos(z) + sin(z)*cos(z)}, {'z', 'w'}, {'r'});
    %  >> f, f.n_instructions()
    %  f:(z,w)->(r) MXFunction
    %  9
    %  >> g = f.transform(); disp(g), disp(g.n_instructions())
    %  f:(z,w[1x1,0nz])->(r) MXFunction
    %  6
    %  >> f.transform({{'simplify', 'cse'}}).n_instructions()
    %  6
    %  >> f.transform('fe', {{'expand'}})
    %  fe:(z,w)->(r) SXFunction
    %  >> try, f.transform({{'nope'}}); catch e, disp(contains(e.message, 'unknown pass')); end
    %  1
    %  
    %
    %See also: expand
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ig
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L713
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L359-L361
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  TRANSFORM(self, char fname, struct opts)
    %  TRANSFORM(self, {{GenericType}} passes, struct opts)
    %  TRANSFORM(self, char fname, {{GenericType}} passes, struct opts)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(751, self, varargin{:});
    end
    function varargout = n_in(self,varargin)
    %N_IN Get the number of function inputs.
    %
    %  int = N_IN(self)
    %
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> f = Function('f', {x, y}, {x+y, x-y, x*y});
    %  >> fprintf('%d %d\\n', f.n_in(), f.n_out())
    %  2 3
    %  >> Function('g', {}, {DM(1)}).n_in()
    %  0
    %  
    %
    %See also: n_out, name_in, size_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1v8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L774
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L971-L973
    %
    %
      [varargout{1:nargout}] = casadiMEX(752, self, varargin{:});
    end
    function varargout = n_out(self,varargin)
    %N_OUT Get the number of function outputs.
    %
    %  int = N_OUT(self)
    %
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> Function('f', {x}, {x, 2*x}).n_out()
    %  2
    %  
    %
    %See also: n_in, name_out, size_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1v9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L805
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L975-L977
    %
    %
      [varargout{1:nargout}] = casadiMEX(753, self, varargin{:});
    end
    function varargout = size1_in(self,varargin)
    %SIZE1_IN 
    %
    %  int = SIZE1_IN(self, int ind)
    %  int = SIZE1_IN(self, char iname)
    %
    %
    %.......
    %
    %::
    %
    %  SIZE1_IN(self, int ind)
    %
    %
    %
    %Get the shape of an input: rows, columns or both.
    %
    %size1_in is the number of rows, size2_in the number of columns and size_in
    %the pair (rows, columns). The input is selected by index or by name; an
    %unknown name raises an error listing the available names, an index out of
    %range raises an error.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('A', 2, 3), SX.sym('b', 2)}, {SX(0)}, {'A', 'b'}, {'c'});
    %  >> disp(f.size_in(0)), fprintf('%d %d\\n', f.size1_in('A'), f.size2_in('A'))
    %  2 3
    %  2 3
    %  >> f.size_in('b')
    %  2 1
    %  >> try, f.size_in('nope'); catch e, disp(contains(e.message, 'Available names')); end
    %  1
    %  
    %
    %See also: size_out, sparsity_in, nnz_in, numel_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1va
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L863
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L979-L981
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SIZE1_IN(self, char iname)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(754, self, varargin{:});
    end
    function varargout = size2_in(self,varargin)
    %SIZE2_IN 
    %
    %  int = SIZE2_IN(self, int ind)
    %  int = SIZE2_IN(self, char iname)
    %
    %
    %.......
    %
    %::
    %
    %  SIZE2_IN(self, int ind)
    %
    %
    %
    %Get the shape of an input: rows, columns or both.
    %
    %size1_in is the number of rows, size2_in the number of columns and size_in
    %the pair (rows, columns). The input is selected by index or by name; an
    %unknown name raises an error listing the available names, an index out of
    %range raises an error.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('A', 2, 3), SX.sym('b', 2)}, {SX(0)}, {'A', 'b'}, {'c'});
    %  >> disp(f.size_in(0)), fprintf('%d %d\\n', f.size1_in('A'), f.size2_in('A'))
    %  2 3
    %  2 3
    %  >> f.size_in('b')
    %  2 1
    %  >> try, f.size_in('nope'); catch e, disp(contains(e.message, 'Available names')); end
    %  1
    %  
    %
    %See also: size_out, sparsity_in, nnz_in, numel_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1va
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L865
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L983-L985
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SIZE2_IN(self, char iname)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(755, self, varargin{:});
    end
    function varargout = size_in(self,varargin)
    %SIZE_IN 
    %
    %  [int,int] = SIZE_IN(self, int ind)
    %  [int,int] = SIZE_IN(self, char iname)
    %
    %
    %.......
    %
    %::
    %
    %  SIZE_IN(self, int ind)
    %
    %
    %
    %Get the shape of an input: rows, columns or both.
    %
    %size1_in is the number of rows, size2_in the number of columns and size_in
    %the pair (rows, columns). The input is selected by index or by name; an
    %unknown name raises an error listing the available names, an index out of
    %range raises an error.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('A', 2, 3), SX.sym('b', 2)}, {SX(0)}, {'A', 'b'}, {'c'});
    %  >> disp(f.size_in(0)), fprintf('%d %d\\n', f.size1_in('A'), f.size2_in('A'))
    %  2 3
    %  2 3
    %  >> f.size_in('b')
    %  2 1
    %  >> try, f.size_in('nope'); catch e, disp(contains(e.message, 'Available names')); end
    %  1
    %  
    %
    %See also: size_out, sparsity_in, nnz_in, numel_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1va
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L867
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L995-L997
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SIZE_IN(self, char iname)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(756, self, varargin{:});
    end
    function varargout = size1_out(self,varargin)
    %SIZE1_OUT 
    %
    %  int = SIZE1_OUT(self, int ind)
    %  int = SIZE1_OUT(self, char oname)
    %
    %
    %.......
    %
    %::
    %
    %  SIZE1_OUT(self, int ind)
    %
    %
    %
    %Get the shape of an output: rows, columns or both.
    %
    %Same conventions as size_in, size1_in and size2_in.
    %
    %::
    %
    %  >> x = SX.sym('x', 3);
    %  >> f = Function('f', {x}, {x', SX(2, 2)});
    %  >> f.size_out(0), f.size_out('o1')
    %  1 3
    %  2 2
    %  >> fprintf('%d %d\\n', f.size1_out(0), f.size2_out(1))
    %  1 2
    %  
    %
    %See also: size_in, sparsity_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L911
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L987-L989
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SIZE1_OUT(self, char oname)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(757, self, varargin{:});
    end
    function varargout = size2_out(self,varargin)
    %SIZE2_OUT 
    %
    %  int = SIZE2_OUT(self, int ind)
    %  int = SIZE2_OUT(self, char oname)
    %
    %
    %.......
    %
    %::
    %
    %  SIZE2_OUT(self, int ind)
    %
    %
    %
    %Get the shape of an output: rows, columns or both.
    %
    %Same conventions as size_in, size1_in and size2_in.
    %
    %::
    %
    %  >> x = SX.sym('x', 3);
    %  >> f = Function('f', {x}, {x', SX(2, 2)});
    %  >> f.size_out(0), f.size_out('o1')
    %  1 3
    %  2 2
    %  >> fprintf('%d %d\\n', f.size1_out(0), f.size2_out(1))
    %  1 2
    %  
    %
    %See also: size_in, sparsity_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L913
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L991-L993
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SIZE2_OUT(self, char oname)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(758, self, varargin{:});
    end
    function varargout = size_out(self,varargin)
    %SIZE_OUT 
    %
    %  [int,int] = SIZE_OUT(self, int ind)
    %  [int,int] = SIZE_OUT(self, char oname)
    %
    %
    %.......
    %
    %::
    %
    %  SIZE_OUT(self, int ind)
    %
    %
    %
    %Get the shape of an output: rows, columns or both.
    %
    %Same conventions as size_in, size1_in and size2_in.
    %
    %::
    %
    %  >> x = SX.sym('x', 3);
    %  >> f = Function('f', {x}, {x', SX(2, 2)});
    %  >> f.size_out(0), f.size_out('o1')
    %  1 3
    %  2 2
    %  >> fprintf('%d %d\\n', f.size1_out(0), f.size2_out(1))
    %  1 2
    %  
    %
    %See also: size_in, sparsity_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L915
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L999-L1001
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SIZE_OUT(self, char oname)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(759, self, varargin{:});
    end
    function varargout = nnz_in(self,varargin)
    %NNZ_IN 
    %
    %  int = NNZ_IN(self)
    %  int = NNZ_IN(self, int ind)
    %  int = NNZ_IN(self, char iname)
    %
    %
    %.......
    %
    %::
    %
    %  NNZ_IN(self)
    %
    %
    %
    %Get the number of structural nonzeros of one input, or of all inputs.
    %
    %Without argument, the sum over all inputs. The nonzero count is what
    %numerical evaluation reads for the input; it is smaller than numel_in for
    %sparse inputs.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x', 2), SX.sym('D', Sparsity.diag(3))}, {SX(1)});
    %  >> fprintf('%d %d %d\\n', f.nnz_in(0), f.nnz_in(1), f.nnz_in())
    %  2 3 5
    %  >> fprintf('%d %d %d\\n', f.numel_in(0), f.numel_in(1), f.numel_in())
    %  2 9 11
    %  
    %
    %See also: nnz_out, numel_in, sparsity_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L961
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1003-L1005
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  NNZ_IN(self, int ind)
    %  NNZ_IN(self, char iname)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(760, self, varargin{:});
    end
    function varargout = nnz_out(self,varargin)
    %NNZ_OUT 
    %
    %  int = NNZ_OUT(self)
    %  int = NNZ_OUT(self, int ind)
    %  int = NNZ_OUT(self, char oname)
    %
    %
    %.......
    %
    %::
    %
    %  NNZ_OUT(self)
    %
    %
    %
    %Get the number of structural nonzeros of one output, or of all outputs.
    %
    %Without argument, the sum over all outputs.
    %
    %::
    %
    %  >> x = SX.sym('x', 2);
    %  >> f = Function('f', {x}, {x, diag(x), SX(1, 1)});
    %  >> fprintf('%d %d %d %d\\n', f.nnz_out(0), f.nnz_out(1), f.nnz_out(2), f.nnz_out())
    %  2 2 0 4
    %  
    %
    %See also: nnz_in, numel_out, sparsity_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vd
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1001
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1007-L1009
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  NNZ_OUT(self, int ind)
    %  NNZ_OUT(self, char oname)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(761, self, varargin{:});
    end
    function varargout = activity(self,varargin)
    %ACTIVITY Output signal activity induced by a given input activity.
    %
    %  [bool] = ACTIVITY(self, [bool] arg)
    %
    %
    %``arg`` is a flat activity mask over all input nonzeros (size nnz_in(), true
    %= active = possibly nonzero); the result is the corresponding mask over all
    %output nonzeros (size nnz_out()). An output that comes out inactive (false)
    %is guaranteed zero for any value of the active inputs. Unlike sparsity
    %propagation this exploits annihilation: an inactive operand of a multiply
    %kills the product.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ih
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1016
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1269-L1295
    %
    %
      [varargout{1:nargout}] = casadiMEX(762, self, varargin{:});
    end
    function varargout = numel_in(self,varargin)
    %NUMEL_IN 
    %
    %  int = NUMEL_IN(self)
    %  int = NUMEL_IN(self, int ind)
    %  int = NUMEL_IN(self, char iname)
    %
    %
    %.......
    %
    %::
    %
    %  NUMEL_IN(self)
    %
    %
    %
    %Get the number of elements (rows times columns) of one input, or of all.
    %
    %Counts structural zeros too, unlike nnz_in.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('D', Sparsity.diag(3))}, {SX(1)});
    %  >> fprintf('%d %d %d\\n', f.numel_in(0), f.nnz_in(0), f.numel_in('i0'))
    %  9 3 9
    %  
    %
    %See also: nnz_in, numel_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ve
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1050
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1011-L1013
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  NUMEL_IN(self, int ind)
    %  NUMEL_IN(self, char iname)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(763, self, varargin{:});
    end
    function varargout = numel_out(self,varargin)
    %NUMEL_OUT 
    %
    %  int = NUMEL_OUT(self)
    %  int = NUMEL_OUT(self, int ind)
    %  int = NUMEL_OUT(self, char oname)
    %
    %
    %.......
    %
    %::
    %
    %  NUMEL_OUT(self)
    %
    %
    %
    %Get the number of elements (rows times columns) of one output, or of all.
    %
    %::
    %
    %  >> x = SX.sym('x', 2);
    %  >> f = Function('f', {x}, {SX(2, 2), x});
    %  >> fprintf('%d %d %d\\n', f.numel_out(0), f.numel_out(1), f.numel_out())
    %  4 2 6
    %  
    %
    %See also: nnz_out, numel_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1088
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1015-L1017
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  NUMEL_OUT(self, int ind)
    %  NUMEL_OUT(self, char oname)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(764, self, varargin{:});
    end
    function varargout = name_in(self,varargin)
    %NAME_IN Get the name of input ``ind``; out of range raises an error.
    %
    %  {char} = NAME_IN(self)
    %  char = NAME_IN(self, int ind)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vi
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1182
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1151-L1157
    %
    %
    %.......
    %
    %::
    %
    %  NAME_IN(self)
    %
    %
    %
    %Get the names of all inputs, in order.
    %
    %Names come from the constructor; when none were given they are i0, i1, ...
    %Solver objects have fixed schemes, e.g. x0, p, lbx, ubx, lbg, ubg, lam_x0,
    %lam_g0 for nlpsol.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> Function('f', {x, y}, {x+y}).name_in()
    %  i0
    %  i1
    %  >> f = Function('f', {x, y}, {x+y}, {'x', 'y'}, {'r'});
    %  >> f.name_in(), f.name_in(1), f.name_out()
    %  x
    %  y
    %  y
    %  r
    %  
    %
    %See also: name_out, index_in, has_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1141
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1113-L1115
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  NAME_IN(self, int ind)
    %
    %
    %
    %Get the name of input ``ind``; out of range raises an error.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vi
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1182
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1151-L1157
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(765, self, varargin{:});
    end
    function varargout = name_out(self,varargin)
    %NAME_OUT Get the name of output ``ind``; out of range raises an error.
    %
    %  {char} = NAME_OUT(self)
    %  char = NAME_OUT(self, int ind)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1187
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1159-L1165
    %
    %
    %.......
    %
    %::
    %
    %  NAME_OUT(self)
    %
    %
    %
    %Get the names of all outputs, in order.
    %
    %Defaults are o0, o1, ... when the constructor was given no names.
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> Function('f', {x}, {x, 2*x}).name_out()
    %  o0
    %  o1
    %  
    %
    %See also: name_in, index_out, has_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1177
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1117-L1119
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  NAME_OUT(self, int ind)
    %
    %
    %
    %Get the name of output ``ind``; out of range raises an error.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1187
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1159-L1165
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(766, self, varargin{:});
    end
    function varargout = index_in(self,varargin)
    %INDEX_IN Get the index of the input with a given name.
    %
    %  int = INDEX_IN(self, char name)
    %
    %
    %Raises an error listing the available names when no input is called
    %``name``. Use has_in to test without raising.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x'), SX.sym('y')}, {SX(0)}, {'x', 'y'}, {'r'});
    %  >> fprintf('%d %d\\n', f.index_in('y'), f.index_out('r'))
    %  1 0
    %  >> try, f.index_in('z'); catch e, disp(contains(e.message, 'find entry "z"')); end
    %  1
    %  
    %
    %See also: index_out, has_in, name_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1236
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1121-L1127
    %
    %
      [varargout{1:nargout}] = casadiMEX(767, self, varargin{:});
    end
    function varargout = index_out(self,varargin)
    %INDEX_OUT Get the index of the output with a given name; unknown names raise an error.
    %
    %  int = INDEX_OUT(self, char name)
    %
    %
    %
    %
    %See also: index_in, has_out, name_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vl
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1243
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1129-L1135
    %
    %
      [varargout{1:nargout}] = casadiMEX(768, self, varargin{:});
    end
    function varargout = has_in(self,varargin)
    %HAS_IN Check whether an input with the given name exists.
    %
    %  bool = HAS_IN(self, char name)
    %
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x')}, {SX(0)}, {'x'}, {'r'});
    %  >> fprintf('%d %d %d %d\\n', f.has_in('x'), f.has_in('r'), f.has_out('r'), f.has_out('x'))
    %  1 0 1 0
    %  
    %
    %See also: has_out, index_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2c9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1274
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1137-L1142
    %
    %
      [varargout{1:nargout}] = casadiMEX(769, self, varargin{:});
    end
    function varargout = has_out(self,varargin)
    %HAS_OUT Check whether an output with the given name exists.
    %
    %  bool = HAS_OUT(self, char name)
    %
    %
    %
    %
    %See also: has_in, index_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ca
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1280
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1144-L1149
    %
    %
      [varargout{1:nargout}] = casadiMEX(770, self, varargin{:});
    end
    function varargout = default_in(self,varargin)
    %DEFAULT_IN Get the value used for input ``ind`` when a call by name omits it.
    %
    %  double = DEFAULT_IN(self, int ind)
    %
    %
    %When calling with a dict (or keyword arguments), every input that is not
    %given is filled with this scalar, broadcast to the input shape. For
    %functions built from expressions it is 0 unless option "default_in" was
    %set at construction. Solvers define their own: nlpsol uses -inf for lbx and
    %lbg, inf for ubx and ubg, 0 for the rest.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y', 2);
    %  >> f = Function('f', {x, y}, {x + y}, {'x', 'y'}, {'r'});
    %  >> disp(f.default_in(0)), res = f('x', 3); disp(res.r)
    %  0
    %  [3, 3]
    %  >> opts = struct('default_in', [1, 2]);
    %  >> g = Function('g', {x, y}, {x + y}, {'x', 'y'}, {'r'}, opts);
    %  >> disp(g.default_in(1)), res = g('x', 3); disp(res.r), res = g('y', [0; 1]); disp(res.r)
    %  2
    %  [5, 5]
    %  [1, 2]
    %  
    %
    %See also: max_in, min_in, nominal_in, convert_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vm
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1334
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1677-L1679
    %
    %
      [varargout{1:nargout}] = casadiMEX(771, self, varargin{:});
    end
    function varargout = max_in(self,varargin)
    %MAX_IN Get the largest admissible value of input ``ind`` (inf unless a solver.
    %
    %  double = MAX_IN(self, int ind)
    %
    %
    %restricts it)
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x')}, {SX(0)});
    %  >> fprintf('%g %g\\n', f.max_in(0), f.min_in(0))
    %  Inf -Inf
    %  
    %
    %See also: min_in, default_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vn
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1367
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1681-L1683
    %
    %
      [varargout{1:nargout}] = casadiMEX(772, self, varargin{:});
    end
    function varargout = min_in(self,varargin)
    %MIN_IN Get the smallest admissible value of input ``ind`` (-inf unless a solver.
    %
    %  double = MIN_IN(self, int ind)
    %
    %
    %restricts it)
    %
    %
    %
    %See also: max_in, default_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vo
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1376
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1685-L1687
    %
    %
      [varargout{1:nargout}] = casadiMEX(773, self, varargin{:});
    end
    function varargout = nominal_in(self,varargin)
    %NOMINAL_IN Get the nominal value of each nonzero of input ``ind``.
    %
    %  [double] = NOMINAL_IN(self, int ind)
    %
    %
    %A list of length nnz_in(ind), all ones unless the class defines scaling.
    %
    %::
    %
    %  >> x = SX.sym('x', 2);
    %  >> f = Function('f', {x}, {vertcat(x, 1)});
    %  >> f.nominal_in(0), f.nominal_out(0)
    %  1 1
    %  1 1 1
    %  
    %
    %See also: nominal_out, default_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vp
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1413
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1689-L1691
    %
    %
      [varargout{1:nargout}] = casadiMEX(774, self, varargin{:});
    end
    function varargout = nominal_out(self,varargin)
    %NOMINAL_OUT Get the nominal value of each nonzero of output ``ind``; all ones by
    %
    %  [double] = NOMINAL_OUT(self, int ind)
    %
    %default.
    %
    %
    %
    %See also: nominal_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1420
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1693-L1695
    %
    %
      [varargout{1:nargout}] = casadiMEX(775, self, varargin{:});
    end
    function varargout = sparsity_in(self,varargin)
    %SPARSITY_IN 
    %
    %  Sparsity = SPARSITY_IN(self, int ind)
    %  Sparsity = SPARSITY_IN(self, char iname)
    %
    %
    %.......
    %
    %::
    %
    %  SPARSITY_IN(self, int ind)
    %
    %
    %
    %Get the sparsity pattern of an input, by index or name.
    %
    %Numerical arguments are projected onto this pattern before evaluation:
    %entries outside it are dropped silently. Symbolic inputs keep the pattern of
    %the expression passed to the constructor.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('D', Sparsity.diag(2))}, {SX(0)}, {'D'}, {'r'});
    %  >> f.sparsity_in(0)
    %  2x2,2nz
    %  >> f.sparsity_in('D').is_diag()
    %  1
    %  >> f.sparsity_out(0)
    %  1x1
    %  
    %
    %See also: sparsity_out, size_in, nnz_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vr
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1469
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1167-L1173
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SPARSITY_IN(self, char iname)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(776, self, varargin{:});
    end
    function varargout = sparsity_out(self,varargin)
    %SPARSITY_OUT 
    %
    %  Sparsity = SPARSITY_OUT(self, int ind)
    %  Sparsity = SPARSITY_OUT(self, char iname)
    %
    %
    %.......
    %
    %::
    %
    %  SPARSITY_OUT(self, int ind)
    %
    %
    %
    %Get the sparsity pattern of an output, by index or name.
    %
    %Results of a numerical call are DM objects with exactly this pattern.
    %
    %
    %
    %See also: sparsity_in, size_out, nnz_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vs
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1481
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1183-L1189
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SPARSITY_OUT(self, char iname)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(777, self, varargin{:});
    end
    function varargout = is_diff_in(self,varargin)
    %IS_DIFF_IN 
    %
    %  [bool] = IS_DIFF_IN(self)
    %  bool = IS_DIFF_IN(self, int ind)
    %
    %
    %.......
    %
    %::
    %
    %  IS_DIFF_IN(self)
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
    %  IS_DIFF_IN(self, int ind)
    %
    %
    %
    %Check which inputs or outputs are marked differentiable.
    %
    %All true by default; set with options "is_diff_in" and "is_diff_out". A
    %non-differentiable input or output is skipped by jacobian, forward, reverse
    %and factory: the corresponding derivative blocks are all-zero sparse. The
    %signature printout marks them with a '#'. Without argument, the list for all
    %inputs or outputs is returned.
    %
    %::
    %
    %  >> x = SX.sym('x'); n = SX.sym('n');
    %  >> opts = struct('is_diff_in', [true, false]);
    %  >> f = Function('f', {x, n}, {x*n}, {'x', 'n'}, {'r'}, opts); disp(f)
    %  f:(x,#n)->(r) SXFunction
    %  >> f.is_diff_in(), f.is_diff_in(1), f.is_diff_out()
    %  1 0
    %  0
    %  1
    %  >> f.jacobian()
    %  jac_f:(x,#n,out_r[1x1,0nz])->(jac_r_x,#jac_r_n[1x1,0nz]) SXFunction
    %  
    %
    %See also: jacobian
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vt
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1539
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1199-L1205
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(778, self, varargin{:});
    end
    function varargout = is_diff_out(self,varargin)
    %IS_DIFF_OUT 
    %
    %  [bool] = IS_DIFF_OUT(self)
    %  bool = IS_DIFF_OUT(self, int ind)
    %
    %
    %.......
    %
    %::
    %
    %  IS_DIFF_OUT(self)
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
    %  IS_DIFF_OUT(self, int ind)
    %
    %
    %
    %Check which inputs or outputs are marked differentiable.
    %
    %All true by default; set with options "is_diff_in" and "is_diff_out". A
    %non-differentiable input or output is skipped by jacobian, forward, reverse
    %and factory: the corresponding derivative blocks are all-zero sparse. The
    %signature printout marks them with a '#'. Without argument, the list for all
    %inputs or outputs is returned.
    %
    %::
    %
    %  >> x = SX.sym('x'); n = SX.sym('n');
    %  >> opts = struct('is_diff_in', [true, false]);
    %  >> f = Function('f', {x, n}, {x*n}, {'x', 'n'}, {'r'}, opts); disp(f)
    %  f:(x,#n)->(r) SXFunction
    %  >> f.is_diff_in(), f.is_diff_in(1), f.is_diff_out()
    %  1 0
    %  0
    %  1
    %  >> f.jacobian()
    %  jac_f:(x,#n,out_r[1x1,0nz])->(jac_r_x,#jac_r_n[1x1,0nz]) SXFunction
    %  
    %
    %See also: jacobian
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vt
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1540
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1207-L1213
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(779, self, varargin{:});
    end
    function varargout = factory(self,varargin)
    %FACTORY Build a function computing derivatives by naming inputs and outputs.
    %
    %  Function = FACTORY(self, char name, {char} s_in, {char} s_out, struct:{char} aux, struct opts)
    %
    %
    %Only defined for SXFunction and MXFunction (other classes raise an error).
    %The new function takes the inputs listed in ``s_in`` and returns the outputs
    %listed in ``s_out``, in that order. Each entry is either an existing name or
    %a derivative request built from existing names with ':' separators:
    %
    %- inputs: "fwd:x" a forward seed for input x, "adj:r" an adjoint seed for output r, "lam:r" a multiplier for output r (used by ``aux``)
    %- outputs: "fwd:r" forward sensitivity, "adj:x" adjoint sensitivity, "jac:r:x" the Jacobian of r with respect to x, "grad:r:x" its gradient (r must be scalar), "hess:r:x:y" the Hessian of scalar r with respect to x and y
    %- an output may be prefixed with "triu:", "tril:" or "sym:" to return only the upper or lower triangle of a Hessian, or to symmetrize it
    %
    %
    %
    %The output names of the result have ':' replaced by '_' (jac:r:x becomes
    %jac_r_x). Non-differentiable inputs and outputs (is_diff_in/is_diff_out)
    %give all-zero blocks. An input that is needed by an output but not listed in
    %``s_in`` is treated as zero. An unknown name raises an error listing the
    %available names.
    %
    %
    %
    %Parameters:
    %    name: Name of the new function
    %    s_in: Input requests, see above
    %    s_out: Output requests, see above
    %    aux: Extra scalar outputs defined as linear combinations: {"gamma": ["f", "g"]} defines gamma = lam_f'*f + lam_g'*g, so that "grad:gamma:x" and "hess:gamma:x:x" are the Lagrangian gradient and Hessian with inputs "lam:f" and "lam:g"
    %    opts: "helper_options" and "final_options" (dicts for the intermediate and the returned function) and any Function option for the result
    %
    %::
    %
    %  >> x = SX.sym('x', 2); p = SX.sym('p');
    %  >> f = Function('f', {x, p}, {p*dot(x, x), x(1)*x(2)}, {'x', 'p'}, {'f', 'g'});
    %  >> g = f.factory('g', {'x', 'p'}, {'jac:f:x', 'hess:f:x:x', 'jac:g:x'}); disp(g)
    %  g:(x[2],p)->(jac_f_x[1x2],hess_f_x_x[2x2,2nz],jac_g_x[1x2]) SXFunction
    %  >> [jac_f_x, hess_f_x_x, jac_g_x] = g([1; 2], 3);
    %  >> jac_f_x, hess_f_x_x, jac_g_x
    %  [[6, 12]]
    %  [[6, 00],
    %   [00, 6]]
    %  [[2, 1]]
    %  >> aux = struct('gamma', {{'f', 'g'}});
    %  >> L = f.factory('L', {'x', 'p', 'lam:f', 'lam:g'}, {'grad:gamma:x'}, aux);
    %  >> L, L([1; 2], 3, 1, 2)
    %  L:(x[2],p,lam_f,lam_g)->(grad_gamma_x[2]) SXFunction
    %  [10, 14]
    %  >> h = f.factory('h', {'x', 'p', 'fwd:x', 'fwd:p'}, {'fwd:f'});
    %  >> h([1; 2], 3, [1; 0], 0)
    %  6
    %  >> try, f.factory('bad', {'x'}, {'jac:q:x'}); catch e, msg = e.message; end
    %  >> contains(msg, 'Cannot process "q" as output. Available: f,g.')
    %  1
    %  
    %
    %See also: jacobian, forward, reverse, which_depends
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mi
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1667
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L2009-L2020
    %
    %
      [varargout{1:nargout}] = casadiMEX(780, self, varargin{:});
    end
    function varargout = oracle(self,varargin)
    %ORACLE Get the user-supplied problem function behind a solver object.
    %
    %  Function = ORACLE(self)
    %
    %
    %For nlpsol, qpsol, rootfinder and integrator objects this is the Function
    %with the problem expressions (e.g. nlp:(x,p)->(f,g)); for other classes an
    %error is raised.
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> opts = struct('qpsol', 'qrqp', 'print_header', false, 'print_iteration', false);
    %  >> opts.print_time = false; opts.qpsol_options = struct('print_header', false);
    %  >> S = nlpsol('S', 'sqpmethod', struct('x', x, 'f', x^2), opts);
    %  >> S.oracle()
    %  nlp:(x,p[])->(f,g[0]) SXFunction
    %  >> try, S.oracle().oracle(); catch e, disp(contains(e.message, 'not defined')); end
    %  1
    %  
    %
    %See also: get_function, find_functions
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vu
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1727
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L2104-L2110
    %
    %
      [varargout{1:nargout}] = casadiMEX(781, self, varargin{:});
    end
    function varargout = wrap(self,varargin)
    %WRAP 
    %
    %  Function = WRAP(self)
    %  Function = WRAP(self, char name)
    %
    %
    %.......
    %
    %::
    %
    %  WRAP(self)
    %
    %
    %
    %Wrap in an MXFunction whose graph is a single call to this function.
    %
    %The wrapper has the same signature and names, carries over the derivative
    %options (ad_weight, ad_weight_sp, max_num_dir, is_diff_in/out,
    %derivative_of) and is cached by name. Classes without their own derivative
    %or slice implementation use it internally; it is also a way to give any
    %function a plain MX graph.
    %
    %
    %
    %Parameters:
    %    name: Name of the wrapper; defaults to "wrap_" + name()
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f = Function('f', {x}, {sin(x)}, {'x'}, {'y'});
    %  >> w = f.wrap(); disp(w), disp(w.n_instructions()), disp(w.get_function())
    %  wrap_f:(x)->(y) MXFunction
    %  3
    %  f
    %  >> f.wrap('g').name()
    %  g
    %  
    %
    %See also: wrap_as_needed, expand
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1780
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L2112-L2114
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  WRAP(self, char name)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(782, self, varargin{:});
    end
    function varargout = wrap_as_needed(self,varargin)
    %WRAP_AS_NEEDED 
    %
    %  Function = WRAP_AS_NEEDED(self, struct opts)
    %  Function = WRAP_AS_NEEDED(self, char name, struct opts)
    %
    %
    %.......
    %
    %::
    %
    %  WRAP_AS_NEEDED(self, struct opts)
    %
    %
    %
    %Wrap in an MXFunction constructed with the given options.
    %
    %Like wrap, but the wrapper is built with ``opts`` (merged with the
    %derivative options of this function) and is not cached. The named overload
    %returns this function itself when ``opts`` is empty and ``name`` equals its
    %current name; the unnamed overload always wraps, under the name "wrap_" +
    %name().
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f = Function('f', {x}, {sin(x)});
    %  >> f.wrap_as_needed('f', struct()).class_name()
    %  SXFunction
    %  >> f.wrap_as_needed(struct()).class_name()
    %  MXFunction
    %  >> f.wrap_as_needed('g', struct('ad_weight', 1)).name()
    %  g
    %  
    %
    %See also: wrap
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1832
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L2120-L2122
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  WRAP_AS_NEEDED(self, char name, struct opts)
    %
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(783, self, varargin{:});
    end
    function varargout = which_depends(self,varargin)
    %WHICH_DEPENDS Find which entries of an input the outputs depend on, linearly or not.
    %
    %  [bool] = WHICH_DEPENDS(self, char s_in, {char} s_out, int order, bool tr)
    %
    %
    %Returns one boolean per nonzero of input ``s_in:`` true when at least one of
    %the outputs ``s_out`` depends on that entry (``order`` 1) or depends on it
    %nonlinearly (``order`` 2). With ``tr`` true the relation is flipped: one
    %boolean per nonzero of the vertically concatenated outputs, true when it
    %depends on any entry of ``s_in``. The analysis is structural (it follows the
    %graph, not the values).
    %
    %
    %
    %Parameters:
    %    s_in: Name of one input
    %    s_out: Names of the outputs to inspect
    %    order: 1 (any dependence) or 2 (nonlinear dependence); other values raise
    %    tr: Transpose the relation, see above
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y', 2);
    %  >> f = Function('f', {x, y}, {x*y(1), y(2)^2 + x, 3}, {'x', 'y'}, {'a', 'b', 'c'});
    %  >> f.which_depends('y', {'a', 'b'})
    %  1 1
    %  >> f.which_depends('y', {'a', 'b'}, 2)
    %  0 1
    %  >> f.which_depends('y', {'a', 'b', 'c'}, 1, true)
    %  1 1 0
    %  >> f.which_depends('x', {'a'}, 2)
    %  0
    %  
    %
    %See also: factory, jac_sparsity
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vx
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1905
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L2023-L2030
    %
    %
      [varargout{1:nargout}] = casadiMEX(784, self, varargin{:});
    end
    function varargout = print_dimensions(self,varargin)
    %PRINT_DIMENSIONS Print the name and shape of every input and output.
    %
    %  std::ostream & = PRINT_DIMENSIONS(self)
    %
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x', 2), SX.sym('p')}, {SX(1, 3)}, {'x', 'p'}, {'r'});
    %  >> f.print_dimensions()
    %  Number of inputs: 2
    %  Input 0 ("x"): 2x1
    %  Input 1 ("p"): 1x1
    %  Number of outputs: 1
    %  Output 0 ("r"): 1x3
    %  
    %
    %See also: size_in, sparsity_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vy
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1951
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1340-L1342
    %
    %
      [varargout{1:nargout}] = casadiMEX(785, self, varargin{:});
    end
    function varargout = print_options(self,varargin)
    %PRINT_OPTIONS Print the name, type and description of every option of this class.
    %
    %  std::ostream & = PRINT_OPTIONS(self)
    %
    %
    %The list depends on the class (SXFunction, MXFunction, a solver plugin,
    %...). Options are set at construction; see change_option for the few that
    %can be changed afterwards.
    %
    %
    %
    %See also: print_option, has_option
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1vz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1962
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1344-L1346
    %
    %
      [varargout{1:nargout}] = casadiMEX(786, self, varargin{:});
    end
    function varargout = print_option(self,varargin)
    %PRINT_OPTION Print the type and description of one option; unknown names print a.
    %
    %  std::ostream & = PRINT_OPTION(self, char name)
    %
    %
    %notice
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x')}, {SX(0)});
    %  >> f.print_option('verbose')
    %  > "verbose"          [OT_BOOL]      "Verbose evaluation -- for debugging"
    %  
    %
    %See also: print_options, has_option
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1w0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L1995
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1348-L1350
    %
    %
      [varargout{1:nargout}] = casadiMEX(787, self, varargin{:});
    end
    function varargout = has_option(self,varargin)
    %HAS_OPTION Check whether this class accepts an option with the given name.
    %
    %  bool = HAS_OPTION(self, char option_name)
    %
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x')}, {SX(0)});
    %  >> fprintf('%d %d\\n', f.has_option('live_variables'), f.has_option('ipopt'))
    %  1 0
    %  
    %
    %See also: print_options, change_option
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1w1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2026
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1352-L1359
    %
    %
      [varargout{1:nargout}] = casadiMEX(788, self, varargin{:});
    end
    function varargout = change_option(self,varargin)
    %CHANGE_OPTION Change a debugging option on an existing object.
    %
    %  CHANGE_OPTION(self, char option_name, GenericType option_value)
    %
    %
    %Only options that do not change the numerical result can be changed:
    %"verbose", "regularity_check", "print_in", "print_out", "dump",
    %"dump_in", "dump_out", "dump_trace", "dump_dir", "dump_format",
    %"print_time", "record_time" and "print_instructions". Any other
    %existing option raises "cannot be changed"; an unknown name raises "does
    %not exist".
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x')}, {SX(0)});
    %  >> f.change_option('verbose', false)
    %  >> try, f.change_option('cse', true); catch e, msg = e.message; end
    %  >> contains(msg, 'Option ''cse'' cannot be changed')
    %  1
    %  
    %
    %See also: has_option
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1w2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2074
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1361-L1371
    %
    %
      [varargout{1:nargout}] = casadiMEX(789, self, varargin{:});
    end
    function varargout = reset_dump_count(self,varargin)
    %RESET_DUMP_COUNT Reset to zero the counter that numbers the files written by dump_in,.
    %
    %  RESET_DUMP_COUNT(self)
    %
    %
    %dump_out and dump_trace
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2dy
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2081
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1373-L1379
    %
    %
      [varargout{1:nargout}] = casadiMEX(790, self, varargin{:});
    end
    function varargout = uses_output(self,varargin)
    %USES_OUTPUT Check whether the derivative functions read the nondifferentiated outputs.
    %
    %  bool = USES_OUTPUT(self)
    %
    %
    %The functions returned by jacobian, forward and reverse always accept the
    %original outputs as extra inputs (out_r, ...). For most classes those inputs
    %are ignored and this returns false; it is true for classes that reuse the
    %outputs, for example to avoid recomputing a solver solution.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x')}, {SX(0)});
    %  >> f.uses_output()
    %  0
    %  
    %
    %See also: jacobian, forward, reverse
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1w3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2117
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1035-L1037
    %
    %
      [varargout{1:nargout}] = casadiMEX(791, self, varargin{:});
    end
    function varargout = jacobian_old(self,varargin)
    %JACOBIAN_OLD [DEPRECATED] Jacobian of output ``oind`` w.r.t. input ``iind``, followed by
    %
    %  Function = JACOBIAN_OLD(self, int iind, int oind)
    %
    %
    %all outputs; use factory with "jac:out:in" instead
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1w4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2125
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1040-L1046
    %
    %
      [varargout{1:nargout}] = casadiMEX(792, self, varargin{:});
    end
    function varargout = hessian_old(self,varargin)
    %HESSIAN_OLD [DEPRECATED] Hessian and gradient of scalar output ``oind`` w.r.t. input
    %
    %  Function = HESSIAN_OLD(self, int iind, int oind)
    %
    %
    %``iind``, followed by all outputs; use factory with "hess:out:in:in"
    %instead
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1w5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2132
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1048-L1056
    %
    %
      [varargout{1:nargout}] = casadiMEX(793, self, varargin{:});
    end
    function varargout = sparsity_jac(self,varargin)
    %SPARSITY_JAC 
    %
    %  Sparsity = SPARSITY_JAC(self, char iind, int oind, bool compact, bool symmetric)
    %  Sparsity = SPARSITY_JAC(self, int iind, int oind, bool compact, bool symmetric)
    %  Sparsity = SPARSITY_JAC(self, int iind, char oind, bool compact, bool symmetric)
    %  Sparsity = SPARSITY_JAC(self, char iind, char oind, bool compact, bool symmetric)
    %
    %
    %.......
    %
    %::
    %
    %  SPARSITY_JAC(self, char iind, int oind, bool compact, bool symmetric)
    %  SPARSITY_JAC(self, int iind, char oind, bool compact, bool symmetric)
    %  SPARSITY_JAC(self, char iind, char oind, bool compact, bool symmetric)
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
    %  SPARSITY_JAC(self, int iind, int oind, bool compact, bool symmetric)
    %
    %
    %
    %[DEPRECATED] Sparsity of the Jacobian of output ``oind`` w.r.t. input
    %``iind``; use jac_sparsity(oind, iind) (note the reversed argument order)
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2137
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1059-L1065
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(794, self, varargin{:});
    end
    function varargout = jacobian(self,varargin)
    %JACOBIAN Get a function computing all Jacobian blocks at once.
    %
    %  Function = JACOBIAN(self)
    %
    %
    %The result is named jac_<name> and takes all inputs followed by all outputs
    %(named out_<output>); the output values are only read when uses_output() is
    %true and may be passed as 0 otherwise. It returns one block per (output,
    %input) pair, ordered by output first: for f:(x,y)->(r,s) the outputs are
    %jac_r_x, jac_r_y, jac_s_x, jac_s_y. Blocks involving a non-differentiable
    %input or output are all-zero sparse. Each block is a size_out(o)-times-
    %size_in(i) matrix where the output and input are vectorized column-major;
    %blocks that are structurally zero have an all-zero sparsity pattern.
    %
    %The result is cached: calling jacobian again returns the same object as long
    %as it is alive. The derivative itself is built by symbolic AD for SX and MX
    %functions, by the solver's own sensitivity method for solver objects, or
    %raises "Derivatives cannot be calculated" for classes without any
    %derivative support. For a single block, factory("...", ..., ["jac:r:x"])
    %avoids computing the others.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y', 2);
    %  >> f = Function('f', {x, y}, {x*y, sin(x)}, {'x', 'y'}, {'r', 's'});
    %  >> J = f.jacobian(); disp(J)
    %  jac_f:(x,y[2],out_r[2x1,0nz],out_s[1x1,0nz])->(jac_r_x[2],jac_r_y[2x2,2nz],...) SXFunction
    %  >> [jac_r_x, jac_r_y, jac_s_x, jac_s_y] = J(1, [2; 3], 0, 0);
    %  >> jac_r_x, jac_r_y, jac_s_x, jac_s_y
    %  [2, 3]
    %  [[1, 00],
    %   [00, 1]]
    %  0.540302
    %  [[00, 00]]
    %  >> J.name_out()
    %  jac_r_x
    %  jac_r_y
    %  jac_s_x
    %  jac_s_y
    %  
    %
    %See also: factory, forward, reverse, jac_sparsity, uses_output
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1w6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2234
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1068-L1074
    %
    %
      [varargout{1:nargout}] = casadiMEX(795, self, varargin{:});
    end
    function varargout = call(self,varargin)
    %CALL 
    %
    %  struct:DM = CALL(self, struct:DM arg, bool always_inline, bool never_inline)
    %  {DM} = CALL(self, {DM} arg, bool always_inline, bool never_inline)
    %  {SX} = CALL(self, {SX} arg, bool always_inline, bool never_inline)
    %  struct:SX = CALL(self, struct:SX arg, bool always_inline, bool never_inline)
    %  struct:MX = CALL(self, struct:MX arg, bool always_inline, bool never_inline)
    %  {MX} = CALL(self, {MX} arg, bool always_inline, bool never_inline)
    %
    %
    %.......
    %
    %::
    %
    %  CALL(self, struct:DM arg, bool always_inline, bool never_inline)
    %  CALL(self, {SX} arg, bool always_inline, bool never_inline)
    %  CALL(self, struct:SX arg, bool always_inline, bool never_inline)
    %  CALL(self, struct:MX arg, bool always_inline, bool never_inline)
    %  CALL(self, {MX} arg, bool always_inline, bool never_inline)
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
    %  CALL(self, {DM} arg, bool always_inline, bool never_inline)
    %
    %
    %
    %Evaluate with a list or a dict of arguments; the result has the same form.
    %
    %This is the general evaluation entry point; the call operator (f(...) in
    %Python, C++ and MATLAB) is a shorthand for it. Argument lists must have
    %exactly n_in() entries. A dict maps input names to values; missing inputs
    %take default_in, unknown names raise an error. The result is a list of
    %n_out() values, or a dict keyed by output name.
    %
    %The argument type selects the evaluation mode:
    %
    %- DM (or anything convertible to DM, such as numbers and numeric arrays): numerical evaluation, returns DM
    %- SX: symbolic evaluation producing an SX expression; an MX function is expanded on the fly (fails if it contains non-expandable nodes)
    %- MX: symbolic evaluation producing a call node f(args){k} in the MX graph, unless the function is inlined
    %
    %
    %
    %Shapes: each argument must have the input shape, or be a scalar (broadcast
    %to all entries), a transposed vector, an empty matrix (treated as all
    %zeros), or N-by-(P*M) for an N-by-M input (P evaluations, outputs stacked
    %horizontally; other arguments are repeated). Anything else raises an error
    %that lists these rules. Sparsity is projected: entries outside sparsity_in
    %are ignored. When all inputs are scalar and the arguments are matrices of
    %one common shape, the function is applied elementwise. Numerical evaluation
    %of a function with free variables raises "Cannot evaluate ... since
    %variables [...] are free".
    %
    %
    %
    %Parameters:
    %    arg: List or dict of arguments, all of the same type
    %    res: Output: list or dict of results
    %    always_inline: MX only: expand the call into the caller's graph instead of creating a call node (SX functions are then inlined as scalar operations); combined with never_inline raises an error
    %    never_inline: SX only: keep the call as an opaque call node inside the SX expression instead of inlining it
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y', 2);
    %  >> f = Function('f', {x, y}, {x*y, sin(x)}, {'x', 'y'}, {'r', 's'});
    %  >> res = f.call({2, [3; 4]}); disp(res{1}), disp(res{2})
    %  [6, 8]
    %  0.909297
    %  >> res = f.call(struct('x', 2)); disp(res.r), disp(res.s)
    %  [0, 0]
    %  0.909297
    %  >> [r, s] = f(2, [3; 4]); disp(r), disp(s)
    %  [6, 8]
    %  0.909297
    %  >> res = f('x', 2, 'y', [3; 4]); disp(res.r), disp(res.s)
    %  [6, 8]
    %  0.909297
    %  >> [r, s] = f(2, DM([3, 5; 4, 6])); disp(r), disp(s)
    %  [[6, 10],
    %   [8, 12]]
    %  [[0.909297, 0.909297]]
    %  >> [r, s] = f(DM(0, 0), 3); disp(r), disp(s)
    %  [0, 0]
    %  0
    %  >> z = MX.sym('z'); w = MX.sym('w', 2);
    %  >> res = f.call({z, w}); disp(res{1}), disp(res{2})
    %  f(z, w){0}
    %  f(z, w){1}
    %  >> res = f.call({z, w}, true); disp(res{1}), disp(res{2})
    %  vertcat((z*w[0]), (z*w[1]))
    %  sin(z)
    %  >> a = SX.sym('a'); res = f.call({a, [1; 2]}); disp(res{1}), disp(res{2})
    %  [a, (2.*a)]
    %  sin(a)
    %  >> try, f(1); catch e, disp(contains(e.message, 'Expected 2, got 1')); end
    %  1
    %  >> try, f(1, [1; 2; 3]); catch e, disp(contains(e.message, 'Got 3-by-1')); end
    %  1
    %  
    %
    %See also: default_in, convert_in, map, mapsum
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1w7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2410
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L509-L516
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(796, self, varargin{:});
    end
    function varargout = mapsum(self,varargin)
    %MAPSUM Evaluate on horizontally stacked MX arguments and sum the results.
    %
    %  {MX} = MAPSUM(self, {MX} x, char parallelization)
    %
    %
    %Each argument is either the input itself or n copies stacked horizontally
    %(N-by-(n*M) for an N-by-M input); the largest such n sets the number of
    %evaluations and non-stacked arguments are shared across evaluations. Returns
    %the sum over the n evaluations of each output, as MX expressions calling an
    %internal map-and-reduce function.
    %
    %
    %
    %Parameters:
    %    x: List of n_in()  MX arguments
    %    parallelization: "serial" only; other values raise an error
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> f = Function('f', {x, y}, {x*y, x - y}, {'x', 'y'}, {'p', 'd'});
    %  >> res = f.mapsum({MX.sym('a'), MX.sym('b', 1, 3)}); disp(res{1})
    %  mapsum(a, b){0}
    %  >> res = f.mapsum({2, DM([1, 2, 3])}); disp(res{1}), disp(res{2})
    %  mapsum(2, [[1, 2, 3]]){0}
    %  mapsum(2, [[1, 2, 3]]){1}
    %  >> evalf(res{1})
    %  12
    %  
    %
    %See also: map, call
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2597
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L908-L915
    %
    %
      [varargout{1:nargout}] = casadiMEX(797, self, varargin{:});
    end
    function varargout = mapaccum(self,varargin)
    %MAPACCUM 
    %
    %  Function = MAPACCUM(self, int N, struct opts)
    %  Function = MAPACCUM(self, char name, int N, struct opts)
    %  Function = MAPACCUM(self, char name, int N, int n_accum, struct opts)
    %  Function = MAPACCUM(self, char name, int n, {char} accum_in, {char} accum_out, struct opts)
    %  Function = MAPACCUM(self, char name, int n, [int] accum_in, [int] accum_out, struct opts)
    %
    %
    %.......
    %
    %::
    %
    %  MAPACCUM(self, int N, struct opts)
    %  MAPACCUM(self, char name, int N, int n_accum, struct opts)
    %  MAPACCUM(self, char name, int n, {char} accum_in, {char} accum_out, struct opts)
    %  MAPACCUM(self, char name, int n, [int] accum_in, [int] accum_out, struct opts)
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
    %  MAPACCUM(self, char name, int N, struct opts)
    %
    %
    %
    %Create a function that applies this function N times, feeding outputs back.
    %
    %as inputs
    %
    %The first ``n_accum`` inputs are accumulators: in every step they take the
    %value of the first ``n_accum`` outputs of the previous step. For a step
    %f:(x, u)->(x_next, y) the result is F:(x0, U)->(X, Y) with U = horzcat(u0,
    %..., u_(N-1)), X = horzcat(x1, ..., x_N), Y = horzcat(y0, ..., y_(N-1)) and
    %x_(k+1), y_k = f(x_k, u_k). Non-accumulated inputs and all outputs are
    %stacked horizontally over the N steps; the accumulator inputs keep their
    %original shape. An accumulator output may be wider than its input (e.g.
    %1-by-2 feeding a 1-by-1 input): only the last columns are fed back.
    %
    %Compared with writing the loop in the host language the construction is much
    %faster and the graph is a tower of nested unrolled loops of at most ``base``
    %iterations (option "base", default 10; -1 unrolls completely). This keeps
    %memory use proportional to base rather than N at a small evaluation cost.
    %
    %The overloads differ in how accumulators are selected: a count ``n_accum``
    %(default 1), or explicit index/name lists ``accum_in`` and ``accum_out`` of
    %equal length that may pick arbitrary inputs and outputs. The unnamed
    %overload names the result "mapaccum_" + name(). fold is mapaccum returning
    %only the final accumulator state.
    %
    %
    %
    %Parameters:
    %    name: Name of the result
    %    N: Number of steps, must be positive
    %    n_accum: Number of leading inputs/outputs that are accumulated; at most min(n_in, n_out)
    %    opts: "base" plus options for the resulting MXFunction
    %
    %::
    %
    %  >> x = SX.sym('x'); u = SX.sym('u');
    %  >> step = Function('step', {x, u}, {x + u, x*u}, {'x', 'u'}, {'x_next', 'y'});
    %  >> F = step.mapaccum(3); disp(F)
    %  mapaccum_step:(x,u[1x3])->(x_next[1x3],y[1x3]) MXFunction
    %  >> [X, Y] = F(1, DM([1, 2, 3])); disp(X), disp(Y)
    %  [[2, 4, 7]]
    %  [[1, 4, 12]]
    %  >> step.mapaccum('F', 3, {'x'}, {'x_next'})
    %  F:(x,u[1x3])->(x_next[1x3],y[1x3]) MXFunction
    %  >> G = step.fold(3); disp(G)
    %  fold_step:(x,u[1x3])->(x_next,y[1x3]) MXFunction
    %  >> [X, Y] = G(1, DM([1, 2, 3])); disp(X), disp(Y)
    %  7
    %  [[1, 4, 12]]
    %  >> try, step.mapaccum(0); catch e, disp(contains(e.message, 'N must be positive')); end
    %  1
    %  
    %
    %See also: map, fold
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wi
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2702
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L671-L673
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(798, self, varargin{:});
    end
    function varargout = fold(self,varargin)
    %FOLD Create a function that applies this function N times, feeding outputs back.
    %
    %  Function = FOLD(self, int N, struct opts)
    %
    %
    %as inputs
    %
    %The first ``n_accum`` inputs are accumulators: in every step they take the
    %value of the first ``n_accum`` outputs of the previous step. For a step
    %f:(x, u)->(x_next, y) the result is F:(x0, U)->(X, Y) with U = horzcat(u0,
    %..., u_(N-1)), X = horzcat(x1, ..., x_N), Y = horzcat(y0, ..., y_(N-1)) and
    %x_(k+1), y_k = f(x_k, u_k). Non-accumulated inputs and all outputs are
    %stacked horizontally over the N steps; the accumulator inputs keep their
    %original shape. An accumulator output may be wider than its input (e.g.
    %1-by-2 feeding a 1-by-1 input): only the last columns are fed back.
    %
    %Compared with writing the loop in the host language the construction is much
    %faster and the graph is a tower of nested unrolled loops of at most ``base``
    %iterations (option "base", default 10; -1 unrolls completely). This keeps
    %memory use proportional to base rather than N at a small evaluation cost.
    %
    %The overloads differ in how accumulators are selected: a count ``n_accum``
    %(default 1), or explicit index/name lists ``accum_in`` and ``accum_out`` of
    %equal length that may pick arbitrary inputs and outputs. The unnamed
    %overload names the result "mapaccum_" + name(). fold is mapaccum returning
    %only the final accumulator state.
    %
    %
    %
    %Parameters:
    %    name: Name of the result
    %    N: Number of steps, must be positive
    %    n_accum: Number of leading inputs/outputs that are accumulated; at most min(n_in, n_out)
    %    opts: "base" plus options for the resulting MXFunction
    %
    %::
    %
    %  >> x = SX.sym('x'); u = SX.sym('u');
    %  >> step = Function('step', {x, u}, {x + u, x*u}, {'x', 'u'}, {'x_next', 'y'});
    %  >> F = step.mapaccum(3); disp(F)
    %  mapaccum_step:(x,u[1x3])->(x_next[1x3],y[1x3]) MXFunction
    %  >> [X, Y] = F(1, DM([1, 2, 3])); disp(X), disp(Y)
    %  [[2, 4, 7]]
    %  [[1, 4, 12]]
    %  >> step.mapaccum('F', 3, {'x'}, {'x_next'})
    %  F:(x,u[1x3])->(x_next[1x3],y[1x3]) MXFunction
    %  >> G = step.fold(3); disp(G)
    %  fold_step:(x,u[1x3])->(x_next,y[1x3]) MXFunction
    %  >> [X, Y] = G(1, DM([1, 2, 3])); disp(X), disp(Y)
    %  7
    %  [[1, 4, 12]]
    %  >> try, step.mapaccum(0); catch e, disp(contains(e.message, 'N must be positive')); end
    %  1
    %  
    %
    %See also: map, fold
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wi
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2714
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L661-L667
    %
    %
      [varargout{1:nargout}] = casadiMEX(799, self, varargin{:});
    end
    function varargout = map(self,varargin)
    %MAP 
    %
    %  Function = MAP(self, int n, char parallelization)
    %  Function = MAP(self, int n, [bool] reduce_in, [bool] reduce_out, struct opts)
    %  Function = MAP(self, int n, char parallelization, int max_num_threads)
    %  Function = MAP(self, char name, char parallelization, int n, {char} reduce_in, {char} reduce_out, struct opts)
    %  Function = MAP(self, char name, char parallelization, int n, [int] reduce_in, [int] reduce_out, struct opts)
    %
    %
    %.......
    %
    %::
    %
    %  MAP(self, int n, char parallelization)
    %
    %
    %
    %Create a function that evaluates this function n times on stacked arguments.
    %
    %For f:(a, p)->(s) the result is F:(A, P)->(S) with A = horzcat(a0, ...,
    %a_(n-1)), the same for P, and S = horzcat(f(a0, p0), ..., f(a_(n-1),
    %p_(n-1))). Every input and output is widened to n times its number of
    %columns; when calling, a non-widened argument is repeated for all
    %evaluations. The graph size and construction time are independent of n. For
    %n == 1 the function itself is returned; n < 1 raises "Degenerate map
    %operation".
    %
    %
    %
    %Parameters:
    %    n: Number of evaluations
    %    parallelization: How the evaluations are run: "serial" (a Map node evaluated in a loop; cached, so repeated calls return the same object), "openmp" (OpenMP parallel loop, requires an OpenMP build), "thread" (std::thread per evaluation), "unroll" (n explicit calls in an MXFunction), "inline" (like unroll with the calls inlined). Other values raise an error.
    %    max_num_threads: With "thread" or "openmp": split the n evaluations into at most this many parallel chunks, each a serial map
    %
    %::
    %
    %  >> x = SX.sym('x'); p = SX.sym('p');
    %  >> f = Function('f', {x, p}, {p*x^2}, {'x', 'p'}, {'y'});
    %  >> F = f.map(3); disp(F)
    %  map3_f:(x[1x3],p[1x3])->(y[1x3]) Map
    %  >> F(DM([1, 2, 3]), 2)
    %  [[2, 8, 18]]
    %  >> f.map(4, 'thread', 2)
    %  threadmap2_map2_f:(x[1x4],p[1x4])->(y[1x4]) ThreadMap
    %  >> f.map(3, 'unroll')
    %  f_3:(x[1x3],p[1x3])->(y[1x3]) MXFunction
    %  >> f.map(1).name()
    %  f
    %  
    %
    %See also: mapaccum, mapsum, call
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2792
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L861-L896
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  MAP(self, int n, [bool] reduce_in, [bool] reduce_out, struct opts)
    %  MAP(self, int n, char parallelization, int max_num_threads)
    %  MAP(self, char name, char parallelization, int n, {char} reduce_in, {char} reduce_out, struct opts)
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
    %  MAP(self, char name, char parallelization, int n, [int] reduce_in, [int] reduce_out, struct opts)
    %
    %
    %
    %Map where some inputs are shared and some outputs are summed.
    %
    %Inputs listed in ``reduce_in`` are not widened: the same value is used in
    %all n evaluations. Outputs listed in ``reduce_out`` are summed over the
    %evaluations instead of stacked. The index and name overloads build an
    %MXFunction around a plain map (``parallelization`` as in map; ``opts`` is
    %currently ignored). The boolean-mask overload creates a dedicated serial
    %MapSum node wrapped in an MXFunction built with ``opts``; masks must have
    %length n_in and n_out (an empty ``reduce_out`` means no reduction).
    %
    %::
    %
    %  >> x = SX.sym('x'); p = SX.sym('p');
    %  >> f = Function('f', {x, p}, {p*x, x}, {'x', 'p'}, {'y', 'z'});
    %  >> F = f.map('F', 'serial', 3, {'p'}, {'y'}); disp(F)
    %  F:(x[1x3],p)->(y,z[1x3]) MXFunction
    %  >> [y, z] = F(DM([1, 2, 3]), 2); disp(y), disp(z)
    %  12
    %  [[1, 2, 3]]
    %  >> G = f.map(3, [false, true], [true, false]);
    %  >> [y, z] = G(DM([1, 2, 3]), 2); disp(y), disp(z)
    %  12
    %  [[1, 2, 3]]
    %  
    %
    %See also: map, mapsum
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2854
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L797-L818
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(800, self, varargin{:});
    end
    function varargout = slice(self,varargin)
    %SLICE Create a function with a subset or reordering of the inputs and outputs.
    %
    %  Function = SLICE(self, char name, [int] order_in, [int] order_out, struct opts)
    %
    %
    %The expressions are unchanged; only the lists of inputs and outputs are
    %rearranged. Indices may be repeated or omitted. An omitted input that an
    %output depends on makes the result have free variables (construction then
    %fails unless "allow_free" is in ``opts``). Classes other than SXFunction
    %and MXFunction are wrapped first.
    %
    %
    %
    %Parameters:
    %    name: Name of the result
    %    order_in: Indices of the original inputs to keep, in the new order
    %    order_out: Indices of the original outputs to keep, in the new order
    %    opts: Options for the new function
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> f = Function('f', {x, y}, {x + y, x - y, 2*x}, {'x', 'y'}, {'a', 'b', 'c'});
    %  >> g = f.slice('g', [1, 0], [2, 0]); disp(g)
    %  g:(y,x)->(c,a) SXFunction
    %  >> [c, a] = g(1, 2); disp(c), disp(a)
    %  4
    %  3
    %  >> f.slice('h', 0, 2)
    %  h:(x)->(c) SXFunction
    %  
    %
    %See also: factory
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wl
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2923
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L899-L906
    %
    %
      [varargout{1:nargout}] = casadiMEX(801, self, varargin{:});
    end
    function varargout = forward(self,varargin)
    %FORWARD Get a function computing ``nfwd`` forward directional derivatives.
    %
    %  Function = FORWARD(self, int nfwd)
    %
    %
    %The result is named fwd<nfwd>_<name> and has n_in + n_out + n_in inputs: the
    %original inputs, the original outputs (out_<name>, read only when
    %uses_output() is true) and the forward seeds fwd_<input>, each with nfwd
    %times the columns of the input. Its n_out outputs fwd_<output> are the
    %forward sensitivities, nfwd stacked horizontally. Uses the class' own
    %forward mode when available ("enable_forward"), finite differences when
    %"enable_fd" is set, or otherwise the full Jacobian; raises "Derivatives
    %cannot be calculated" when none applies. Results are cached while alive.
    %``nfwd`` must be positive.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y', 2);
    %  >> f = Function('f', {x, y}, {x*y, sin(x)}, {'x', 'y'}, {'r', 's'});
    %  >> F = f.forward(1); disp(F)
    %  fwd1_f:(x,y[2],out_r[2x1,0nz],out_s[1x1,0nz],fwd_x,fwd_y[2])->(...) SXFunction
    %  >> [fwd_r, fwd_s] = F(1, [2; 3], 0, 0, 1, [0; 0]); disp(fwd_r), disp(fwd_s)
    %  [2, 3]
    %  0.540302
    %  >> f.forward(2)
    %  fwd2_f:(x,y[2],out_r[2x1,0nz],out_s[1x1,0nz],fwd_x[1x2],fwd_y[2x2])->(...) SXFunction
    %  
    %
    %See also: reverse, jacobian, factory
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3220
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1324-L1330
    %
    %
      [varargout{1:nargout}] = casadiMEX(805, self, varargin{:});
    end
    function varargout = reverse(self,varargin)
    %REVERSE Get a function computing ``nadj`` reverse (adjoint) directional derivatives.
    %
    %  Function = REVERSE(self, int nadj)
    %
    %
    %The result is named adj<nadj>_<name> and has n_in + n_out + n_out inputs:
    %the original inputs, the original outputs (out_<name>) and the adjoint seeds
    %adj_<output>, each with nadj times the columns of the output. Its n_in
    %outputs adj_<input> are the adjoint sensitivities, nadj stacked
    %horizontally. Falls back to the full Jacobian when the class has no reverse
    %mode; raises when it has no derivatives at all. Results are cached while
    %alive. ``nadj`` must be positive.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y', 2);
    %  >> f = Function('f', {x, y}, {x*y, sin(x)}, {'x', 'y'}, {'r', 's'});
    %  >> R = f.reverse(1); disp(R)
    %  adj1_f:(x,y[2],out_r[2x1,0nz],out_s[1x1,0nz],adj_r[2],adj_s)->(adj_x,adj_y[2]) SXFunction
    %  >> [adj_x, adj_y] = R(1, [2; 3], 0, 0, [1; 1], 0); disp(adj_x), disp(adj_y)
    %  5
    %  [1, 1]
    %  
    %
    %See also: forward, jacobian, factory
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wr
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3271
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1332-L1338
    %
    %
      [varargout{1:nargout}] = casadiMEX(806, self, varargin{:});
    end
    function varargout = jac_sparsity(self,varargin)
    %JAC_SPARSITY Get the sparsity pattern of the Jacobian of output ``oind`` w.r.t. input.
    %
    %  {Sparsity} = JAC_SPARSITY(self, bool compact)
    %  Sparsity = JAC_SPARSITY(self, int oind, int iind, bool compact)
    %
    %
    %``iind``
    %
    %::
    %
    %  >> x = SX.sym('x'); D = SX.sym('D', Sparsity.diag(2));
    %  >> f = Function('f', {x, D}, {x*D, sin(x)});
    %  >> f.jac_sparsity(0, 1), f.jac_sparsity(0, 1, true), f.jac_sparsity(1, 1)
    %  4x4,2nz
    %  2x2,2nz
    %  1x4,0nz
    %  
    %
    %See also: jacobian
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wt
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3370
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1103-L1111
    %
    %
    %.......
    %
    %::
    %
    %  JAC_SPARSITY(self, bool compact)
    %
    %
    %
    %Get the sparsity patterns of all Jacobian blocks.
    %
    %One pattern per (output, input) pair, ordered by output first, as in
    %jacobian. Patterns are computed by sparsity propagation the first time and
    %cached.
    %
    %
    %
    %Parameters:
    %    compact: When true, the pattern is over the nonzeros of output and input (nnz_out-by-nnz_in) rather than over all elements (numel_out-by-numel_in)
    %
    %::
    %
    %  >> x = SX.sym('x'); D = SX.sym('D', Sparsity.diag(2));
    %  >> f = Function('f', {x, D}, {x*D, sin(x)});
    %  >> sp = f.jac_sparsity(); disp(numel(sp)), cellfun(@disp, sp)
    %  4
    %  4x1,2nz
    %  4x4,2nz
    %  1x1
    %  1x4,0nz
    %  >> cellfun(@disp, f.jac_sparsity(true))
    %  2x1
    %  2x2,2nz
    %  1x1
    %  1x2,0nz
    %  
    %
    %See also: jacobian, which_depends
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ws
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3332
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1092-L1101
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  JAC_SPARSITY(self, int oind, int iind, bool compact)
    %
    %
    %
    %Get the sparsity pattern of the Jacobian of output ``oind`` w.r.t. input.
    %
    %``iind``
    %
    %::
    %
    %  >> x = SX.sym('x'); D = SX.sym('D', Sparsity.diag(2));
    %  >> f = Function('f', {x, D}, {x*D, sin(x)});
    %  >> f.jac_sparsity(0, 1), f.jac_sparsity(0, 1, true), f.jac_sparsity(1, 1)
    %  4x4,2nz
    %  2x2,2nz
    %  1x4,0nz
    %  
    %
    %See also: jacobian
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wt
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3370
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1103-L1111
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(807, self, varargin{:});
    end
    function varargout = generate(self,varargin)
    %GENERATE Generate C code into a file named after the function (name() + ".c")
    %
    %  char = GENERATE(self, struct opts)
    %  char = GENERATE(self, char fname, struct opts)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3461
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1386-L1388
    %
    %
    %.......
    %
    %::
    %
    %  GENERATE(self, struct opts)
    %
    %
    %
    %Generate C code into a file named after the function (name() + ".c")
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3461
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1386-L1388
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  GENERATE(self, char fname, struct opts)
    %
    %
    %
    %Generate self-contained C code for the function.
    %
    %Writes ``fname`` (a ".c" suffix is added when missing; the base name must
    %satisfy check_name) in the current directory and returns the file name. The
    %generated file exports, for a function named f, the evaluation routine int
    %f(const casadi_real** arg, casadi_real** res, casadi_int* iw, casadi_real*
    %w, int mem) plus f_n_in, f_n_out, f_name_in, f_name_out, f_sparsity_in,
    %f_sparsity_out, f_work, f_checkout, f_release, f_incref, f_decref and
    %f_default_in. The arrays hold the nonzeros of each input and output in
    %column-major order; work vector sizes come from f_work. Functions embedded
    %in the graph (solvers, maps, ...) are generated too when they support code
    %generation; otherwise an error is raised. The same file can hold several
    %functions via the CodeGenerator class.
    %
    %
    %
    %Parameters:
    %    fname: File name, e.g. "f.c" or "f"
    %    opts: Code generator options: "with_header" (also write a.h file), "main" (add a main() reading inputs from a file written by generate_in), "casadi_real" (scalar type, default "double"), "casadi_int" (integer type), "with_mem" (simplified memory API), "mex", "cpp", "indent", "prefix", "verbose", "with_export", "with_import", "include_math", "infinity", "nan", "real_min", "unroll_args", "codegen_scalars", "avoid_stack", "thread_safe", "force_canonical"
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y', 2);
    %  >> f = Function('f', {x, y}, {x*y, sin(x)}, {'x', 'y'}, {'r', 's'});
    %  >> fname = f.generate('f.c'); disp(fname), disp(isfile('f.c'))
    %  f.c
    %  1
    %  >> src = fileread('f.c');
    %  >> disp(contains(src, 'int f(const casadi_real** arg, casadi_real** res'))
    %  1
    %  >> contains(src, 'f_n_in')
    %  1
    %  >> delete('f.c');
    %  >> f.generate('g', struct('with_header', true)), isfile('g.h')
    %  g.c
    %  1
    %  >> delete('g.c'); delete('g.h');
    %  
    %
    %See also: CodeGenerator, generate_in, generate_out, jit, external
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wu
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3456
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1390-L1394
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(808, self, varargin{:});
    end
    function varargout = generate_dependencies(self,varargin)
    %GENERATE_DEPENDENCIES Generate C code for the problem functions of a solver object.
    %
    %  char = GENERATE_DEPENDENCIES(self, char fname, struct opts)
    %
    %
    %Only defined for solver classes built on an oracle (nlpsol, rootfinder,
    %integrator, ...): writes code for the helper functions (e.g. nlp_f,
    %nlp_jac_g) into ``fname`` and returns the file name. Other classes raise an
    %error. The library compiled from this file can be loaded with external and
    %passed back to the solver constructor in place of the symbolic problem.
    %
    %
    %
    %Parameters:
    %    fname: File name
    %    opts: Code generator options, as for generate
    %
    %
    %
    %See also: generate, external
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ww
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3477
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1396-L1398
    %
    %
      [varargout{1:nargout}] = casadiMEX(809, self, varargin{:});
    end
    function varargout = generate_in(self,varargin)
    %GENERATE_IN 
    %
    %  {DM} = GENERATE_IN(self, char fname)
    %  GENERATE_IN(self, char fname, {DM} arg)
    %
    %
    %.......
    %
    %::
    %
    %  GENERATE_IN(self, char fname)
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
    %  GENERATE_IN(self, char fname, {DM} arg)
    %
    %
    %
    %Write or read a text file with the nonzeros of all inputs.
    %
    %With arguments, writes the nonzeros of ``arg`` (one value per line, in input
    %order) to ``fname``; this is the input format read by code generated with
    %option "main". Without arguments, reads such a file back into a list of DM
    %with the input sparsities. The arguments follow the shape rules of call
    %(scalars are broadcast); a file with the wrong number of values raises a
    %dimension error.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x'), SX.sym('y', 2)}, {SX(0)});
    %  >> f.generate_in('f_in.txt', {1, [2; 3]});
    %  >> fileread('f_in.txt')
    %  1.0000000000000000e+00
    %  2.0000000000000000e+00
    %  3.0000000000000000e+00
    %  >> arg = f.generate_in('f_in.txt'); disp(arg{1}), disp(arg{2})
    %  1
    %  [2, 3]
    %  >> delete('f_in.txt');
    %  
    %
    %See also: generate_out, nz_from_in, nz_to_in, generate
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wx
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3536
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1400-L1413
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(810, self, varargin{:});
    end
    function varargout = generate_out(self,varargin)
    %GENERATE_OUT 
    %
    %  {DM} = GENERATE_OUT(self, char fname)
    %  GENERATE_OUT(self, char fname, {DM} arg)
    %
    %
    %.......
    %
    %::
    %
    %  GENERATE_OUT(self, char fname)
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
    %  GENERATE_OUT(self, char fname, {DM} arg)
    %
    %
    %
    %Write or read a text file with the nonzeros of all outputs.
    %
    %Same format as generate_in, for the outputs: the file written by generated
    %code with option "main" can be read back and compared with the result of
    %call.
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f = Function('f', {x}, {x, 2*x});
    %  >> f.generate_out('f_out.txt', f.call({1.5}));
    %  >> res = f.generate_out('f_out.txt'); disp(res{1}), disp(res{2})
    %  1.5
    %  3
    %  >> delete('f_out.txt');
    %  
    %
    %See also: generate_in, nz_from_out, nz_to_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wy
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3586
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1415-L1428
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(811, self, varargin{:});
    end
    function varargout = serialize(self,varargin)
    %SERIALIZE Serialize to a string that deserialize turns back into an equal function.
    %
    %  char = SERIALIZE(self, struct opts)
    %
    %
    %Any Function can be serialized, including solvers and functions with
    %embedded calls; a just-in-time compiled function is stored according to
    %option "jit_serialize". The string is binary-safe text; it is also what
    %the Python pickle protocol and MATLAB save use.
    %
    %
    %
    %Parameters:
    %    opts: "debug" (bool) adds consistency markers to the stream
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f = Function('f', {x}, {sin(x)}, {'x'}, {'y'});
    %  >> s = f.serialize(); g = Function.deserialize(s); disp(g), disp(g(1))
    %  f:(x)->(y) SXFunction
    %  0.841471
    %  
    %
    %See also: deserialize, save, load
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1x2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3705
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1471-L1475
    %
    %
      [varargout{1:nargout}] = casadiMEX(812, self, varargin{:});
    end
    function varargout = export_graph(self,varargin)
    %EXPORT_GRAPH Return the .casadi_viz JSON bundle without writing a file.
    %
    %  char = EXPORT_GRAPH(self, struct opts)
    %  EXPORT_GRAPH(self, char fname, struct opts)
    %
    %
    %Uses the same graph options as the filename overload.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2k4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3729
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/visualizer.cpp#L507-L509
    %
    %
    %.......
    %
    %::
    %
    %  EXPORT_GRAPH(self, struct opts)
    %
    %
    %
    %Return the .casadi_viz JSON bundle without writing a file.
    %
    %Uses the same graph options as the filename overload.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2k4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3729
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/visualizer.cpp#L507-L509
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  EXPORT_GRAPH(self, char fname, struct opts)
    %
    %
    %
    %Export a Function graph as .html, .dot, or .casadi_viz.
    %
    %HTML and .casadi_viz embed the serialized Function, decoded by the browser
    %viewer; any serializable Function works, and helpers such as nlp_hess_l can
    %be explored. include_functions (default true) shows called and helper
    %Functions in the viewer. DOT is standalone Graphviz of an SX/MX root graph
    %only. Options show_matrix_contents and show_matrix_sizes (both default true)
    %control matrix detail and dimensions. Load dump_trace JSONL files in the
    %viewer to replay numerical evaluation. Options: view (function, expression;
    %default function), direction (LR, RL, TB, BT; expression view only; default
    %TB), viz_js (local Viz.js global bundle to embed; by default uses the viewer
    %package renderer). viewer_url (string) overrides the HTML viewer ESM module
    %URL; default is https://unpkg.com/@casadi/casadi-
    %viz@MAJOR.MINOR/dist/index.js  for this CasADi version.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2k3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3722
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/visualizer.cpp#L511-L515
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(813, self, varargin{:});
    end
    function varargout = save(self,varargin)
    %SAVE Save the function to a file that load reads back.
    %
    %  SAVE(self, char fname, struct opts)
    %
    %
    %Writes a serialization of the function to ``fname`` (conventionally with the
    %extension .casadi). The file is portable across platforms and languages
    %(Python, MATLAB, C++); it is compatible across CasADi versions as far as the
    %serialization format allows.
    %
    %
    %
    %Parameters:
    %    fname: File name
    %    opts: Serializer options, e.g. "debug"
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f = Function('f', {x}, {x^2});
    %  >> f.save('f.casadi'); g = Function.load('f.casadi'); disp(g), disp(g(3))
    %  f:(i0)->(o0) SXFunction
    %  9
    %  >> delete('f.casadi');
    %  
    %
    %See also: load, serialize, FileSerializer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_240
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3781
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1466-L1469
    %
    %
      [varargout{1:nargout}] = casadiMEX(814, self, varargin{:});
    end
    function varargout = export_code(self,varargin)
    %EXPORT_CODE 
    %
    %  char = EXPORT_CODE(self, char lang, struct options)
    %  EXPORT_CODE(self, char lang, char fname, struct options)
    %
    %
    %.......
    %
    %::
    %
    %  EXPORT_CODE(self, char lang, struct options)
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
    %  EXPORT_CODE(self, char lang, char fname, struct options)
    %
    %
    %
    %Export the algorithm as source code in another language.
    %
    %Only "matlab" is supported, and only for SXFunction and MXFunction without
    %free variables; other classes or languages raise an error. The code is a
    %plain MATLAB function with the same name that evaluates the algorithm on
    %numeric arguments, without any CasADi dependency. The file overload writes
    %to ``fname``, the other returns the code as a string.
    %
    %
    %
    %Parameters:
    %    lang: "matlab"
    %    options: "indent_level" (integer)
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f = Function('f', {x}, {sin(x)});
    %  >> code = strsplit(f.export_code('matlab'), newline); disp(code{1})
    %  function [varargout] = f(varargin)
    %  >> try, f.export_code('python'); catch e, disp(contains(e.message, 'Only matlab')); end
    %  1
    %  
    %
    %See also: generate
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3645
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1459-L1463
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(815, self, varargin{:});
    end
    function varargout = stats(self,varargin)
    %STATS Get the statistics recorded by the last numerical evaluation.
    %
    %  struct = STATS(self, int mem)
    %
    %
    %The content depends on the class: solvers report e.g. "success",
    %"return_status", "iter_count"; with option "record_time" every
    %function reports "t_wall_total", "t_proc_total" and "n_call_total".
    %Raises an error when the function has not been evaluated numerically yet.
    %
    %
    %
    %Parameters:
    %    mem: Memory object (from checkout) whose statistics to return; 0 is the memory used by ordinary calls
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f = Function('f', {x}, {x^2}, struct('record_time', true));
    %  >> try, f.stats(); catch e, disp(contains(e.message, 'first evaluate it numerically')); end
    %  1
    %  >> r = f(2); disp(strjoin(sort(fieldnames(f.stats()))', ' '))
    %  n_call_total t_proc_total t_wall_total
    %  
    %
    %See also: checkout
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3870
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1080-L1090
    %
    %
      [varargout{1:nargout}] = casadiMEX(816, self, varargin{:});
    end
    function varargout = sx_in(self,varargin)
    %SX_IN 
    %
    %  {SX} = SX_IN(self)
    %  SX = SX_IN(self, int iind)
    %  SX = SX_IN(self, char iname)
    %
    %
    %.......
    %
    %::
    %
    %  SX_IN(self)
    %  SX_IN(self, char iname)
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
    %  SX_IN(self, int iind)
    %
    %
    %
    %Create fresh symbols with the names and sparsity patterns of the inputs.
    %
    %Convenient for calling the function symbolically or for building a wrapper:
    %f(f.mx_in()) is an MX expression of the outputs. Each call creates new
    %symbols; they are not the symbols the function was constructed from. All
    %inputs (no argument), one by index, or one by name.
    %
    %::
    %
    %  >> a = SX.sym('a'); B = SX.sym('B', Sparsity.diag(2));
    %  >> f = Function('f', {a, B}, {SX(0)}, {'a', 'B'}, {'r'});
    %  >> in = f.sx_in(); disp(in{1}), disp(in{2})
    %  a
    %  [[B_0, 00],
    %   [00, B_1]]
    %  >> f.mx_in(1), size(f.mx_in('a'))
    %  B
    %  1 1
    %  >> out = f.sx_out(); disp(out{1}), disp(f.mx_out(0))
    %  r
    %  r
    %  
    %
    %See also: sx_out, mx_out, sparsity_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1x4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3933
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1749-L1755
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(817, self, varargin{:});
    end
    function varargout = mx_in(self,varargin)
    %MX_IN 
    %
    %  {MX} = MX_IN(self)
    %  MX = MX_IN(self, int ind)
    %  MX = MX_IN(self, char iname)
    %
    %
    %.......
    %
    %::
    %
    %  MX_IN(self)
    %  MX_IN(self, char iname)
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
    %  MX_IN(self, int ind)
    %
    %
    %
    %Create fresh symbols with the names and sparsity patterns of the inputs.
    %
    %Convenient for calling the function symbolically or for building a wrapper:
    %f(f.mx_in()) is an MX expression of the outputs. Each call creates new
    %symbols; they are not the symbols the function was constructed from. All
    %inputs (no argument), one by index, or one by name.
    %
    %::
    %
    %  >> a = SX.sym('a'); B = SX.sym('B', Sparsity.diag(2));
    %  >> f = Function('f', {a, B}, {SX(0)}, {'a', 'B'}, {'r'});
    %  >> in = f.sx_in(); disp(in{1}), disp(in{2})
    %  a
    %  [[B_0, 00],
    %   [00, B_1]]
    %  >> f.mx_in(1), size(f.mx_in('a'))
    %  B
    %  1 1
    %  >> out = f.sx_out(); disp(out{1}), disp(f.mx_out(0))
    %  r
    %  r
    %  
    %
    %See also: sx_out, mx_out, sparsity_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1x4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3938
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1781-L1783
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(818, self, varargin{:});
    end
    function varargout = sx_out(self,varargin)
    %SX_OUT 
    %
    %  {SX} = SX_OUT(self)
    %  SX = SX_OUT(self, int oind)
    %  SX = SX_OUT(self, char oname)
    %
    %
    %.......
    %
    %::
    %
    %  SX_OUT(self)
    %  SX_OUT(self, char oname)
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
    %  SX_OUT(self, int oind)
    %
    %
    %
    %Create fresh symbols with the names and sparsity patterns of the outputs.
    %
    %Useful as adjoint seeds or placeholders; see sx_in.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1x5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3961
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1757-L1763
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(819, self, varargin{:});
    end
    function varargout = mx_out(self,varargin)
    %MX_OUT 
    %
    %  {MX} = MX_OUT(self)
    %  MX = MX_OUT(self, int ind)
    %  MX = MX_OUT(self, char oname)
    %
    %
    %.......
    %
    %::
    %
    %  MX_OUT(self)
    %  MX_OUT(self, char oname)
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
    %  MX_OUT(self, int ind)
    %
    %
    %
    %Create fresh symbols with the names and sparsity patterns of the outputs.
    %
    %Useful as adjoint seeds or placeholders; see sx_in.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1x5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3966
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1785-L1787
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(820, self, varargin{:});
    end
    function varargout = nz_from_in(self,varargin)
    %NZ_FROM_IN Convert between a list of input/output matrices and one flat list of.
    %
    %  [double] = NZ_FROM_IN(self, {DM} arg)
    %
    %
    %nonzeros
    %
    %nz_from_in flattens a list of n_in() DM arguments (shape rules as in call)
    %into the concatenated nonzeros, in input order and column-major within each
    %input; nz_to_in does the reverse, the list must have exactly nnz_in()
    %entries. nz_from_out and nz_to_out do the same for the outputs with
    %nnz_out(). This is the memory layout that generated C code and
    %FunctionBuffer use.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x'), SX.sym('D', Sparsity.diag(2))}, {SX(0)});
    %  >> f.nz_from_in({1, DM([2, 0; 0, 3])})
    %  1 2 3
    %  >> arg = f.nz_to_in([1, 2, 3]); disp(arg{1}), disp(arg{2})
    %  1
    %  [[2, 00],
    %   [00, 3]]
    %  >> try, f.nz_to_in([1, 2]); catch e, disp(contains(e.message, 'Expecting 3, got 2')); end
    %  1
    %  
    %
    %See also: convert_in, generate_in, FunctionBuffer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1x6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4043
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1797-L1799
    %
    %
      [varargout{1:nargout}] = casadiMEX(821, self, varargin{:});
    end
    function varargout = nz_from_out(self,varargin)
    %NZ_FROM_OUT Convert between a list of input/output matrices and one flat list of.
    %
    %  [double] = NZ_FROM_OUT(self, {DM} arg)
    %
    %
    %nonzeros
    %
    %nz_from_in flattens a list of n_in() DM arguments (shape rules as in call)
    %into the concatenated nonzeros, in input order and column-major within each
    %input; nz_to_in does the reverse, the list must have exactly nnz_in()
    %entries. nz_from_out and nz_to_out do the same for the outputs with
    %nnz_out(). This is the memory layout that generated C code and
    %FunctionBuffer use.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x'), SX.sym('D', Sparsity.diag(2))}, {SX(0)});
    %  >> f.nz_from_in({1, DM([2, 0; 0, 3])})
    %  1 2 3
    %  >> arg = f.nz_to_in([1, 2, 3]); disp(arg{1}), disp(arg{2})
    %  1
    %  [[2, 00],
    %   [00, 3]]
    %  >> try, f.nz_to_in([1, 2]); catch e, disp(contains(e.message, 'Expecting 3, got 2')); end
    %  1
    %  
    %
    %See also: convert_in, generate_in, FunctionBuffer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1x6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4044
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1801-L1803
    %
    %
      [varargout{1:nargout}] = casadiMEX(822, self, varargin{:});
    end
    function varargout = nz_to_in(self,varargin)
    %NZ_TO_IN Convert between a list of input/output matrices and one flat list of.
    %
    %  {DM} = NZ_TO_IN(self, [double] arg)
    %
    %
    %nonzeros
    %
    %nz_from_in flattens a list of n_in() DM arguments (shape rules as in call)
    %into the concatenated nonzeros, in input order and column-major within each
    %input; nz_to_in does the reverse, the list must have exactly nnz_in()
    %entries. nz_from_out and nz_to_out do the same for the outputs with
    %nnz_out(). This is the memory layout that generated C code and
    %FunctionBuffer use.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x'), SX.sym('D', Sparsity.diag(2))}, {SX(0)});
    %  >> f.nz_from_in({1, DM([2, 0; 0, 3])})
    %  1 2 3
    %  >> arg = f.nz_to_in([1, 2, 3]); disp(arg{1}), disp(arg{2})
    %  1
    %  [[2, 00],
    %   [00, 3]]
    %  >> try, f.nz_to_in([1, 2]); catch e, disp(contains(e.message, 'Expecting 3, got 2')); end
    %  1
    %  
    %
    %See also: convert_in, generate_in, FunctionBuffer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1x6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4045
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1805-L1807
    %
    %
      [varargout{1:nargout}] = casadiMEX(823, self, varargin{:});
    end
    function varargout = nz_to_out(self,varargin)
    %NZ_TO_OUT Convert between a list of input/output matrices and one flat list of.
    %
    %  {DM} = NZ_TO_OUT(self, [double] arg)
    %
    %
    %nonzeros
    %
    %nz_from_in flattens a list of n_in() DM arguments (shape rules as in call)
    %into the concatenated nonzeros, in input order and column-major within each
    %input; nz_to_in does the reverse, the list must have exactly nnz_in()
    %entries. nz_from_out and nz_to_out do the same for the outputs with
    %nnz_out(). This is the memory layout that generated C code and
    %FunctionBuffer use.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x'), SX.sym('D', Sparsity.diag(2))}, {SX(0)});
    %  >> f.nz_from_in({1, DM([2, 0; 0, 3])})
    %  1 2 3
    %  >> arg = f.nz_to_in([1, 2, 3]); disp(arg{1}), disp(arg{2})
    %  1
    %  [[2, 00],
    %   [00, 3]]
    %  >> try, f.nz_to_in([1, 2]); catch e, disp(contains(e.message, 'Expecting 3, got 2')); end
    %  1
    %  
    %
    %See also: convert_in, generate_in, FunctionBuffer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1x6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4046
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1809-L1811
    %
    %
      [varargout{1:nargout}] = casadiMEX(824, self, varargin{:});
    end
    function varargout = convert_in(self,varargin)
    %CONVERT_IN 
    %
    %  {DM} = CONVERT_IN(self, struct:DM arg)
    %  struct:DM = CONVERT_IN(self, {DM} arg)
    %  struct:SX = CONVERT_IN(self, {SX} arg)
    %  {SX} = CONVERT_IN(self, struct:SX arg)
    %  {MX} = CONVERT_IN(self, struct:MX arg)
    %  struct:MX = CONVERT_IN(self, {MX} arg)
    %
    %
    %.......
    %
    %::
    %
    %  CONVERT_IN(self, struct:DM arg)
    %  CONVERT_IN(self, {SX} arg)
    %  CONVERT_IN(self, struct:SX arg)
    %  CONVERT_IN(self, struct:MX arg)
    %  CONVERT_IN(self, {MX} arg)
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
    %  CONVERT_IN(self, {DM} arg)
    %
    %
    %
    %Convert between a list and a dict of inputs or outputs.
    %
    %convert_in turns a list of n_in() values into a dict keyed by input name,
    %and a dict into a list where absent inputs get default_in. convert_out does
    %the same for outputs; absent outputs become nan. An unknown key or a list of
    %the wrong length raises an error. Values are passed through unchanged (no
    %shape or sparsity check), for any of DM, SX and MX. Useful to prepare
    %arguments for call or generate_in.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x'), SX.sym('y')}, {SX(0), SX(1)}, {'x', 'y'}, {'a', 'b'});
    %  >> s = f.convert_in({1, 2}); disp(s.x), disp(s.y)
    %  1
    %  2
    %  >> c = f.convert_in(struct('y', 2)); disp(c{1}), disp(c{2})
    %  0
    %  2
    %  >> c = f.convert_out(struct('b', 5)); disp(c{1}), disp(c{2})
    %  nan
    %  5
    %  >> try, f.convert_in(struct('z', 1)); catch e, msg = e.message; end
    %  >> contains(msg, 'could not find entry "z"')
    %  1
    %  
    %
    %See also: call, default_in, nz_from_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1x7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4118
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1813-L1815
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(825, self, varargin{:});
    end
    function varargout = convert_out(self,varargin)
    %CONVERT_OUT 
    %
    %  {DM} = CONVERT_OUT(self, struct:DM arg)
    %  struct:DM = CONVERT_OUT(self, {DM} arg)
    %  struct:SX = CONVERT_OUT(self, {SX} arg)
    %  {SX} = CONVERT_OUT(self, struct:SX arg)
    %  {MX} = CONVERT_OUT(self, struct:MX arg)
    %  struct:MX = CONVERT_OUT(self, {MX} arg)
    %
    %
    %.......
    %
    %::
    %
    %  CONVERT_OUT(self, struct:DM arg)
    %  CONVERT_OUT(self, {SX} arg)
    %  CONVERT_OUT(self, struct:SX arg)
    %  CONVERT_OUT(self, struct:MX arg)
    %  CONVERT_OUT(self, {MX} arg)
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
    %  CONVERT_OUT(self, {DM} arg)
    %
    %
    %
    %Convert between a list and a dict of inputs or outputs.
    %
    %convert_in turns a list of n_in() values into a dict keyed by input name,
    %and a dict into a list where absent inputs get default_in. convert_out does
    %the same for outputs; absent outputs become nan. An unknown key or a list of
    %the wrong length raises an error. Values are passed through unchanged (no
    %shape or sparsity check), for any of DM, SX and MX. Useful to prepare
    %arguments for call or generate_in.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x'), SX.sym('y')}, {SX(0), SX(1)}, {'x', 'y'}, {'a', 'b'});
    %  >> s = f.convert_in({1, 2}); disp(s.x), disp(s.y)
    %  1
    %  2
    %  >> c = f.convert_in(struct('y', 2)); disp(c{1}), disp(c{2})
    %  0
    %  2
    %  >> c = f.convert_out(struct('b', 5)); disp(c{1}), disp(c{2})
    %  nan
    %  5
    %  >> try, f.convert_in(struct('z', 1)); catch e, msg = e.message; end
    %  >> contains(msg, 'could not find entry "z"')
    %  1
    %  
    %
    %See also: call, default_in, nz_from_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1x7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4120
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1821-L1823
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(826, self, varargin{:});
    end
    function varargout = has_free(self,varargin)
    %HAS_FREE Check whether the outputs contain symbols that are not inputs.
    %
    %  bool = HAS_FREE(self)
    %
    %
    %Only possible for SXFunction and MXFunction constructed with "allow_free".
    %Such a function can be called symbolically but not numerically, expanded,
    %code-generated or differentiated into a numerically usable form.
    %
    %::
    %
    %  >> x = SX.sym('x'); p = SX.sym('p');
    %  >> f = Function('f', {x}, {x*p}, struct('allow_free', true));
    %  >> disp(f.has_free()), disp(f.get_free()), fr = f.free_sx(); disp(fr{1})
    %  1
    %  p
    %  p
    %  >> try, f(1); catch e, disp(contains(e.message, 'variables [p] are free')); end
    %  1
    %  >> f(SX.sym('q'))
    %  (q*p)
    %  >> Function('g', {x}, {x}).has_free()
    %  0
    %  
    %
    %See also: get_free, free_sx, free_mx
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1x8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4195
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1894-L1896
    %
    %
      [varargout{1:nargout}] = casadiMEX(827, self, varargin{:});
    end
    function varargout = get_free(self,varargin)
    %GET_FREE Get the names of the free variables; empty when there are none.
    %
    %  {char} = GET_FREE(self)
    %
    %
    %
    %
    %See also: has_free, free_sx, free_mx
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1x9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4202
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1382-L1384
    %
    %
      [varargout{1:nargout}] = casadiMEX(828, self, varargin{:});
    end
    function varargout = free_sx(self,varargin)
    %FREE_SX Get the free variables of an SXFunction as SX symbols; other classes raise.
    %
    %  {SX} = FREE_SX(self)
    %
    %
    %
    %
    %See also: has_free, free_mx
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xa
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4209
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1870-L1876
    %
    %
      [varargout{1:nargout}] = casadiMEX(829, self, varargin{:});
    end
    function varargout = free_mx(self,varargin)
    %FREE_MX Get the free variables of an MXFunction as MX symbols; other classes raise.
    %
    %  {MX} = FREE_MX(self)
    %
    %
    %::
    %
    %  >> x = MX.sym('x'); p = MX.sym('p');
    %  >> f = Function('f', {x}, {x*p}, struct('allow_free', true));
    %  >> fr = f.free_mx(); disp(fr{1})
    %  p
    %  
    %
    %See also: has_free, free_sx
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4244
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1878-L1884
    %
    %
      [varargout{1:nargout}] = casadiMEX(830, self, varargin{:});
    end
    function varargout = generate_lifted(self,varargin)
    %GENERATE_LIFTED Extract the functions needed for the Lifted Newton method (MXFunction only)
    %
    %  [Function OUTPUT, Function OUTPUT] = GENERATE_LIFTED(self)
    %
    %
    %Returns two functions: one defining the lifted variables and one for their
    %initialization. Raises for other classes.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4252
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1898-L1904
    %
    %
      [varargout{1:nargout}] = casadiMEX(831, self, varargin{:});
    end
    function varargout = n_nodes(self,varargin)
    %N_NODES Get the number of nodes in the expression graph (SXFunction and MXFunction)
    %
    %  int = N_NODES(self)
    %
    %
    %Counts the unique nodes of the output expressions, inputs included; a cheap
    %measure of graph size for comparing transformations. Other classes raise.
    %
    %::
    %
    %  >> x = MX.sym('x');
    %  >> Function('f', {x}, {sin(x) + sin(x)}).n_nodes()
    %  4
    %  
    %
    %See also: n_instructions
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xd
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4287
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1962-L1968
    %
    %
      [varargout{1:nargout}] = casadiMEX(832, self, varargin{:});
    end
    function varargout = n_instructions(self,varargin)
    %N_INSTRUCTIONS Get the number of instructions of the algorithm (SXFunction and MXFunction)
    %
    %  int = N_INSTRUCTIONS(self)
    %
    %
    %The algorithm is the sequence of operations evaluated for a call, including
    %the input and output instructions; instruction_id, instruction_input,
    %instruction_output, instruction_constant and instruction_MX inspect them by
    %index. Other classes raise.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> f = Function('f', {x, y}, {x*y + 1});
    %  >> f.n_instructions()
    %  6
    %  >> arrayfun(@(k) f.instruction_id(k), 0:5)
    %  45 45 3 44 1 46
    %  >> f.instruction_input(2), f.instruction_output(2)
    %  0 1
    %  0
    %  >> f.instruction_id(3) == OP_CONST, f.instruction_constant(3)
    %  1
    %  1
    %  
    %
    %See also: instruction_id, instructions_sx, n_nodes
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xe
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4356
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1906-L1912
    %
    %
      [varargout{1:nargout}] = casadiMEX(833, self, varargin{:});
    end
    function varargout = instruction_id(self,varargin)
    %INSTRUCTION_ID Get the operation code of instruction ``k`` (SXFunction and MXFunction)
    %
    %  int = INSTRUCTION_ID(self, int k)
    %
    %
    %The codes are the OP_* constants (OP_INPUT, OP_OUTPUT, OP_CONST, OP_ADD,
    %OP_MUL, OP_SIN, ...; OP_CALL for a call node in an MXFunction).
    %
    %
    %
    %See also: n_instructions, instruction_input, instruction_output
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4366
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1930-L1936
    %
    %
      [varargout{1:nargout}] = casadiMEX(834, self, varargin{:});
    end
    function varargout = instruction_input(self,varargin)
    %INSTRUCTION_INPUT Get the work-vector locations read by instruction ``k``.
    %
    %  [int] = INSTRUCTION_INPUT(self, int k)
    %
    %
    %For an input instruction (OP_INPUT) the pair is [input index, nonzero
    %index]. (SXFunction and MXFunction)
    %
    %
    %
    %See also: instruction_output, n_instructions
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4376
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1938-L1944
    %
    %
      [varargout{1:nargout}] = casadiMEX(835, self, varargin{:});
    end
    function varargout = instruction_constant(self,varargin)
    %INSTRUCTION_CONSTANT Get the value of a constant instruction (OP_CONST) of an SXFunction.
    %
    %  double = INSTRUCTION_CONSTANT(self, int k)
    %
    %
    %Only meaningful for constant instructions; MXFunction raises.
    %
    %
    %
    %See also: instruction_id, n_instructions
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4385
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1946-L1952
    %
    %
      [varargout{1:nargout}] = casadiMEX(836, self, varargin{:});
    end
    function varargout = instruction_output(self,varargin)
    %INSTRUCTION_OUTPUT Get the work-vector locations written by instruction ``k``.
    %
    %  [int] = INSTRUCTION_OUTPUT(self, int k)
    %
    %
    %For an output instruction (OP_OUTPUT) the pair is [output index, nonzero
    %index]. (SXFunction and MXFunction)
    %
    %
    %
    %See also: instruction_input, n_instructions
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xi
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4395
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1954-L1960
    %
    %
      [varargout{1:nargout}] = casadiMEX(837, self, varargin{:});
    end
    function varargout = instruction_MX(self,varargin)
    %INSTRUCTION_MX Get the MX expression computed by instruction ``k`` of an MXFunction.
    %
    %  MX = INSTRUCTION_MX(self, int k)
    %
    %
    %SXFunction raises; use instructions_sx instead.
    %
    %::
    %
    %  >> x = MX.sym('x');
    %  >> f = Function('f', {x}, {2*sin(x)});
    %  >> for k = 0:f.n_instructions()-1, disp(f.instruction_MX(k)); end
    %  input[0][0]
    %  sin(x)
    %  (2.*sin(x))
    %  output[0][0]
    %  
    %
    %See also: n_instructions, instructions_sx
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4438
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1914-L1920
    %
    %
      [varargout{1:nargout}] = casadiMEX(838, self, varargin{:});
    end
    function varargout = instructions_sx(self,varargin)
    %INSTRUCTIONS_SX Get the SX expression of every instruction of an SXFunction, as one vector.
    %
    %  SX = INSTRUCTIONS_SX(self)
    %
    %
    %Entry k is the expression computed by instruction k; input and output
    %instructions have no expression and are nan. MXFunction raises.
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f = Function('f', {x}, {2*sin(x)});
    %  >> f.instructions_sx()
    %  @1=nan, @2=sin(x), [@1, @2, (2.*@2), @1]
    %  
    %
    %See also: n_instructions, instruction_MX
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4475
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1922-L1928
    %
    %
      [varargout{1:nargout}] = casadiMEX(839, self, varargin{:});
    end
    function varargout = has_spfwd(self,varargin)
    %HAS_SPFWD Check whether the class supports forward (has_spfwd) or reverse (has_sprev)
    %
    %  bool = HAS_SPFWD(self)
    %
    %
    %sparsity propagation
    %
    %Both are true for SXFunction and MXFunction; classes without it fall back to
    %dense Jacobian sparsity patterns.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x')}, {SX(0)});
    %  >> fprintf('%d %d\\n', f.has_spfwd(), f.has_sprev())
    %  1 1
    %  
    %
    %See also: jac_sparsity
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xl
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4512
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1886-L1888
    %
    %
      [varargout{1:nargout}] = casadiMEX(840, self, varargin{:});
    end
    function varargout = has_sprev(self,varargin)
    %HAS_SPREV Check whether the class supports forward (has_spfwd) or reverse (has_sprev)
    %
    %  bool = HAS_SPREV(self)
    %
    %
    %sparsity propagation
    %
    %Both are true for SXFunction and MXFunction; classes without it fall back to
    %dense Jacobian sparsity patterns.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x')}, {SX(0)});
    %  >> fprintf('%d %d\\n', f.has_spfwd(), f.has_sprev())
    %  1 1
    %  
    %
    %See also: jac_sparsity
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xl
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4513
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1890-L1892
    %
    %
      [varargout{1:nargout}] = casadiMEX(841, self, varargin{:});
    end
    function varargout = sz_arg(self,varargin)
    %SZ_ARG Get the length of the input pointer array needed to evaluate (at least n_in)
    %
    %  size_t = SZ_ARG(self)
    %
    %
    %sz_arg, sz_res, sz_iw and sz_w are the sizes of the arg, res, iw and w
    %arrays of the low-level evaluation interface used by generated code and
    %FunctionBuffer.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x'), SX.sym('y')}, {SX(0)});
    %  >> fprintf('%d %d %d %d\\n', f.sz_arg(), f.sz_res(), f.sz_iw(), f.sz_w())
    %  2 1 0 1
    %  
    %
    %See also: sz_res, sz_iw, sz_w, FunctionBuffer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xm
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4548
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1235-L1235
    %
    %
      [varargout{1:nargout}] = casadiMEX(842, self, varargin{:});
    end
    function varargout = sz_res(self,varargin)
    %SZ_RES Get the length of the output pointer array needed to evaluate (at least.
    %
    %  size_t = SZ_RES(self)
    %
    %
    %n_out)
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xn
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4555
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1237-L1237
    %
    %
      [varargout{1:nargout}] = casadiMEX(843, self, varargin{:});
    end
    function varargout = sz_iw(self,varargin)
    %SZ_IW Get the length of the integer work vector needed to evaluate.
    %
    %  size_t = SZ_IW(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xo
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4560
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1239-L1239
    %
    %
      [varargout{1:nargout}] = casadiMEX(844, self, varargin{:});
    end
    function varargout = sz_w(self,varargin)
    %SZ_W Get the length of the real work vector needed to evaluate.
    %
    %  size_t = SZ_W(self)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xp
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4565
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1241-L1241
    %
    %
      [varargout{1:nargout}] = casadiMEX(845, self, varargin{:});
    end
    function varargout = name(self,varargin)
    %NAME Get the name given at construction ("null" for a null object)
    %
    %  char = NAME(self)
    %
    %
    %::
    %
    %  >> Function('f', {SX.sym('x')}, {SX(0)}).name()
    %  f
    %  
    %
    %See also: check_name
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4631
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1504-L1511
    %
    %
      [varargout{1:nargout}] = casadiMEX(846, self, varargin{:});
    end
    function varargout = is_a(self,varargin)
    %IS_A Check whether the function is of a given class.
    %
    %  bool = IS_A(self, char type, bool recursive)
    %
    %
    %``type`` is a class name as printed after the signature: "SXFunction",
    %"MXFunction", "Map", "Switch", "External", "Nlpsol", "Conic",
    %"Integrator", "Rootfinder" and the plugin names (e.g. "Ipopt"). With
    %``recursive`` true (default) base classes match as well ("Nlpsol" for an
    %Ipopt solver, "Map" for a ThreadMap, "FunctionInternal" for everything).
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x')}, {SX(0)});
    %  >> fprintf('%d %d %s\\n', f.is_a('SXFunction'), f.is_a('MXFunction'), f.class_name())
    %  1 0 SXFunction
    %  >> F = f.map(2, 'thread'); fprintf('%d %d\\n', F.is_a('Map'), F.is_a('Map', false))
    %  1 0
    %  
    %
    %See also: class_name
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xw
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4675
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1861-L1863
    %
    %
      [varargout{1:nargout}] = casadiMEX(847, self, varargin{:});
    end
    function varargout = assert_size_in(self,varargin)
    %ASSERT_SIZE_IN Raise an error unless input ``i`` is ``nrow-by-ncol.``
    %
    %  ASSERT_SIZE_IN(self, int i, int nrow, int ncol)
    %
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x', 2)}, {SX(1, 3)});
    %  >> f.assert_size_in(0, 2, 1)
    %  >> try, f.assert_size_out(0, 2, 1); catch e, msg = e.message; end
    %  >> contains(msg, 'Expected 2-by-1 but got 1-by-3')
    %  1
    %  
    %
    %See also: assert_size_out, size_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mk
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4874
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1982-L1988
    %
    %
      [varargout{1:nargout}] = casadiMEX(852, self, varargin{:});
    end
    function varargout = assert_size_out(self,varargin)
    %ASSERT_SIZE_OUT Raise an error unless output ``i`` is ``nrow-by-ncol.``
    %
    %  ASSERT_SIZE_OUT(self, int i, int nrow, int ncol)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4877
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1990-L1995
    %
    %
      [varargout{1:nargout}] = casadiMEX(853, self, varargin{:});
    end
    function varargout = assert_sparsity_out(self,varargin)
    %ASSERT_SPARSITY_OUT Raise an error unless output ``i`` has the sparsity ``sp`` repeated ``n``.
    %
    %  ASSERT_SPARSITY_OUT(self, int i, Sparsity sp, int n, bool allow_all_zero_sparse)
    %
    %
    %times horizontally
    %
    %With ``allow_all_zero_sparse``, an output without nonzeros of the right
    %shape passes. Used to check derivative functions.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ml
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4887
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1997-L2006
    %
    %
      [varargout{1:nargout}] = casadiMEX(854, self, varargin{:});
    end
    function varargout = checkout(self,varargin)
    %CHECKOUT Reserve a memory object for evaluation and return its index.
    %
    %  int = CHECKOUT(self)
    %
    %
    %Each memory object holds the state of one evaluation context (solver
    %workspace, statistics); ordinary calls use index 0. Reserving separate
    %objects allows concurrent evaluation from several threads with the low-level
    %interface and separate stats. Release it with release when done.
    %
    %::
    %
    %  >> f = Function('f', {SX.sym('x')}, {SX(0)});
    %  >> m = f.checkout(); disp(m)
    %  1
    %  >> f.release(m)
    %  
    %
    %See also: release, stats, FunctionBuffer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mm
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4928
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1970-L1972
    %
    %
      [varargout{1:nargout}] = casadiMEX(855, self, varargin{:});
    end
    function varargout = release(self,varargin)
    %RELEASE Give back a memory object obtained with checkout.
    %
    %  RELEASE(self, int mem)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4931
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1974-L1976
    %
    %
      [varargout{1:nargout}] = casadiMEX(856, self, varargin{:});
    end
    function varargout = cache(self,varargin)
    %CACHE Get the derivative and map functions currently cached for this function.
    %
    %  struct = CACHE(self)
    %
    %
    %jacobian, forward, reverse, wrap and serial map store their result in a
    %cache keyed by name (jac_f, fwd1_f, adj1_f, wrap_f, map3_f, ...). The cache
    %holds weak references: an entry stays only while some other reference keeps
    %the function alive. Option "cache" prepopulates it, e.g. with a hand-
    %written Jacobian.
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f = Function('f', {x}, {sin(x)});
    %  >> isempty(fieldnames(f.cache()))
    %  1
    %  >> J = f.jacobian(); disp(strjoin(fieldnames(f.cache()), ' '))
    %  jac_f
    %  
    %
    %See also: jacobian, forward, reverse
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_26i
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4987
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L2032-L2039
    %
    %
      [varargout{1:nargout}] = casadiMEX(857, self, varargin{:});
    end
    function varargout = get_function(self,varargin)
    %GET_FUNCTION Get a directly owned function by name; unknown names raise an error.
    %
    %  {char} = GET_FUNCTION(self)
    %  Function = GET_FUNCTION(self, char name)
    %
    %
    %
    %
    %See also: has_function, find_function
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1y4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L5059
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L2050-L2056
    %
    %
    %.......
    %
    %::
    %
    %  GET_FUNCTION(self)
    %
    %
    %
    %Get the names of the functions this function directly owns.
    %
    %For an SXFunction or MXFunction: the functions called in its graph (an
    %MXFunction called with MX arguments is inlined and does not appear; SX
    %functions, solvers and calls made with never_inline do); for a map: the
    %mapped function; for a solver: its helper functions (e.g. nlp_f, nlp_jac_g
    %for nlpsol, which can also be code-generated with generate_dependencies).
    %Empty for leaf classes. Note that has_function only answers true for solver
    %objects; for SX and MX functions it is false even for names in this list.
    %
    %::
    %
    %  >> x = MX.sym('x');
    %  >> f = Function('f', {x}, {sin(x)}).expand();
    %  >> g = Function('g', {x}, {f(x) + 1});
    %  >> g.get_function(), g.has_function('f')
    %  f
    %  1
    %  >> g.get_function('f')
    %  f:(i0)->(o0) SXFunction
    %  >> try, g.get_function('h'); catch e, disp(contains(e.message, 'No such function')); end
    %  1
    %  
    %
    %See also: has_function, find_functions, oracle
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1y3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L5052
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L2041-L2048
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  GET_FUNCTION(self, char name)
    %
    %
    %
    %Get a directly owned function by name; unknown names raise an error.
    %
    %
    %
    %See also: has_function, find_function
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1y4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L5059
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L2050-L2056
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(858, self, varargin{:});
    end
    function varargout = has_function(self,varargin)
    %HAS_FUNCTION Check if a particular dependency exists.
    %
    %  bool = HAS_FUNCTION(self, char fname)
    %
    %
    %True if ``fname`` is among the names returned by get_function().
    %
    %
    %
    %See also: get_function
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1y5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L5068
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L2058-L2065
    %
    %
      [varargout{1:nargout}] = casadiMEX(859, self, varargin{:});
    end
    function varargout = find_functions(self,varargin)
    %FIND_FUNCTIONS Get all functions embedded in this function, recursively.
    %
    %  {Function} = FIND_FUNCTIONS(self, int max_depth)
    %
    %
    %Walks the owned functions (get_function) and their owned functions in turn,
    %returning each distinct Function once, in depth-first discovery order.
    %
    %
    %
    %Parameters:
    %    max_depth: Maximum nesting depth to descend; 0 returns only the directly owned functions, a negative number means no limit
    %
    %
    %
    %Returns:
    %    Unique list of embedded functions
    %
    %::
    %
    %  >> x = MX.sym('x');
    %  >> inner = Function('inner', {x}, {sin(x)}).expand();
    %  >> middle = Function('middle', {x}, {inner(x) + 1});
    %  >> res = middle.call({x}, false, true); outer = Function('outer', {x}, {res{1}*2});
    %  >> fs = outer.find_functions(); cellfun(@(g) disp(g.name()), fs)
    %  middle
    %  inner
    %  >> fs = outer.find_functions(0); disp(fs{1}.name())
    %  middle
    %  >> outer.find_function('inner')
    %  inner:(i0)->(o0) SXFunction
    %  >> Function('o2', {x}, {middle(x)*2}).get_function()
    %  inner
    %  
    %
    %See also: find_function, get_function
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1y6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L5138
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L2067-L2082
    %
    %
      [varargout{1:nargout}] = casadiMEX(860, self, varargin{:});
    end
    function varargout = find_function(self,varargin)
    %FIND_FUNCTION Get an embedded function by name, searching recursively.
    %
    %  Function = FIND_FUNCTION(self, char name, int max_depth)
    %
    %
    %
    %
    %Parameters:
    %    name: Name of the function; raises "'name' not found" when absent
    %    max_depth: Maximum nesting depth, negative for no limit
    %
    %
    %
    %See also: find_functions
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1y7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L5148
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L2084-L2101
    %
    %
      [varargout{1:nargout}] = casadiMEX(861, self, varargin{:});
    end
    function varargout = info(self,varargin)
    %INFO Get class-specific information as a dict.
    %
    %  struct = INFO(self)
    %
    %
    %Empty for most classes; e.g. a Switch (conditional, if_else) reports its
    %branch functions.
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> isempty(fieldnames(Function('f', {x}, {x}).info()))
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2mn
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L5180
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L2138-L2140
    %
    %
      [varargout{1:nargout}] = casadiMEX(862, self, varargin{:});
    end

     function s = saveobj(obj)
        try
            s.serialization = obj.serialize();
        catch exception
            warning(['Serializing of CasADi Function failed:' getReport(exception) ]);
            s = struct;
        end
     end
  
    function varargout = subsref(self,s)
      if numel(s)==1 && strcmp(s.type,'()')
        [varargout{1:nargout}]= paren(self, s.subs{:});
      else
        [varargout{1:nargout}] = builtin('subsref',self,s);
      end
   end
   function varargout = paren(self, varargin)
      if nargin==1 || (nargin>=2 && ischar(varargin{1}))
        % Named inputs: return struct
        assert(nargout<2, 'Syntax error');
        assert(mod(nargin,2)==1, 'Syntax error');
        arg = struct;
        for i=1:2:nargin-1
          assert(ischar(varargin{i}), 'Syntax error');
          arg.(varargin{i}) = varargin{i+1};
        end
        res = self.call(arg);
        varargout{1} = res;
      else
        % Ordered inputs: return variable number of outputs
        res = self.call(varargin);
        assert(nargout<=numel(res), 'Too many outputs');
        for i=1:max(min(1,numel(res)),nargout)
          varargout{i} = res{i};
        end
      end
    end
      function self = Function(varargin)
    %FUNCTION 
    %
    %  new_obj = FUNCTION()
    %  new_obj = FUNCTION(char name, {SX} ex_in, {SX} ex_out, struct opts)
    %  new_obj = FUNCTION(char name, {MX} ex_in, {MX} ex_out, struct opts)
    %  new_obj = FUNCTION(char name, struct:SX dict, {char} name_in, {char} name_out, struct opts)
    %  new_obj = FUNCTION(char name, struct:MX dict, {char} name_in, {char} name_out, struct opts)
    %  new_obj = FUNCTION(char name, {SX} ex_in, {SX} ex_out, {char} name_in, {char} name_out, struct opts)
    %  new_obj = FUNCTION(char name, {MX} ex_in, {MX} ex_out, {char} name_in, {char} name_out, struct opts)
    %
    %
    %.......
    %
    %::
    %
    %  FUNCTION()
    %
    %
    %
    %Default constructor, creates a null object.
    %
    %A null Function has name "null", is_null() is true, and any other member
    %function raises an error. Use it only as a placeholder to be assigned later.
    %
    %::
    %
    %  >> f = Function(); disp(f.is_null()), disp(f.name())
    %  1
    %  null
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1uy
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L184
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L58-L59
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  FUNCTION(char name, {SX} ex_in, {SX} ex_out, struct opts)
    %
    %
    %
    %Construct a function from SX input and output expressions.
    %
    %The result is an SXFunction: a flat list of scalar instructions that is
    %cheap to evaluate but has no notion of matrix structure (see expand for the
    %difference with an MXFunction).
    %
    %Every symbolic primitive that appears in ``ex_out`` must be present in
    %``ex_in``, otherwise construction fails with "Initialization failed since
    %variables [...] are free" (the symbol was forgotten in the input list).
    %Pass option "allow_free": true to construct anyway; such a function can
    %only be called symbolically. Each input must be a purely symbolic matrix
    %(symbols or a concatenation of symbols); an output may be any expression,
    %including constants and empty matrices. The sparsity patterns of the
    %expressions become sparsity_in and sparsity_out.
    %
    %
    %
    %Parameters:
    %    name: Display name, used in error messages and generated code. Must start with a letter and contain only letters, digits and non-consecutive underscores (see check_name); otherwise an error is raised.
    %    ex_in: List of input expressions, each a symbolic SX
    %    ex_out: List of output expressions
    %    name_in: Names of the inputs; defaults to i0, i1,...; duplicates raise an error unless option "allow_duplicate_io_names" is set
    %    name_out: Names of the outputs; defaults to o0, o1,...
    %    opts: Options, see the table below. The common ones are "cse" (eliminate common subexpressions), "live_variables", "is_diff_in"/"is_diff_out", "default_in", "allow_free", "jit"
    %
    %The dict overload takes a single map from name to expression; ``name_in``
    %and ``name_out`` select which keys are inputs and outputs, in that order. A
    %key that is in neither list raises "Unknown dictionary entry". A missing
    %key gives an empty (0-by-0) input or output.
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y', 2);
    %  >> f = Function('f', {x, y}, {x*y, sin(x)}); disp(f)
    %  f:(i0,i1[2])->(o0[2],o1) SXFunction
    %  >> f = Function('f', {x, y}, {x*y, sin(x)}, {'x', 'y'}, {'r', 's'});
    %  >> f.name_in(), f.name_out()
    %  x
    %  y
    %  r
    %  s
    %  >> g = Function('g', struct('x', x, 'y', y, 'r', x*y), {'x', 'y'}, {'r'}); disp(g)
    %  g:(x,y[2])->(r[2]) SXFunction
    %  >> p = SX.sym('p');
    %  >> try, Function('h', {x}, {x*p}); catch e, disp(contains(e.message, '[p] are free')); end
    %  1
    %  >> h = Function('h', {x}, {x*p}, struct('allow_free', true)); disp(h.get_free())
    %  p
    %  >> try, Function('my func', {x}, {x}); catch e, disp(contains(e.message, 'not valid')); end
    %  1
    %  
    %
    %See also: expand, check_name, has_free
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1v0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L316
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L96-L100
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  FUNCTION(char name, {MX} ex_in, {MX} ex_out, struct opts)
    %
    %
    %
    %Construct a function from MX input and output expressions.
    %
    %The result is an MXFunction: a graph of matrix-valued nodes that may embed
    %calls to other Function objects (solvers, integrators, SX functions, ...).
    %Compared with an SXFunction it uses less memory and supports every
    %operation, but is slower per node to evaluate; call expand to convert when
    %all nodes are expandable.
    %
    %The rules on free variables, naming and the dict overload are the same as
    %for the SX constructor. Additional MX-only options: "post_expand" (expand
    %right after construction) and "post_expand_options".
    %
    %
    %
    %Parameters:
    %    name: Display name, must satisfy check_name
    %    ex_in: List of symbolic MX inputs
    %    ex_out: List of MX output expressions
    %    name_in: Input names; defaults to i0, i1,...
    %    name_out: Output names; defaults to o0, o1,...
    %    opts: Options, see the table below
    %
    %::
    %
    %  >> x = MX.sym('x', 2); A = MX.sym('A', 2, 2);
    %  >> f = Function('f', {A, x}, {A*x, norm_2(x)}, {'A', 'x'}, {'Ax', 'nrm'}); disp(f)
    %  f:(A[2x2],x[2])->(Ax[2],nrm) MXFunction
    %  >> f.class_name(), f.n_instructions()
    %  MXFunction
    %  7
    %  >> f.expand()
    %  f:(A[2x2],x[2])->(Ax[2],nrm) SXFunction
    %  >> g = Function('g', {x}, {x}, struct('post_expand', true)); disp(g.class_name())
    %  SXFunction
    %  
    %
    %See also: expand, has_free
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1v1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L400
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L110-L114
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  FUNCTION(char name, struct:SX dict, {char} name_in, {char} name_out, struct opts)
    %  FUNCTION(char name, struct:MX dict, {char} name_in, {char} name_out, struct opts)
    %  FUNCTION(char name, {SX} ex_in, {SX} ex_out, {char} name_in, {char} name_out, struct opts)
    %  FUNCTION(char name, {MX} ex_in, {MX} ex_out, {char} name_in, {char} name_out, struct opts)
    %
    %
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
        tmp = casadiMEX(863, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
  end
  methods(Static)
    function varargout = type_name(varargin)
    %TYPE_NAME Get the type name, always "Function".
    %
    %  char = TYPE_NAME()
    %
    %
    %::
    %
    %  >> Function.type_name()
    %  Function
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ux
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L152
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L152-L152
    %
    %
     [varargout{1:nargout}] = casadiMEX(747, varargin{:});
    end
    function varargout = jit(varargin)
    %JIT 
    %
    %  Function = JIT(char name, char body, {char} name_in, {char} name_out, struct opts)
    %  Function = JIT(char name, char body, {char} name_in, {char} name_out, {Sparsity} sparsity_in, {Sparsity} sparsity_out, struct opts)
    %
    %
    %.......
    %
    %::
    %
    %  JIT(char name, char body, {char} name_in, {char} name_out, struct opts)
    %
    %
    %
    %Create a just-in-time compiled function from a C language string.
    %
    %``body`` is the body of a C function that is compiled with the "compiler"
    %plugin (option "compiler", default "shell" i.e. the system C compiler on
    %most builds, or "clang") and loaded as an external function. This needs a
    %working C compiler at run time; the source and library files are removed
    %afterwards unless "jit_cleanup" is false.
    %
    %Inside the body, the nonzeros of input k are available through a pointer
    %named name_in[k] (type const casadi_real*) and the nonzeros of output k must
    %be written through a pointer named name_out[k] (type casadi_real*), in
    %column-major order of the sparsity pattern. casadi_real is double unless the
    %code generator is told otherwise. By default (option "buffered": true)
    %inputs and outputs are copied through a work vector, so the pointers are
    %never null; with "buffered": false a null input means all-zero and a null
    %output may be skipped. Write "return 1;" to signal an evaluation failure.
    %
    %The result has no derivatives unless option "enable_fd": true (finite
    %differences) is passed or a C body for the Jacobian is supplied with option
    %"jac" (and "hess" for its Jacobian).
    %
    %
    %
    %Parameters:
    %    name: Function name
    %    body: C code of the function body, without the enclosing braces
    %    name_in: Input names, also the C variable names
    %    name_out: Output names, also the C variable names
    %    sparsity_in: Sparsity of each input; all scalar when omitted
    %    sparsity_out: Sparsity of each output; all scalar when omitted
    %    opts: Options; "compiler", "jit_options", "buffered", "jac", "hess" and the common Function options
    %
    %Example (not run here because it invokes a compiler): f =
    %Function.jit("f", "r[0] = x[0]*x[0] + y[0];", ["x", "y"], ["r"])
    %gives a function f:(x,y)->(r) that evaluates like any other Function.
    %
    %
    %
    %See also: external
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1v3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L492
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L289-L296
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  JIT(char name, char body, {char} name_in, {char} name_out, {Sparsity} sparsity_in, {Sparsity} sparsity_out, struct opts)
    %
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(748, varargin{:});
    end
    function varargout = conditional(varargin)
    %CONDITIONAL Create a function that calls ``f`` when its first input is nonzero and.
    %
    %  Function = CONDITIONAL(char name, Function f, struct opts)
    %  Function = CONDITIONAL(char name, {Function} f, Function f_def, struct opts)
    %
    %
    %returns zeros otherwise
    %
    %Shorthand for if_else with a zero-returning function of the same signature
    %as the false branch; evaluating with a zero condition skips ``f`` entirely.
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f = Function('f', {x}, {x^2});
    %  >> c = Function.conditional('c', f); disp(c)
    %  c:(i0,i1)->(o0) Switch
    %  >> [c(0, 3), c(1, 3)]
    %  [[0, 9]]
    %  
    %
    %See also: if_else
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wn
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3034
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L926-L941
    %
    %
    %.......
    %
    %::
    %
    %  CONDITIONAL(char name, Function f, struct opts)
    %
    %
    %
    %Create a function that calls ``f`` when its first input is nonzero and.
    %
    %returns zeros otherwise
    %
    %Shorthand for if_else with a zero-returning function of the same signature
    %as the false branch; evaluating with a zero condition skips ``f`` entirely.
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f = Function('f', {x}, {x^2});
    %  >> c = Function.conditional('c', f); disp(c)
    %  c:(i0,i1)->(o0) Switch
    %  >> [c(0, 3), c(1, 3)]
    %  [[0, 9]]
    %  
    %
    %See also: if_else
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wn
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3034
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L926-L941
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  CONDITIONAL(char name, {Function} f, Function f_def, struct opts)
    %
    %
    %
    %Create a function that selects one of several functions by an index input.
    %
    %The result takes an index as first input followed by the inputs of the
    %branch functions. At evaluation the index is truncated to an integer k;
    %branch f[k] is evaluated when 0 <= k < len(f), otherwise ``f_def``. All
    %branches must have the same number of inputs and outputs; the signature
    %(names, shapes) is taken from ``f_def`` and arguments are projected when a
    %branch has a different sparsity. Derivatives are the derivatives of the
    %selected branch. Symbolic MX evaluation gives a call node; unlike if_else on
    %expressions, only the selected branch is evaluated numerically.
    %
    %
    %
    %Parameters:
    %    name: Name of the result
    %    f: Branch functions, selected by index 0, 1,...
    %    f_def: Default branch for indices out of range
    %    opts: Function options
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f0 = Function('f0', {x}, {x}); f1 = Function('f1', {x}, {x^2});
    %  >> fdef = Function('fdef', {x}, {-x});
    %  >> sw = Function.conditional('sw', {f0, f1}, fdef); disp(sw)
    %  sw:(i0,i1)->(o0) Switch
    %  >> [sw(0, 3), sw(1, 3), sw(1.9, 3), sw(2, 3), sw(-1, 3)]
    %  [[3, 9, 9, -3, -3]]
    %  >> sw(MX.sym('k'), MX.sym('v'))
    %  sw(k, v){0}
    %  
    %
    %See also: if_else
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wm
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L2989
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L917-L924
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(802, varargin{:});
    end
    function varargout = bspline(varargin)
    %BSPLINE Create a function evaluating a B-spline with known coefficients.
    %
    %  Function = BSPLINE(char name, {[double]} knots, [double] coeffs, [int] degree, int m, struct opts)
    %
    %
    %The result maps a point of dimension len(knots) (one column vector input) to
    %the m-dimensional spline value. Coefficients are stored flat in ``coeffs``
    %with the value dimension m fastest, then the first spline dimension, etc.;
    %the number of coefficients per dimension is len(knots[d]) - degree[d] - 1. A
    %mismatch between the lengths of ``knots`` and ``degree`` raises an error.
    %For data-driven splines or general interpolation see interpolant.
    %
    %
    %
    %Parameters:
    %    name: Name of the result
    %    knots: Knot vector per dimension, non-decreasing, with repeated end knots
    %    coeffs: Flat coefficient list
    %    degree: Polynomial degree per dimension
    %    m: Dimension of the spline value
    %    opts: "lookup_mode" (per dimension: "linear", "exact", "binary") and Function options
    %
    %::
    %
    %  >> knots = {[0, 0, 0, 1, 2, 2, 2]};
    %  >> f = Function.bspline('f', knots, [0, 1, 2, 3], 2); disp(f)
    %  f:(i0)->(o0) MXFunction
    %  >> [f(0), f(0.5), f(2)]
    %  [[0, 0.875, 3]]
    %  >> g = Function.bspline('g', {[0, 0, 1, 1], [0, 0, 1, 1]}, [0, 1, 2, 3], [1, 1]);
    %  >> g([0.5; 0.5])
    %  1.5
    %  >> try, Function.bspline('f', knots, [0, 1, 2, 3], [2, 2]); catch e, msg = e.message; end
    %  >> contains(msg, 'must match knot list length')
    %  1
    %  
    %
    %See also: interpolant, MX::bspline
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wo
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3110
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L943-L960
    %
    %
     [varargout{1:nargout}] = casadiMEX(803, varargin{:});
    end
    function varargout = if_else(varargin)
    %IF_ELSE Create a function that evaluates ``f_true`` or ``f_false`` depending on.
    %
    %  Function = IF_ELSE(char name, Function f_true, Function f_false, struct opts)
    %
    %
    %a condition input
    %
    %The result takes the condition as first input followed by the inputs of the
    %branches; a nonzero condition (truncated to integer) selects ``f_true``,
    %zero selects ``f_false``. Only the selected branch is evaluated numerically.
    %The signature is taken from ``f_false`` (see conditional).
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f_true = Function('t', {x}, {x^2}); f_false = Function('e', {x}, {x});
    %  >> f = Function.if_else('f', f_true, f_false); disp(f)
    %  f:(i0,i1)->(o0) Switch
    %  >> [f(1, 3), f(0, 3), f(5, 3)]
    %  [[9, 3, 9]]
    %  
    %
    %See also: conditional
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1wp
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L3160
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L962-L969
    %
    %
     [varargout{1:nargout}] = casadiMEX(804, varargin{:});
    end
    function varargout = check_name(varargin)
    %CHECK_NAME Check whether a string is a valid function name.
    %
    %  bool = CHECK_NAME(char name)
    %
    %
    %A valid name starts with a letter and continues with letters, digits and
    %underscores, with no two consecutive underscores; it may not be one of the
    %keywords "null", "jac", "hess". Constructors and generate raise for
    %invalid names; names must be valid C identifiers because they appear in
    %generated code.
    %
    %::
    %
    %  >> fprintf('%d %d\\n', Function.check_name('f_1'), Function.check_name('1f'))
    %  1 0
    %  >> fprintf('%d %d\\n', Function.check_name('a__b'), Function.check_name('jac'))
    %  0 0
    %  >> Function.check_name('')
    %  0
    %  
    %
    %See also: fix_name
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xx
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4717
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1513-L1539
    %
    %
     [varargout{1:nargout}] = casadiMEX(848, varargin{:});
    end
    function varargout = fix_name(varargin)
    %FIX_NAME Turn any string into a valid function name as defined by check_name.
    %
    %  char = FIX_NAME(char name)
    %
    %
    %Runs of non-alphanumeric characters become a single underscore, a leading
    %non-letter gets an "a" prepended, the empty string becomes "unnamed" and
    %a keyword gets "1" appended. A valid name is returned unchanged.
    %
    %::
    %
    %  >> Function.fix_name('my func!'), Function.fix_name('1f')
    %  my_func_
    %  a1f
    %  >> Function.fix_name(''), Function.fix_name('jac')
    %  unnamed
    %  jac1
    %  >> Function.fix_name('ok')
    %  ok
    %  
    %
    %See also: check_name
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xy
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4760
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1562-L1595
    %
    %
     [varargout{1:nargout}] = casadiMEX(849, varargin{:});
    end
    function varargout = load(varargin)
    %LOAD Read a function from a file written by save.
    %
    %  Function = LOAD(char filename)
    %
    %
    %The file must contain exactly one Function (as written by save); a file
    %written by FileSerializer with other objects raises an error pointing to
    %FileDeserializer, a missing file raises "Could not open".
    %
    %
    %
    %See also: save, deserialize, FileDeserializer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1y1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4827
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1546-L1554
    %
    %
     [varargout{1:nargout}] = casadiMEX(850, varargin{:});
    end
    function varargout = deserialize(varargin)
    %DESERIALIZE Build a function from a DeserializingStream (C++ serialization API)
    %
    %  Function = DESERIALIZE(std::istream & stream)
    %  Function = DESERIALIZE(casadi::DeserializingStream & s)
    %  Function = DESERIALIZE(char s)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1y2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4832
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1491-L1496
    %
    %
    %.......
    %
    %::
    %
    %  DESERIALIZE(std::istream & stream)
    %
    %
    %
    %Build a function from a serialization stream.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1xz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4765
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1541-L1544
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DESERIALIZE(casadi::DeserializingStream & s)
    %
    %
    %
    %Build a function from a DeserializingStream (C++ serialization API)
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1y2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4832
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1491-L1496
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  DESERIALIZE(char s)
    %
    %
    %
    %Build a function from a string produced by serialize.
    %
    %Raises "DeserializingStream sanity check failed" for data that is not a
    %serialized CasADi object.
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> f = Function.deserialize(Function('f', {x}, {2*x}).serialize());
    %  >> f(3)
    %  6
    %  >> try, Function.deserialize('not a function'); catch e, msg = e.message; end
    %  >> contains(msg, 'sanity check failed')
    %  1
    %  
    %
    %See also: serialize, load
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1y0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.hpp#L4816
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/function.cpp#L1556-L1560
    %
    %
    %.............
    %
    %
     [varargout{1:nargout}] = casadiMEX(851, varargin{:});
    end

     function obj = loadobj(s)
        try
          if isstruct(s)
             obj = casadi.Function.deserialize(s.serialization);
          else
             obj = s;
          end
        catch exception
            warning(['Serializing of CasADi Function failed:' getReport(exception) ]);
            s = struct;
        end
     end
    end
end
