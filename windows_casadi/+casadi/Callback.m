classdef  Callback < casadi.Function
    %CALLBACK User-defined Function implemented by subclassing.
    %
    %
    %
    %A Callback is a Function whose numerical evaluation (and optionally its
    %derivatives) is written by the user in Python, MATLAB or C++ by overriding
    %virtual methods. It can be called like any Function, embedded in MX graphs,
    %mapped, and used inside NLPs and integrators.
    %
    %A subclass must call the base constructor and then construct(name, opts)
    %from its own constructor; construct() queries the virtual methods below
    %(get_n_in, get_n_out, get_sparsity_in/out, get_name_in/out) and calls init()
    %and finalize(), so all data those methods need must be set before
    %construct() runs. Only eval() is mandatory. Defaults: one scalar input
    %"i0" and one scalar output "o0".
    %
    %Object lifetime: the Function side holds a raw pointer to the user object
    %and does not own it. The user must keep the Callback object alive (in
    %Python: keep a reference) for as long as any Function, expression or solver
    %that uses it exists; otherwise evaluation fails with "Callback object has
    %been deleted". The same holds for objects returned from
    %get_jacobian/get_forward/get_reverse. Callback objects cannot be copied.
    %
    %Derivatives: by default a Callback is not differentiable, so jacobian(),
    %forward/reverse sweeps and NLP solvers that need gradients fail with
    %"Derivatives cannot be calculated". Either override
    %has_jacobian/get_jacobian, has_forward/get_forward or
    %has_reverse/get_reverse, or pass the option "enable_fd": True to
    %construct() to use finite differences ("fd_method": "central" (default),
    %"forward", "backward" or "smoothing"; "fd_options" such as {"h":
    %1e-6} tune the step). A user-provided Jacobian is itself differentiated with
    %finite differences only when it is a Callback with "enable_fd"; a Function
    %built from SX/MX gives exact second derivatives.
    %
    %::
    %
    %  >> c = {'classdef MyCallback < casadi.Callback', 'properties', 'd', 'end', 'methods'};
    %  >> c = [c, {'function self = MyCallback(name, d, varargin)'}];
    %  >> c = [c, {'self@casadi.Callback(); self.d = d; construct(self, name, varargin{:});'}];
    %  >> c = [c, {'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {sin(self.d*arg{1})};'}];
    %  >> c = [c, {'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'MyCallback.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = MyCallback('f', 0.5); disp(f)
    %  f:(i0)->(o0) CallbackInternal
    %  >> f(2)
    %  0.8415
    %  >> x = MX.sym('x'); disp(f(x))
    %  f(x){0}
    %  >> try, jacobian(f(x), x); catch e, disp(contains(e.message, 'Derivatives cannot be')); end
    %  1
    %  >> f = MyCallback('f', 0.5, struct('enable_fd', true));
    %  >> J = Function('J', {x}, {jacobian(f(x), x)}); J(2)
    %  0.2702
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %The callback object must outlive every use of the Function:
    %
    %::
    %
    %  >> c = {'classdef SqCb < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = SqCb(name)', 'self@casadi.Callback(); construct(self, name);'}];
    %  >> c = [c, {'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2};', 'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SqCb.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> x = MX.sym('x'); f = SqCb('f'); F = Function('F', {x}, {f(x)}); disp(F(3))
    %  9
    %  >> delete(f)
    %  >> try, F(3); catch e, disp(contains(e.message, 'Callback object has been deleted')); end
    %  ...
    %  1
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Use in an NLP with finite differences:
    %
    %::
    %
    %  >> c = {'classdef SqFd < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = SqFd(name, opts)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name, opts);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2};', 'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SqFd.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = SqFd('f', struct('enable_fd', true));
    %  >> opti = Opti(); v = opti.variable(); opti.minimize(f(v-1));
    %  >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
    %  >> sol = opti.solve(); disp(sol.value(v))
    %  1.0000
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %See also: Function, external
    %
    %
    %
    %Authors: Joris Gillis, Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_o0
    %
    %
    %
  methods
    function self = Callback(varargin)
      self@casadi.Function(SwigRef.Null);
    %CALLBACK Copy constructor (throws an error)
    %
    %  new_obj = CALLBACK(self)
    %
    %
    %Callback objects cannot be copied; share the Function instead.
    %
    %::
    %
    %  >> c = {'classdef SqCopy < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = SqCopy(name)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2};', 'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SqCopy.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = SqCopy('f');
    %  >> try, Callback(f); catch e, disp(contains(e.message, 'cannot be copied')); end
    %  1
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_o3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L331
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L32-L34
    %
    %
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        if strcmp(class(self),'director_basic.Callback')
          tmp = casadiMEX(1030, 0, varargin{:});
        else
          tmp = casadiMEX(1030, self, varargin{:});
        end
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1031, self);
          self.SwigClear();
        end
    end
    function varargout = construct(self,varargin)
    %CONSTRUCT Construct the internal Function object.
    %
    %  CONSTRUCT(self, char name, struct opts)
    %
    %
    %The class constructor only creates a null pointer; this call creates the
    %Function. It must be called once from the subclass constructor, after all
    %data needed by
    %get_n_in/get_n_out/get_sparsity_in/get_sparsity_out/get_name_in/get_name_out
    %is set, because those methods are evaluated here. init() and finalize() are
    %called at the end. Calling it twice raises an error.
    %
    %
    %
    %Parameters:
    %    name: Name of the Function
    %    opts: Function options, e.g. "enable_fd", "fd_method", "fd_options", "enable_forward", "enable_reverse", "enable_jacobian"
    %
    %::
    %
    %  >> c = {'classdef SqOpts < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = SqOpts(name, opts)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name, opts);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2};', 'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SqOpts.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = SqOpts('f', struct('enable_fd', true, 'fd_method', 'forward'));
    %  >> fprintf('%s %d %d\\n', f.name(), f.n_in(), f.n_out())
    %  f 1 1
    %  >> try, f.construct('g'); catch e, disp(contains(e.message, 'already created')); end
    %  1
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_o5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L405
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L36-L42
    %
    %
      [varargout{1:nargout}] = casadiMEX(1032, self, varargin{:});
    end
    function varargout = init(self,varargin)
    %INIT Initialize the object.
    %
    %  INIT(self)
    %
    %
    %Called from construct() after the inputs and outputs are known and the
    %options are processed, before finalize(). Override to allocate data; the
    %default does nothing.
    %
    %::
    %
    %  >> c = {'classdef SqInit < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = SqInit(name)'}];
    %  >> c = [c, {'self@casadi.Callback(); disp(''before construct'');'}];
    %  >> c = [c, {'construct(self, name); disp(''after construct'');', 'end'}];
    %  >> c = [c, {'function init(self)', 'fprintf(''init %d\\n'', self.n_in());', 'end'}];
    %  >> c = [c, {'function finalize(self)', 'disp(''finalize'');', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2};', 'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SqInit.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = SqInit('f');
    %  before construct
    %  init 1
    %  finalize
    %  after construct
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_o6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L471
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L471-L471
    %
    %
      [varargout{1:nargout}] = casadiMEX(1033, self, varargin{:});
    end
    function varargout = finalize(self,varargin)
    %FINALIZE Finalize the object.
    %
    %  FINALIZE(self)
    %
    %
    %Called from construct() after init(), as the last step before the Function
    %can be evaluated. The default does nothing.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_o7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L479
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L479-L479
    %
    %
      [varargout{1:nargout}] = casadiMEX(1034, self, varargin{:});
    end
    function varargout = eval(self,varargin)
    %EVAL Evaluate numerically.
    %
    %  {DM} = EVAL(self, {DM} arg)
    %
    %
    %The method a subclass must implement. Receives one DM per input (with the
    %sparsity of get_sparsity_in) and must return a list with one entry per
    %output; each entry is converted to a DM and must match the shape of
    %get_sparsity_out, otherwise the call raises an error. Exceptions raised
    %inside propagate to the caller. The default implementation raises an error.
    %
    %This signature is not thread-safe. For guaranteed thread-safety, use
    %eval_buffer.
    %
    %
    %
    %Parameters:
    %    arg: Input values
    %
    %
    %
    %Returns:
    %    Output values
    %
    %::
    %
    %  >> c = {'classdef Scale < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = Scale(name)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name);', 'end'}];
    %  >> c = [c, {'function n = get_n_in(self)', 'n = 2;', 'end'}];
    %  >> c = [c, {'function sp = get_sparsity_in(self, i)'}];
    %  >> c = [c, {'sp = casadi.Sparsity.dense(1, 1);'}];
    %  >> c = [c, {'if i == 0, sp = casadi.Sparsity.dense(2, 1); end', 'end'}];
    %  >> c = [c, {'function sp = get_sparsity_out(self, i)'}];
    %  >> c = [c, {'sp = casadi.Sparsity.dense(2, 1);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}*arg{2}};'}];
    %  >> c = [c, {'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'Scale.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = Scale('f'); disp(f([1; 2], 3))
    %  [3, 6]
    %  >> c = {'classdef BadScale < Scale', 'methods', 'function self = BadScale(name)'};
    %  >> c = [c, {'self@Scale(name);', 'end', 'function r = eval(self, arg)', 'r = {arg{2}};'}];
    %  >> c = [c, {'end', 'end', 'end'}]; fid = fopen(fullfile(d, 'BadScale.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid); g = BadScale('b');
    %  >> try, g([1; 2], 3); catch e, disp(contains(e.message, 'Shape mismatch')); end
    %  1
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_o8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L570
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L60-L62
    %
    %
      [varargout{1:nargout}] = casadiMEX(1035, self, varargin{:});
    end
    function varargout = eval_buffer(self,varargin)
    %EVAL_BUFFER A copy-free low level interface.
    %
    %  int = EVAL_BUFFER(self, double const ** arg, [int] sizes_arg, double ** res, [int] sizes_res)
    %
    %
    %Alternative to eval() that works on the raw nonzero buffers, avoiding DM
    %allocation. Override has_eval_buffer() to return true to activate it. In
    %Python the method receives two tuples of memoryview objects (inputs and
    %outputs), each holding only the structural nonzeros of the corresponding
    %input or output in column-major order; write the result into the output
    %buffers and return 0.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_o9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L614
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L53-L56
    %
    %
      [varargout{1:nargout}] = casadiMEX(1036, self, varargin{:});
    end
    function varargout = has_eval_buffer(self,varargin)
    %HAS_EVAL_BUFFER Does the Callback class support a copy-free low level interface ?
    %
    %  bool = HAS_EVAL_BUFFER(self)
    %
    %
    %Return true to have eval_buffer() called instead of eval(). Default: false.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_265
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L621
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L57-L59
    %
    %
      [varargout{1:nargout}] = casadiMEX(1037, self, varargin{:});
    end
    function varargout = get_n_in(self,varargin)
    %GET_N_IN Get the number of inputs.
    %
    %  int = GET_N_IN(self)
    %
    %
    %Called during construct(). Default: 1.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_oa
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L628
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L64-L66
    %
    %
      [varargout{1:nargout}] = casadiMEX(1038, self, varargin{:});
    end
    function varargout = get_n_out(self,varargin)
    %GET_N_OUT Get the number of outputs.
    %
    %  int = GET_N_OUT(self)
    %
    %
    %Called during construct(). Default: 1.
    %
    %::
    %
    %  >> c = {'classdef SplitCb < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = SplitCb(name)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name);', 'end'}];
    %  >> c = [c, {'function n = get_n_out(self)', 'n = 2;', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2, -arg{1}};'}];
    %  >> c = [c, {'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SplitCb.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = SplitCb('f'); [a, b] = f(3); disp(a), disp(b)
    %  9
    %  -3
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ob
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L680
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L68-L70
    %
    %
      [varargout{1:nargout}] = casadiMEX(1039, self, varargin{:});
    end
    function varargout = get_sparsity_in(self,varargin)
    %GET_SPARSITY_IN Get the sparsity of an input.
    %
    %  Sparsity = GET_SPARSITY_IN(self, int i)
    %
    %
    %Called during construct() for i in 0..n_in-1. Default: scalar (1-by-1
    %dense). Inputs are padded or projected to this pattern when the Function is
    %called.
    %
    %::
    %
    %  >> c = {'classdef TraceCb < casadi.Callback', 'properties', 'n', 'end', 'methods'};
    %  >> c = [c, {'function self = TraceCb(name, n)'}];
    %  >> c = [c, {'self@casadi.Callback(); self.n = n; construct(self, name);', 'end'}];
    %  >> c = [c, {'function sp = get_sparsity_in(self, i)'}];
    %  >> c = [c, {'sp = casadi.Sparsity.diag(self.n);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {sum1(diag(arg{1}))};'}];
    %  >> c = [c, {'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'TraceCb.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = TraceCb('f', 3); disp(f.sparsity_in(0)), disp(f(DM.ones(3, 3)))
    %  3x3,3nz
    %  3
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_oc
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L735
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L72-L74
    %
    %
      [varargout{1:nargout}] = casadiMEX(1040, self, varargin{:});
    end
    function varargout = get_sparsity_out(self,varargin)
    %GET_SPARSITY_OUT Get the sparsity of an output.
    %
    %  Sparsity = GET_SPARSITY_OUT(self, int i)
    %
    %
    %Called during construct() for i in 0..n_out-1. Default: scalar (1-by-1
    %dense). The value returned by eval() for output i must have this shape.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_od
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L743
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L76-L78
    %
    %
      [varargout{1:nargout}] = casadiMEX(1041, self, varargin{:});
    end
    function varargout = get_name_in(self,varargin)
    %GET_NAME_IN Get the name of an input.
    %
    %  char = GET_NAME_IN(self, int i)
    %
    %
    %Called during construct(). Default: "i0", "i1", ... Names allow calling
    %the Function with keyword arguments.
    %
    %::
    %
    %  >> c = {'classdef Lin < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = Lin(name)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name);', 'end'}];
    %  >> c = [c, {'function n = get_n_in(self)', 'n = 2;', 'end'}];
    %  >> c = [c, {'function s = get_name_in(self, i)'}];
    %  >> c = [c, {'names = {''x'', ''a''}; s = names{i+1};', 'end'}];
    %  >> c = [c, {'function s = get_name_out(self, i)', 's = ''y'';', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{2}*arg{1}};'}];
    %  >> c = [c, {'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'Lin.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = Lin('f'); disp(f)
    %  f:(x,a)->(y) CallbackInternal
    %  >> r = f('x', 2, 'a', 3); disp(r.y)
    %  6
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_oe
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L807
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L80-L82
    %
    %
      [varargout{1:nargout}] = casadiMEX(1042, self, varargin{:});
    end
    function varargout = get_name_out(self,varargin)
    %GET_NAME_OUT Get the name of an output.
    %
    %  char = GET_NAME_OUT(self, int i)
    %
    %
    %Called during construct(). Default: "o0", "o1", ...
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_of
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L814
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L84-L86
    %
    %
      [varargout{1:nargout}] = casadiMEX(1043, self, varargin{:});
    end
    function varargout = uses_output(self,varargin)
    %USES_OUTPUT Do the derivative functions need nondifferentiated outputs?
    %
    %  bool = USES_OUTPUT(self)
    %
    %
    %Derivative functions obtained from get_jacobian/get_forward/get_reverse
    %receive the nominal outputs as extra inputs. When this returns false
    %(default) those inputs are passed as empty (all-zero sparsity) placeholders;
    %return true to receive the actual output values, e.g. to reuse them in the
    %derivative computation.
    %
    %::
    %
    %  >> c = {'classdef SqJac < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = SqJac(name)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2};', 'end'}];
    %  >> c = [c, {'function b = has_jacobian(self)', 'b = true;', 'end'}];
    %  >> c = [c, {'function J = get_jacobian(self, name, inames, onames, opts)'}];
    %  >> c = [c, {'x = casadi.SX.sym(''x''); y = casadi.SX.sym(''y'', casadi.Sparsity(1, 1));'}];
    %  >> c = [c, {'if self.uses_output(), y = casadi.SX.sym(''y'', self.sparsity_out(0)); end'}];
    %  >> c = [c, {'J = casadi.Function(name, {x, y}, {2*x}, inames, onames, opts);'}];
    %  >> c = [c, {'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SqJac.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> c = {'classdef SqJacU < SqJac', 'methods', 'function self = SqJacU(name)'};
    %  >> c = [c, {'self@SqJac(name);', 'end', 'function b = uses_output(self)', 'b = true;'}];
    %  >> c = [c, {'end', 'end', 'end'}]; fid = fopen(fullfile(d, 'SqJacU.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = SqJac('f'); J = f.jacobian(); disp(J.sparsity_in(1))
    %  1x1,0nz
    %  >> g = SqJacU('g'); J = g.jacobian(); disp(J.sparsity_in(1))
    %  1x1
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_og
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L884
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L88-L90
    %
    %
      [varargout{1:nargout}] = casadiMEX(1044, self, varargin{:});
    end
    function varargout = get_factory(self,varargin)
    %GET_FACTORY Customize calls to the function factory.
    %
    %  Function = GET_FACTORY(self, char name, {char} s_in, {char} s_out, struct:{char} aux, struct opts)
    %
    %
    %Called when a derived function is requested by name through
    %Function::factory; the default delegates to the standard factory.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2de
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L892
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L92-L98
    %
    %
      [varargout{1:nargout}] = casadiMEX(1045, self, varargin{:});
    end
    function varargout = has_jacobian(self,varargin)
    %HAS_JACOBIAN Return Jacobian of all input elements with respect to all output elements.
    %
    %  bool = HAS_JACOBIAN(self)
    %
    %
    %Override has_jacobian() to return true and get_jacobian() to return a
    %Function with inputs [all nominal inputs, all nominal outputs] and one
    %output per (output, input) pair, each the dense or sparse Jacobian block of
    %that output with respect to that input (row-major over the pairs). Use the
    %``inames``, ``onames`` and ``opts`` passed in: they carry the expected names
    %and the "derivative_of" option. The returned Function may be an SX/MX
    %Function (then higher derivatives are exact) or another Callback (keep a
    %reference to it).
    %
    %::
    %
    %  >> c = {'classdef F43 < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = F43(name)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name);', 'end'}];
    %  >> c = [c, {'function sp = get_sparsity_in(self, i)'}];
    %  >> c = [c, {'sp = casadi.Sparsity.dense(4, 1);', 'end'}];
    %  >> c = [c, {'function sp = get_sparsity_out(self, i)'}];
    %  >> c = [c, {'sp = casadi.Sparsity.dense(3, 1);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)'}];
    %  >> c = [c, {'v = arg{1}; a = v(1); b = v(2); c = v(3); d = v(4);'}];
    %  >> c = [c, {'r = {[sin(c)*d+d^2; 2*a+c; b^2+5*c]};', 'end'}];
    %  >> c = [c, {'function b = has_jacobian(self)', 'b = true;', 'end'}];
    %  >> c = [c, {'function J = get_jacobian(self, name, inames, onames, opts)'}];
    %  >> c = [c, {'disp(name); disp(inames); disp(onames);'}];
    %  >> c = [c, {'x = casadi.SX.sym(''x'', 4); a = x(1); b = x(2); c = x(3); d = x(4);'}];
    %  >> c = [c, {'y = casadi.SX.sym(''y'', casadi.Sparsity(3, 1));'}];
    %  >> c = [c, {'Jm = [0, 0, d*cos(c), sin(c)+2*d; 2, 0, 1, 0; 0, 2*b, 5, 0];'}];
    %  >> c = [c, {'J = casadi.Function(name, {x, y}, {Jm}, inames, onames, opts);'}];
    %  >> c = [c, {'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'F43.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = F43('f'); x = MX.sym('x', 4); J = Function('J', {x}, {jacobian(f(x), x)});
    %  jac_f
    %  i0
    %  out_o0
    %  jac_o0_i0
    %  >> J([1; 2; 0; 3])
    %  [[0, 0, 3, 6],
    %   [2, 0, 1, 0],
    %   [0, 4, 5, 0]]
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_oh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L1005
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L100-L102
    %
    %
      [varargout{1:nargout}] = casadiMEX(1046, self, varargin{:});
    end
    function varargout = get_jacobian(self,varargin)
    %GET_JACOBIAN Return Jacobian of all input elements with respect to all output elements.
    %
    %  Function = GET_JACOBIAN(self, char name, {char} inames, {char} onames, struct opts)
    %
    %
    %Override has_jacobian() to return true and get_jacobian() to return a
    %Function with inputs [all nominal inputs, all nominal outputs] and one
    %output per (output, input) pair, each the dense or sparse Jacobian block of
    %that output with respect to that input (row-major over the pairs). Use the
    %``inames``, ``onames`` and ``opts`` passed in: they carry the expected names
    %and the "derivative_of" option. The returned Function may be an SX/MX
    %Function (then higher derivatives are exact) or another Callback (keep a
    %reference to it).
    %
    %::
    %
    %  >> c = {'classdef F43 < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = F43(name)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name);', 'end'}];
    %  >> c = [c, {'function sp = get_sparsity_in(self, i)'}];
    %  >> c = [c, {'sp = casadi.Sparsity.dense(4, 1);', 'end'}];
    %  >> c = [c, {'function sp = get_sparsity_out(self, i)'}];
    %  >> c = [c, {'sp = casadi.Sparsity.dense(3, 1);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)'}];
    %  >> c = [c, {'v = arg{1}; a = v(1); b = v(2); c = v(3); d = v(4);'}];
    %  >> c = [c, {'r = {[sin(c)*d+d^2; 2*a+c; b^2+5*c]};', 'end'}];
    %  >> c = [c, {'function b = has_jacobian(self)', 'b = true;', 'end'}];
    %  >> c = [c, {'function J = get_jacobian(self, name, inames, onames, opts)'}];
    %  >> c = [c, {'disp(name); disp(inames); disp(onames);'}];
    %  >> c = [c, {'x = casadi.SX.sym(''x'', 4); a = x(1); b = x(2); c = x(3); d = x(4);'}];
    %  >> c = [c, {'y = casadi.SX.sym(''y'', casadi.Sparsity(3, 1));'}];
    %  >> c = [c, {'Jm = [0, 0, d*cos(c), sin(c)+2*d; 2, 0, 1, 0; 0, 2*b, 5, 0];'}];
    %  >> c = [c, {'J = casadi.Function(name, {x, y}, {Jm}, inames, onames, opts);'}];
    %  >> c = [c, {'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'F43.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = F43('f'); x = MX.sym('x', 4); J = Function('J', {x}, {jacobian(f(x), x)});
    %  jac_f
    %  i0
    %  out_o0
    %  jac_o0_i0
    %  >> J([1; 2; 0; 3])
    %  [[0, 0, 3, 6],
    %   [2, 0, 1, 0],
    %   [0, 4, 5, 0]]
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_oh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L1006
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L105-L110
    %
    %
      [varargout{1:nargout}] = casadiMEX(1047, self, varargin{:});
    end
    function varargout = has_forward(self,varargin)
    %HAS_FORWARD Return function that calculates forward derivatives.
    %
    %  bool = HAS_FORWARD(self, int nfwd)
    %
    %
    %Override has_forward(nfwd) to return true for the numbers of directions you
    %support (nfwd==1 is enough; CasADi then loops) and get_forward() to return a
    %Function with inputs [nominal inputs, nominal outputs, one forward seed per
    %input] and one forward sensitivity per output. For nfwd>1 the seeds and
    %sensitivities are horizontally stacked (n-by-nfwd*m). forward(nfwd) on the
    %Function caches the result.
    %
    %::
    %
    %  >> c = {'classdef SqFwd < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = SqFwd(name)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2};', 'end'}];
    %  >> c = [c, {'function b = has_forward(self, nfwd)', 'b = nfwd == 1;', 'end'}];
    %  >> c = [c, {'function F = get_forward(self, nfwd, name, inames, onames, opts)'}];
    %  >> c = [c, {'disp(nfwd); disp(name); disp(inames); disp(onames);'}];
    %  >> c = [c, {'x = casadi.SX.sym(''x''); y = casadi.SX.sym(''y'', casadi.Sparsity(1, 1));'}];
    %  >> c = [c, {'xd = casadi.SX.sym(''xd'');'}];
    %  >> c = [c, {'F = casadi.Function(name, {x, y, xd}, {2*x*xd}, inames, onames, opts);'}];
    %  >> c = [c, {'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SqFwd.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = SqFwd('f'); x = MX.sym('x'); J = Function('J', {x}, {jacobian(f(x), x)});
    %  1
    %  fwd1_f
    %  i0
    %  out_o0
    %  fwd_i0
    %  fwd_o0
    %  >> J(3)
    %  6
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_oi
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L1091
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L120-L122
    %
    %
      [varargout{1:nargout}] = casadiMEX(1048, self, varargin{:});
    end
    function varargout = get_forward(self,varargin)
    %GET_FORWARD Return function that calculates forward derivatives.
    %
    %  Function = GET_FORWARD(self, int nfwd, char name, {char} inames, {char} onames, struct opts)
    %
    %
    %Override has_forward(nfwd) to return true for the numbers of directions you
    %support (nfwd==1 is enough; CasADi then loops) and get_forward() to return a
    %Function with inputs [nominal inputs, nominal outputs, one forward seed per
    %input] and one forward sensitivity per output. For nfwd>1 the seeds and
    %sensitivities are horizontally stacked (n-by-nfwd*m). forward(nfwd) on the
    %Function caches the result.
    %
    %::
    %
    %  >> c = {'classdef SqFwd < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = SqFwd(name)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2};', 'end'}];
    %  >> c = [c, {'function b = has_forward(self, nfwd)', 'b = nfwd == 1;', 'end'}];
    %  >> c = [c, {'function F = get_forward(self, nfwd, name, inames, onames, opts)'}];
    %  >> c = [c, {'disp(nfwd); disp(name); disp(inames); disp(onames);'}];
    %  >> c = [c, {'x = casadi.SX.sym(''x''); y = casadi.SX.sym(''y'', casadi.Sparsity(1, 1));'}];
    %  >> c = [c, {'xd = casadi.SX.sym(''xd'');'}];
    %  >> c = [c, {'F = casadi.Function(name, {x, y, xd}, {2*x*xd}, inames, onames, opts);'}];
    %  >> c = [c, {'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SqFwd.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = SqFwd('f'); x = MX.sym('x'); J = Function('J', {x}, {jacobian(f(x), x)});
    %  1
    %  fwd1_f
    %  i0
    %  out_o0
    %  fwd_i0
    %  fwd_o0
    %  >> J(3)
    %  6
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_oi
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L1092
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L113-L118
    %
    %
      [varargout{1:nargout}] = casadiMEX(1049, self, varargin{:});
    end
    function varargout = has_reverse(self,varargin)
    %HAS_REVERSE Return function that calculates adjoint derivatives.
    %
    %  bool = HAS_REVERSE(self, int nadj)
    %
    %
    %Override has_reverse(nadj) to return true for the numbers of directions you
    %support and get_reverse() to return a Function with inputs [nominal inputs,
    %nominal outputs, one adjoint seed per output] and one adjoint sensitivity
    %per input. For nadj>1 the seeds and sensitivities are horizontally stacked.
    %Reverse mode is what gradient-based NLP solvers use for the objective
    %gradient. reverse(nadj) caches the result.
    %
    %::
    %
    %  >> c = {'classdef SqAdj < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = SqAdj(name)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2};', 'end'}];
    %  >> c = [c, {'function b = has_reverse(self, nadj)', 'b = nadj == 1;', 'end'}];
    %  >> c = [c, {'function F = get_reverse(self, nadj, name, inames, onames, opts)'}];
    %  >> c = [c, {'disp(nadj); disp(name); disp(inames); disp(onames);'}];
    %  >> c = [c, {'x = casadi.SX.sym(''x''); y = casadi.SX.sym(''y'', casadi.Sparsity(1, 1));'}];
    %  >> c = [c, {'yb = casadi.SX.sym(''yb'');'}];
    %  >> c = [c, {'F = casadi.Function(name, {x, y, yb}, {2*x*yb}, inames, onames, opts);'}];
    %  >> c = [c, {'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SqAdj.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = SqAdj('f'); x = MX.sym('x'); G = Function('G', {x}, {gradient(f(x), x)});
    %  1
    %  adj1_f
    %  i0
    %  out_o0
    %  adj_o0
    %  adj_i0
    %  >> G(3)
    %  6
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_oj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L1177
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L132-L134
    %
    %
      [varargout{1:nargout}] = casadiMEX(1050, self, varargin{:});
    end
    function varargout = get_reverse(self,varargin)
    %GET_REVERSE Return function that calculates adjoint derivatives.
    %
    %  Function = GET_REVERSE(self, int nadj, char name, {char} inames, {char} onames, struct opts)
    %
    %
    %Override has_reverse(nadj) to return true for the numbers of directions you
    %support and get_reverse() to return a Function with inputs [nominal inputs,
    %nominal outputs, one adjoint seed per output] and one adjoint sensitivity
    %per input. For nadj>1 the seeds and sensitivities are horizontally stacked.
    %Reverse mode is what gradient-based NLP solvers use for the objective
    %gradient. reverse(nadj) caches the result.
    %
    %::
    %
    %  >> c = {'classdef SqAdj < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = SqAdj(name)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2};', 'end'}];
    %  >> c = [c, {'function b = has_reverse(self, nadj)', 'b = nadj == 1;', 'end'}];
    %  >> c = [c, {'function F = get_reverse(self, nadj, name, inames, onames, opts)'}];
    %  >> c = [c, {'disp(nadj); disp(name); disp(inames); disp(onames);'}];
    %  >> c = [c, {'x = casadi.SX.sym(''x''); y = casadi.SX.sym(''y'', casadi.Sparsity(1, 1));'}];
    %  >> c = [c, {'yb = casadi.SX.sym(''yb'');'}];
    %  >> c = [c, {'F = casadi.Function(name, {x, y, yb}, {2*x*yb}, inames, onames, opts);'}];
    %  >> c = [c, {'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SqAdj.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = SqAdj('f'); x = MX.sym('x'); G = Function('G', {x}, {gradient(f(x), x)});
    %  1
    %  adj1_f
    %  i0
    %  out_o0
    %  adj_o0
    %  adj_i0
    %  >> G(3)
    %  6
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_oj
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L1178
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.cpp#L125-L130
    %
    %
      [varargout{1:nargout}] = casadiMEX(1051, self, varargin{:});
    end
    function varargout = has_jac_sparsity(self,varargin)
    %HAS_JAC_SPARSITY Return sparsity of Jacobian of all input elements.
    %
    %  bool = HAS_JAC_SPARSITY(self, int oind, int iind)
    %
    %
    %with respect to all output elements. Override has_jac_sparsity(oind, iind)
    %to return true and get_jac_sparsity() to return the pattern of the Jacobian
    %block of output ``oind`` with respect to input ``iind``. Without it the
    %block is assumed dense. Finite differencing exploits the pattern (fewer
    %evaluations) and the result of jacobian() carries it.
    %
    %::
    %
    %  >> c = {'classdef DiagCb < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = DiagCb(name, opts)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name, opts);', 'end'}];
    %  >> c = [c, {'function sp = get_sparsity_in(self, i)'}];
    %  >> c = [c, {'sp = casadi.Sparsity.dense(3, 1);', 'end'}];
    %  >> c = [c, {'function sp = get_sparsity_out(self, i)'}];
    %  >> c = [c, {'sp = casadi.Sparsity.dense(3, 1);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}.^2};', 'end'}];
    %  >> c = [c, {'function b = has_jac_sparsity(self, oind, iind)', 'b = true;', 'end'}];
    %  >> c = [c, {'function sp = get_jac_sparsity(self, oind, iind, symmetric)'}];
    %  >> c = [c, {'sp = casadi.Sparsity.diag(3);', 'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'DiagCb.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = DiagCb('f', struct('enable_fd', true)); x = MX.sym('x', 3); J = jacobian(f(x), x);
    %  >> J.sparsity()
    %  3x3,3nz
    %  >> JF = Function('J', {x}, {J}); disp(JF([1; 2; 3]))
    %  [[2, 00, 00],
    %   [00, 4, 00],
    %   [00, 00, 6]]
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ok
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L1266
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L1266-L1266
    %
    %
      [varargout{1:nargout}] = casadiMEX(1052, self, varargin{:});
    end
    function varargout = get_jac_sparsity(self,varargin)
    %GET_JAC_SPARSITY Return sparsity of Jacobian of all input elements.
    %
    %  Sparsity = GET_JAC_SPARSITY(self, int oind, int iind, bool symmetric)
    %
    %
    %with respect to all output elements. Override has_jac_sparsity(oind, iind)
    %to return true and get_jac_sparsity() to return the pattern of the Jacobian
    %block of output ``oind`` with respect to input ``iind``. Without it the
    %block is assumed dense. Finite differencing exploits the pattern (fewer
    %evaluations) and the result of jacobian() carries it.
    %
    %::
    %
    %  >> c = {'classdef DiagCb < casadi.Callback', 'methods'};
    %  >> c = [c, {'function self = DiagCb(name, opts)'}];
    %  >> c = [c, {'self@casadi.Callback(); construct(self, name, opts);', 'end'}];
    %  >> c = [c, {'function sp = get_sparsity_in(self, i)'}];
    %  >> c = [c, {'sp = casadi.Sparsity.dense(3, 1);', 'end'}];
    %  >> c = [c, {'function sp = get_sparsity_out(self, i)'}];
    %  >> c = [c, {'sp = casadi.Sparsity.dense(3, 1);', 'end'}];
    %  >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}.^2};', 'end'}];
    %  >> c = [c, {'function b = has_jac_sparsity(self, oind, iind)', 'b = true;', 'end'}];
    %  >> c = [c, {'function sp = get_jac_sparsity(self, oind, iind, symmetric)'}];
    %  >> c = [c, {'sp = casadi.Sparsity.diag(3);', 'end', 'end', 'end'}];
    %  >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'DiagCb.m'), 'w');
    %  >> fprintf(fid, '%s\\n', c{:}); fclose(fid);
    %  >> f = DiagCb('f', struct('enable_fd', true)); x = MX.sym('x', 3); J = jacobian(f(x), x);
    %  >> J.sparsity()
    %  3x3,3nz
    %  >> JF = Function('J', {x}, {J}); disp(JF([1; 2; 3]))
    %  [[2, 00, 00],
    %   [00, 4, 00],
    %   [00, 00, 6]]
    %  >> rmpath(d); rmdir(d, 's');
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ok
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L1267
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L1267-L1268
    %
    %
      [varargout{1:nargout}] = casadiMEX(1053, self, varargin{:});
    end
  end
  methods(Static)
    function varargout = type_name(varargin)
    %TYPE_NAME Get type name.
    %
    %  char = TYPE_NAME()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_o1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L271
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/callback.hpp#L271-L271
    %
    %
     [varargout{1:nargout}] = casadiMEX(1029, varargin{:});
    end
  end
end
