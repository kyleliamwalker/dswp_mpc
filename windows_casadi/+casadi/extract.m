function varargout = extract(varargin)
    %EXTRACT Introduce intermediate variables for selected nodes in a graph.
    %
    %  [{DM} OUTPUT1, {DM} OUTPUT2, {DM} OUTPUT3] = EXTRACT({DM} ex, struct opts)
    %  [{SX} OUTPUT1, {SX} OUTPUT2, {SX} OUTPUT3] = EXTRACT({SX} ex, struct opts)
    %  [{MX} OUTPUT1, {MX} OUTPUT2, {MX} OUTPUT3] = EXTRACT({MX} ex, struct opts)
    %
    %
    %Rewrites the expressions ``ex`` so that selected intermediate results are
    %replaced by new symbols ``v`` with definitions ``vdef`` (ex, v and vdef are
    %outputs; in Python the call is extract(ex, opts) -> (ex, v, vdef)).
    %Substituting ``vdef`` for ``v`` in the result gives back the original
    %expressions. Only nodes that are physically shared in the graph are
    %detected: two separately constructed copies of x+y are distinct nodes (apply
    %cse first to merge them). Not defined for DM.
    %
    %Options:
    %
    %- lift_shared (bool), default true: extract nodes used more than once
    %- lift_calls (bool), default false: extract every Function call and its arguments (MX only; SX raises for lift_calls true or lift_shared false)
    %- prefix (str), default 'v_', suffix (str), default '', offset (int), default 0: naming of the new symbols
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> e = x + y;
    %  >> [ex, v, vdef] = extract({sin(e), cos(e)});
    %  >> ex{1}, ex{2}, v{1}, vdef{1}
    %  sin(v_0)
    %  cos(v_0)
    %  v_0
    %  (x+y)
    %  >> [ex, v, vdef] = extract({sin(e), cos(e)}, struct('prefix', 'w_', 'offset', 3));
    %  >> ex{1}, v{1}
    %  sin(w_3)
    %  w_3
    %  >> [ex, v, vdef] = extract({sin(x + y), cos(x + y)});
    %  >> ex{1}, numel(v)
    %  sin((x+y))
    %  0
    %  >> X = MX.sym('X'); Y = MX.sym('Y');
    %  >> f = Function('f', {X}, {sin(X)}); E = X + Y;
    %  >> opts = struct('lift_shared', false, 'lift_calls', true);
    %  >> [ex, v, vdef] = extract({f(E)*f(E)}, opts);
    %  >> ex{1}, numel(v), vdef{2}
    %  (v_1*v_2)
    %  3
    %  f(v_0){0}
    %  
    %
    %See also: shared, cse, substitute
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1d5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4666
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4666-L4671
    %
    %
  [varargout{1:nargout}] = casadiMEX(1001, varargin{:});
end
