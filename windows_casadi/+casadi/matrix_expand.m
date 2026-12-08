function varargout = matrix_expand(varargin)
    %MATRIX_EXPAND Expand an MX expression into a call to an SX Function.
    %
    %  MX = MATRIX_EXPAND(MX e, {MX} boundary, struct options)
    %  {MX} = MATRIX_EXPAND({MX} e, {MX} boundary, struct options)
    %
    %
    %Converts the whole matrix graph of ``e`` to scalar SX operations (including
    %inlined Function calls, as Function.expand does) and returns a call to the
    %resulting SXFunction, with the free symbols of ``e`` as arguments.
    %Expressions listed in ``boundary`` are not expanded: they stay as MX inputs
    %of the call.
    %
    %
    %
    %Parameters:
    %    e: Expression to expand
    %    boundary: Sub-expressions at which the expansion stops
    %    options: Options for the SXFunction, forwarded to Function.expand
    %
    %
    %
    %Returns:
    %    An OutputNode of the SXFunction call
    %
    %::
    %
    %  >> x = MX.sym('x');
    %  >> g = Function('g', {x}, {x^2 + 1});
    %  >> sx = sin(x);
    %  >> e = g(x) + sx;
    %  >> r = matrix_expand(e);
    %  >> r, r.is_output(), r.dep(0).which_function()
    %  expand_tmp_matrix_expand(x){0}
    %  1
    %  expand_tmp_matrix_expand:(i0)->(o0) SXFunction
    %  >> f = Function('f', {x}, {r});
    %  >> f(2)
    %  5.9093
    %  >> r = matrix_expand(e, {sx});
    %  >> r.dep(0).which_function()
    %  expand_tmp_matrix_expand:(i0,i1)->(o0) SXFunction
    %  
    %
    %See also: Function.expand
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_rb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4020
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4020-L4023 
    %
  [varargout{1:nargout}] = casadiMEX(1004, varargin{:});
end
