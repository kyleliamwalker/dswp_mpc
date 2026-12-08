function varargout = stop_diff(varargin)
    %STOP_DIFF Stop derivatives of an expression with respect to all its symbolic
    %
    %  MX = STOP_DIFF(MX expr, int order)
    %  MX = STOP_DIFF(MX expr, MX var, int order)
    %
    %variables.
    %
    %Wraps ``expr`` in a non-inlined Function call whose derivatives of the given
    %order are declared zero. The value is unchanged. With ``order`` 1 the
    %expression is treated as a constant by all differentiation; with ``order`` 2
    %first derivatives are propagated normally but second derivatives are zero.
    %Other orders raise an error.
    %
    %::
    %
    %  >> x = MX.sym('x');
    %  >> e = x * stop_diff(x^2, 1);
    %  >> f = Function('f', {x}, {e, jacobian(e, x)});
    %  >> [v, J] = f(3);
    %  >> v, J
    %  27
    %  9
    %  
    %
    %See also: no_grad, no_hess
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_25l
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4496
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4496-L4498 
    %
  [varargout{1:nargout}] = casadiMEX(1008, varargin{:});
end
