function varargout = no_grad(varargin)
    %NO_GRAD Treat an expression as constant for differentiation (stop first derivatives)
    %
    %  MX = NO_GRAD(MX expr)
    %
    %
    %Same as stop_diff(expr, 1): the value is unchanged but all derivatives with
    %respect to the symbols in ``expr`` are zero.
    %
    %::
    %
    %  >> x = MX.sym('x');
    %  >> y = no_grad(x^2); J = jacobian(y, x);
    %  >> f = Function('f', {x}, {y});
    %  >> f(3), J.nnz()
    %  9
    %  0
    %  >> f = Function('f', {x}, {jacobian(x * y, x)});
    %  >> f(3)
    %  9
    %  
    %
    %See also: stop_diff, no_hess
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_25m
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4544
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4544-L4546 
    %
  [varargout{1:nargout}] = casadiMEX(1011, varargin{:});
end
