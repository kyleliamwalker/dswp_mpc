function varargout = no_hess(varargin)
    %NO_HESS Stop second derivatives of an expression wrt all its symbolic variables.
    %
    %  MX = NO_HESS(MX expr)
    %
    %
    %Same as stop_diff(expr, 2): first derivatives are exact, the Hessian
    %contribution is zero. Useful for Gauss-Newton-type Hessians.
    %
    %::
    %
    %  >> x = MX.sym('x');
    %  >> y = no_hess(x^3);
    %  >> f = Function('f', {x}, {jacobian(y, x)});
    %  >> [H, g] = hessian(y, x);
    %  >> f(2), H.nnz()
    %  12
    %  0
    %  
    %
    %See also: stop_diff, no_grad
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_25n
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4586
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4586-L4588 
    %
  [varargout{1:nargout}] = casadiMEX(1010, varargin{:});
end
