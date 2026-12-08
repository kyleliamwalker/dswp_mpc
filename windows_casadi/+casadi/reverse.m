function varargout = reverse(varargin)
    %REVERSE Reverse directional derivative.
    %
    %  {{DM}} = REVERSE({DM} ex, {DM} arg, {{DM}} v, struct opts)
    %  {{SX}} = REVERSE({SX} ex, {SX} arg, {{SX}} v, struct opts)
    %  {{MX}} = REVERSE({MX} ex, {MX} arg, {{MX}} v, struct opts)
    %
    %
    %For each adjoint seed v[d] (a list with one seed per entry of ``ex``, with
    %matching shapes), computes the adjoint sensitivities with respect to every
    %entry of ``arg:`` the result is a list over directions of lists over
    %``arg``. Not defined for DM.
    %
    %
    %
    %Parameters:
    %    ex: List of expressions
    %    arg: List of symbolic expressions
    %    v: List of directions, each a list of seeds matching ``ex``
    %    opts: Options, see jacobian
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> r = reverse({x*y, x^2}, {x, y}, {{1, 0}});
    %  >> r{1}{1}, r{1}{2}
    %  y
    %  x
    %  >> r = reverse({x*y, x^2}, {x, y}, {{1, 1}});
    %  >> r{1}{1}, r{1}{2}
    %  ((2.*x)+y)
    %  x
    %  
    %
    %See also: forward, jtimes, gradient, Function::reverse
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cy
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3792
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3792-L3796
    %
    %
  [varargout{1:nargout}] = casadiMEX(997, varargin{:});
end
