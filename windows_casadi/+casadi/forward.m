function varargout = forward(varargin)
    %FORWARD Forward directional derivative.
    %
    %  {{DM}} = FORWARD({DM} ex, {DM} arg, {{DM}} v, struct opts)
    %  {{SX}} = FORWARD({SX} ex, {SX} arg, {{SX}} v, struct opts)
    %  {{MX}} = FORWARD({MX} ex, {MX} arg, {{MX}} v, struct opts)
    %
    %
    %For each seed direction v[d] (a list with one seed per entry of ``arg``,
    %with matching shapes), computes the forward sensitivities of every entry of
    %``ex:`` the result is a list over directions of lists over ``ex``,
    %containing jtimes(ex[i], arg, v[d]) summed over all arguments. Not defined
    %for DM.
    %
    %
    %
    %Parameters:
    %    ex: List of expressions
    %    arg: List of symbolic expressions
    %    v: List of directions, each a list of seeds matching ``arg``
    %    opts: Options, see jacobian
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> r = forward({x*y, x^2}, {x, y}, {{1, 0}});
    %  >> r{1}{1}, r{1}{2}
    %  y
    %  (2.*x)
    %  >> r = forward({x*y, x^2}, {x, y}, {{1, 0}, {0, 1}});
    %  >> r{2}{1}, r{2}{2}
    %  x
    %  0
    %  
    %
    %See also: reverse, jtimes, Function::forward
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1cx
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3735
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L3735-L3739
    %
    %
  [varargout{1:nargout}] = casadiMEX(996, varargin{:});
end
