function varargout = shared(varargin)
    %SHARED Extract shared subexpressions from an set of expressions.
    %
    %  [{DM} OUTPUT1, {DM} OUTPUT2, {DM} OUTPUT3] = SHARED({DM} ex, char v_prefix, char v_suffix)
    %  [{SX} OUTPUT1, {SX} OUTPUT2, {SX} OUTPUT3] = SHARED({SX} ex, char v_prefix, char v_suffix)
    %  [{MX} OUTPUT1, {MX} OUTPUT2, {MX} OUTPUT3] = SHARED({MX} ex, char v_prefix, char v_suffix)
    %
    %
    %Same as extract with the options lift_shared true and lift_calls false:
    %every node that is used more than once is replaced by a new symbol named
    %``v_prefix`` + counter
    %
    %- ``v_suffix``. In Python the call is shared(ex, v_prefix, v_suffix) -> (ex,
    %v, vdef).
    %
    %::
    %
    %  >> x = SX.sym('x'); y = SX.sym('y');
    %  >> e = x + y;
    %  >> [ex, v, vdef] = shared({sin(e)*cos(e) + e});
    %  >> ex{1}, v{1}, vdef{1}
    %  ((sin(v_0)*cos(v_0))+v_0)
    %  v_0
    %  (x+y)
    %  >> [ex, v, vdef] = shared({sin(e), cos(e)}, 'w_', '_s');
    %  >> ex{1}, ex{2}, v{1}
    %  sin(w_0_s)
    %  cos(w_0_s)
    %  w_0_s
    %  
    %
    %See also: extract, cse
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1d6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4721
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_matrix.hpp#L4721-L4727
    %
    %
  [varargout{1:nargout}] = casadiMEX(1002, varargin{:});
end
