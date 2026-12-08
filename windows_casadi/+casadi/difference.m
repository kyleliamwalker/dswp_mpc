function varargout = difference(varargin)
    %DIFFERENCE Return all elements of ``a`` that do not occur in ``b``, preserving order.
    %
    %  {MX} = DIFFERENCE({MX} a, {MX} b)
    %
    %
    %Comparison is by node identity, not by value: two separately built
    %expressions with the same formula are different nodes. Duplicates in ``a``
    %are kept.
    %
    %::
    %
    %  >> x = MX.sym('x'); y = MX.sym('y');
    %  >> d = difference({x, y, x}, {y});
    %  >> numel(d), d{1}, d{2}
    %  2
    %  x
    %  x
    %  >> d = difference({x + 1}, {x + 1});
    %  >> numel(d), d{1}
    %  1
    %  (1+x)
    %  
    %
    %See also: symvar
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2qm
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4674
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L4674-L4676 
    %
  [varargout{1:nargout}] = casadiMEX(1009, varargin{:});
end
