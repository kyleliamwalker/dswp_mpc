function varargout = event_in(varargin)
    %EVENT_IN Get the input scheme of an event transition function.
    %
    %  {char} = EVENT_IN()
    %
    %
    %Returns the names of the inputs of the Function passed as option
    %"transition" to integrator: index (of the triggered "zero" indicator),
    %t, x, z, p, u.
    %
    %::
    %
    %  >> event_in()
    %  index
    %  t
    %  x
    %  z
    %  p
    %  u
    %  
    %
    %See also: event_out
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2b4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L256
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L256-L258
    %
    %
  [varargout{1:nargout}] = casadiMEX(877, varargin{:});
end
