function varargout = event_out(varargin)
    %EVENT_OUT Get the output scheme of an event transition function.
    %
    %  {char} = EVENT_OUT()
    %
    %
    %Returns the names of the outputs of a transition Function: post_x, post_z,
    %the values of x and z right after the event.
    %
    %::
    %
    %  >> event_out()
    %  post_x
    %  post_z
    %  
    %
    %See also: event_in
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2b5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.hpp#L260
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/integrator.cpp#L260-L262
    %
    %
  [varargout{1:nargout}] = casadiMEX(878, varargin{:});
end
