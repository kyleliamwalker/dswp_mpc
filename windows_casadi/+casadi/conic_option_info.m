function varargout = conic_option_info(varargin)
    %CONIC_OPTION_INFO Get the documentation string of an option of a QP solver plugin.
    %
    %  char = CONIC_OPTION_INFO(char name, char op)
    %
    %
    %
    %
    %Parameters:
    %    name: Plugin name
    %    op: Option name; an unknown option raises an error
    %
    %::
    %
    %  >> conic_option_info('qrqp', 'max_iter')
    %  Maximum number of iterations [1000].
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1em
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L612
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L612-L614
    %
    %
  [varargout{1:nargout}] = casadiMEX(887, varargin{:});
end
