function varargout = conic_option_type(varargin)
    %CONIC_OPTION_TYPE Get the type of an option of a QP solver plugin.
    %
    %  char = CONIC_OPTION_TYPE(char name, char op)
    %
    %
    %
    %
    %Parameters:
    %    name: Plugin name
    %    op: Option name; an unknown option raises an error
    %
    %
    %
    %Returns:
    %    Type name such as "OT_INT", "OT_BOOL", "OT_STRING"
    %
    %::
    %
    %  >> conic_option_type('qrqp', 'max_iter'), conic_option_type('qrqp', 'print_iter')
    %  OT_INT
    %  OT_BOOL
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1el
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L608
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L608-L610
    %
    %
  [varargout{1:nargout}] = casadiMEX(886, varargin{:});
end
