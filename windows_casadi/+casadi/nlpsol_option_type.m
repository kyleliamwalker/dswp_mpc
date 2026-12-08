function varargout = nlpsol_option_type(varargin)
    %NLPSOL_OPTION_TYPE Get the type of an option of an NLP solver plugin.
    %
    %  char = NLPSOL_OPTION_TYPE(char name, char op)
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
    %    Type name such as "OT_INT", "OT_BOOL", "OT_DICT"
    %
    %::
    %
    %  >> nlpsol_option_type('sqpmethod', 'max_iter')
    %  OT_INT
    %  >> nlpsol_option_type('ipopt', 'ipopt')
    %  OT_DICT
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1t6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L935
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L935-L937
    %
    %
  [varargout{1:nargout}] = casadiMEX(899, varargin{:});
end
