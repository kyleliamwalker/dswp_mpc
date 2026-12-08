function varargout = rootfinder_option_type(varargin)
    %ROOTFINDER_OPTION_TYPE Get the type of an option of a rootfinder plugin.
    %
    %  char = ROOTFINDER_OPTION_TYPE(char name, char op)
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
    %    Type name such as "OT_INT", "OT_DOUBLE", "OT_BOOL"
    %
    %::
    %
    %  >> rootfinder_option_type('newton', 'max_iter')
    %  OT_INT
    %  >> rootfinder_option_type('newton', 'abstol')
    %  OT_DOUBLE
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1u5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.hpp#L91
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.cpp#L91-L93
    %
    %
  [varargout{1:nargout}] = casadiMEX(934, varargin{:});
end
