function varargout = rootfinder_option_info(varargin)
    %ROOTFINDER_OPTION_INFO Get the documentation string of an option of a rootfinder plugin.
    %
    %  char = ROOTFINDER_OPTION_INFO(char name, char op)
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
    %  >> rootfinder_option_info('newton', 'abstol')
    %  Stopping criterion tolerance on max(|F|)
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1u6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.hpp#L95
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.cpp#L95-L97
    %
    %
  [varargout{1:nargout}] = casadiMEX(935, varargin{:});
end
