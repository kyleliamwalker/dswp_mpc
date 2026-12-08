function varargout = doc_rootfinder(varargin)
    %DOC_ROOTFINDER Get the documentation string of a rootfinder plugin.
    %
    %  char = DOC_ROOTFINDER(char name)
    %
    %
    %The text includes the plugin-specific option table.
    %
    %::
    %
    %  >> contains(doc_rootfinder('newton'), 'newton iterations')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ni
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.hpp#L107
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.cpp#L107-L109
    %
    %
  [varargout{1:nargout}] = casadiMEX(938, varargin{:});
end
