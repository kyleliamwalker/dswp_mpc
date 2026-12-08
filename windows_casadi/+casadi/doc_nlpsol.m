function varargout = doc_nlpsol(varargin)
    %DOC_NLPSOL Get the documentation string of an NLP solver plugin.
    %
    %  char = DOC_NLPSOL(char name)
    %
    %
    %The text includes the plugin-specific option table.
    %
    %::
    %
    %  >> contains(doc_nlpsol('sqpmethod'), 'max_iter')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pd
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L44
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L44-L46 
    %
  [varargout{1:nargout}] = casadiMEX(903, varargin{:});
end
