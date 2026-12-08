function varargout = doc_conic(varargin)
    %DOC_CONIC Get the documentation string of a QP solver plugin.
    %
    %  char = DOC_CONIC(char name)
    %
    %
    %The text includes the plugin-specific option table.
    %
    %::
    %
    %  >> contains(doc_conic('qrqp'), 'active-set')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2of
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L40
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L40-L42 
    %
  [varargout{1:nargout}] = casadiMEX(890, varargin{:});
end
