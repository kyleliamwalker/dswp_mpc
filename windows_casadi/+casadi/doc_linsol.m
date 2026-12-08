function varargout = doc_linsol(varargin)
    %DOC_LINSOL Get the documentation string of a linear solver plugin.
    %
    %  char = DOC_LINSOL(char name)
    %
    %
    %The text includes the plugin-specific option table.
    %
    %::
    %
    %  >> contains(doc_linsol('qr'), 'QR')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2po
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L240
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L240-L242
    %
    %
  [varargout{1:nargout}] = casadiMEX(956, varargin{:});
end
