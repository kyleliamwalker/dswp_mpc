function varargout = has_linsol(varargin)
    %HAS_LINSOL Check if a linear solver plugin is available.
    %
    %  bool = HAS_LINSOL(char name)
    %
    %
    %Tries to load the plugin ``name`` if it is not loaded yet; false when it is
    %not found.
    %
    %::
    %
    %  >> has_linsol('qr'), has_linsol('no_such_plugin')
    %  1
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pm
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.hpp#L232
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/linsol.cpp#L232-L234
    %
    %
  [varargout{1:nargout}] = casadiMEX(954, varargin{:});
end
