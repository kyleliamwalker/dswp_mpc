function varargout = has_nlpsol(varargin)
    %HAS_NLPSOL Check if an NLP solver plugin is available.
    %
    %  bool = HAS_NLPSOL(char name)
    %
    %
    %Tries to load the plugin ``name`` if it is not loaded yet; false when it is
    %not found.
    %
    %::
    %
    %  >> has_nlpsol('ipopt'), has_nlpsol('no_such_plugin')
    %  1
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2pb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L36
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L36-L38 
    %
  [varargout{1:nargout}] = casadiMEX(901, varargin{:});
end
