function varargout = has_rootfinder(varargin)
    %HAS_ROOTFINDER Check if a rootfinder plugin is available.
    %
    %  bool = HAS_ROOTFINDER(char name)
    %
    %
    %Tries to load the plugin ``name`` if it is not loaded yet; false when it is
    %not found.
    %
    %::
    %
    %  >> has_rootfinder('newton'), has_rootfinder('no_such_plugin')
    %  1
    %  0
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ng
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.hpp#L99
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.cpp#L99-L101
    %
    %
  [varargout{1:nargout}] = casadiMEX(936, varargin{:});
end
