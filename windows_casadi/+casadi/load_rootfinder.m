function varargout = load_rootfinder(varargin)
    %LOAD_ROOTFINDER Explicitly load a rootfinder plugin.
    %
    %  LOAD_ROOTFINDER(char name)
    %
    %
    %Normally plugins are loaded on first use; this raises an error when the
    %plugin cannot be found.
    %
    %::
    %
    %  >> try, load_rootfinder('no_such_plugin'); catch e, msg = e.message; end
    %  >> contains(msg, 'no_such_plugin')
    %  1
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2nh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.hpp#L103
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.cpp#L103-L105
    %
    %
  [varargout{1:nargout}] = casadiMEX(937, varargin{:});
end
