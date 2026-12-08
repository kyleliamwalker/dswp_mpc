function varargout = rootfinder_options(varargin)
    %ROOTFINDER_OPTIONS Get all options of a rootfinder plugin.
    %
    %  {char} = ROOTFINDER_OPTIONS(char name)
    %
    %
    %Returns the names of the plugin-specific options only; the options shared by
    %all plugins (e.g. "linear_solver", "error_on_fail") are not included.
    %Raises an error for an unknown plugin.
    %
    %::
    %
    %  >> opts = cellstr(rootfinder_options('newton'));
    %  >> ismember({'max_iter', 'abstol', 'linear_solver'}, opts)
    %  1 1 0
    %  
    %
    %See also: rootfinder_option_type, rootfinder_option_info
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1u4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.hpp#L87
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.cpp#L87-L89
    %
    %
  [varargout{1:nargout}] = casadiMEX(933, varargin{:});
end
