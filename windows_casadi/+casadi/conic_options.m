function varargout = conic_options(varargin)
    %CONIC_OPTIONS Get all options of a QP solver plugin.
    %
    %  {char} = CONIC_OPTIONS(char name)
    %
    %
    %Returns the names of the plugin-specific options only; the options shared by
    %all plugins (e.g. "print_time", "discrete") are not included. Raises an
    %error for an unknown plugin.
    %
    %::
    %
    %  >> opts = cellstr(conic_options('qrqp'));
    %  >> ismember({'max_iter', 'discrete'}, opts)
    %  1 0
    %  
    %
    %See also: conic_option_type, conic_option_info
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1ek
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L604
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L604-L606
    %
    %
  [varargout{1:nargout}] = casadiMEX(885, varargin{:});
end
