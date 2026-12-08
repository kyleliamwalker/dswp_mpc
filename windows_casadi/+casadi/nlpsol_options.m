function varargout = nlpsol_options(varargin)
    %NLPSOL_OPTIONS Get all options of an NLP solver plugin.
    %
    %  {char} = NLPSOL_OPTIONS(char name)
    %
    %
    %Returns the names of the plugin-specific options only; the options shared by
    %all plugins (e.g. "print_time", "calc_lam_x") are not included. Raises
    %an error for an unknown plugin.
    %
    %::
    %
    %  >> opts = cellstr(nlpsol_options('sqpmethod'));
    %  >> ismember({'max_iter', 'qpsol', 'print_time'}, opts)
    %  1 1 0
    %  
    %
    %See also: nlpsol_option_type, nlpsol_option_info
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1t5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L931
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L931-L933
    %
    %
  [varargout{1:nargout}] = casadiMEX(898, varargin{:});
end
