function varargout = nlpsol_option_info(varargin)
    %NLPSOL_OPTION_INFO Get the documentation string of an option of an NLP solver plugin.
    %
    %  char = NLPSOL_OPTION_INFO(char name, char op)
    %
    %
    %
    %
    %Parameters:
    %    name: Plugin name
    %    op: Option name; an unknown option raises an error
    %
    %::
    %
    %  >> nlpsol_option_info('sqpmethod', 'max_iter')
    %  Maximum number of SQP iterations
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1t7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.hpp#L939
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/nlpsol.cpp#L939-L941
    %
    %
  [varargout{1:nargout}] = casadiMEX(900, varargin{:});
end
