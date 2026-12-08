function varargout = external_transform(varargin)
    %EXTERNAL_TRANSFORM Apply a transformation defined externally.
    %
    %  Function = EXTERNAL_TRANSFORM(char name, char op, Function f, struct opts)
    %
    %
    %
    %
    %Parameters:
    %    name: Name of the shared library
    %    op: Name of the operation
    %    f: Function to transform
    %    opts: Options Extra doc: https://github.com/casadi/casadi/wiki/L_27i
    %
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/tools.hpp#L44
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/tools.cpp#L44-L76 
    %
  [varargout{1:nargout}] = casadiMEX(1101, varargin{:});
end
