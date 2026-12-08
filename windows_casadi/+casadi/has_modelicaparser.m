function varargout = has_modelicaparser(varargin)
    %HAS_MODELICAPARSER Check if a particular plugin is available.
    %
    %  bool = HAS_MODELICAPARSER(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/modelica_parser.hpp#L60
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/modelica_parser.cpp#L60-L62
    %
    %
  [varargout{1:nargout}] = casadiMEX(982, varargin{:});
end
