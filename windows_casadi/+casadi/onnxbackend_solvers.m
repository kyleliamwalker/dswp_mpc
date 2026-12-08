function varargout = onnxbackend_solvers(varargin)
    %ONNXBACKEND_SOLVERS List available ONNX runtime backends.
    %
    %  {char} = ONNXBACKEND_SOLVERS()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ja
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/onnx_function.hpp#L46
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/onnx_function.cpp#L46-L50
    %
    %
  [varargout{1:nargout}] = casadiMEX(906, varargin{:});
end
