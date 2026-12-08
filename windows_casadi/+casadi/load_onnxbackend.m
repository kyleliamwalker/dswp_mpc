function varargout = load_onnxbackend(varargin)
    %LOAD_ONNXBACKEND Load an ONNX runtime backend.
    %
    %  LOAD_ONNXBACKEND(char solver)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2j9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/onnx_function.hpp#L42
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/onnx_function.cpp#L42-L44
    %
    %
  [varargout{1:nargout}] = casadiMEX(905, varargin{:});
end
