function varargout = has_onnxbackend(varargin)
    %HAS_ONNXBACKEND Check if a given ONNX runtime backend is available.
    %
    %  bool = HAS_ONNXBACKEND(char solver)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2j8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/onnx_function.hpp#L38
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/onnx_function.cpp#L38-L40
    %
    %
  [varargout{1:nargout}] = casadiMEX(904, varargin{:});
end
