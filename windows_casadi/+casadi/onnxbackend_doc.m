function varargout = onnxbackend_doc(varargin)
    %ONNXBACKEND_DOC Get documentation for an ONNX runtime backend.
    %
    %  char = ONNXBACKEND_DOC(char solver)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2jb
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/onnx_function.hpp#L52
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/onnx_function.cpp#L52-L54
    %
    %
  [varargout{1:nargout}] = casadiMEX(907, varargin{:});
end
