function varargout = has_blas(varargin)
    %HAS_BLAS 
    %
    %  bool = HAS_BLAS(char name)
    %
    %
  [varargout{1:nargout}] = casadiMEX(1250, varargin{:});
end
