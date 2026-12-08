function varargout = load_dple(varargin)
    %LOAD_DPLE Explicitly load a plugin dynamically.
    %
    %  LOAD_DPLE(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dple.hpp#L35
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/dple.cpp#L35-L37 
    %
  [varargout{1:nargout}] = casadiMEX(963, varargin{:});
end
