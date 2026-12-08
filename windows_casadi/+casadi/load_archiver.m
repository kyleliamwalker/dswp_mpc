function varargout = load_archiver(varargin)
    %LOAD_ARCHIVER Explicitly load a plugin dynamically.
    %
    %  LOAD_ARCHIVER(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/archiver.hpp#L42
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/archiver.cpp#L42-L44
    %
    %
  [varargout{1:nargout}] = casadiMEX(1245, varargin{:});
end
