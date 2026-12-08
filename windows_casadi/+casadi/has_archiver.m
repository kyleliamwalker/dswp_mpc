function varargout = has_archiver(varargin)
    %HAS_ARCHIVER Check if a particular plugin is available.
    %
    %  bool = HAS_ARCHIVER(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/archiver.hpp#L38
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/archiver.cpp#L38-L40
    %
    %
  [varargout{1:nargout}] = casadiMEX(1244, varargin{:});
end
