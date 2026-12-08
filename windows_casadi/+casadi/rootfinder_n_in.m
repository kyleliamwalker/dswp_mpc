function varargout = rootfinder_n_in(varargin)
    %ROOTFINDER_N_IN Number of rootfinder inputs.
    %
    %  int = ROOTFINDER_N_IN()
    %
    %
    %::
    %
    %  >> rootfinder_n_in()
    %  2
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_1u2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.hpp#L64
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/rootfinder.cpp#L64-L66
    %
    %
  [varargout{1:nargout}] = casadiMEX(931, varargin{:});
end
