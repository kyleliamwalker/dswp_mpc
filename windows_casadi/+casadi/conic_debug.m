function varargout = conic_debug(varargin)
    %CONIC_DEBUG Generate native code in the interfaced language for debugging, to a stream.
    %
    %  CONIC_DEBUG(Function f, std::ostream & file)
    %  CONIC_DEBUG(Function f, char filename)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2oh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L54
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L54-L58 
    %
    %.......
    %
    %::
    %
    %  CONIC_DEBUG(Function f, std::ostream & file)
    %
    %
    %
    %Generate native code in the interfaced language for debugging, to a stream.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2oh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L54
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L54-L58 
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  CONIC_DEBUG(Function f, char filename)
    %
    %
    %
    %Generate native code in the interfaced language for debugging.
    %
    %Writes a standalone problem description in the solver's own language (e.g. a
    %script for the solver's native API) for a Function created by conic. Only
    %some plugins implement this; the others raise an error.
    %
    %
    %
    %Parameters:
    %    f: Function created by conic (not qpsol)
    %    filename: Output file name
    %
    %::
    %
    %  >> C = conic('C', 'qrqp', struct('h', Sparsity.dense(1)), struct('print_header', false));
    %  >> fn = [tempname '.txt'];
    %  >> try, conic_debug(C, fn); catch e, msg = e.message; end
    %  >> contains(msg, 'generateNativeCode not defined')
    %  1
    %  >> delete(fn)
    %  
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2og
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.hpp#L49
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/conic.cpp#L49-L52 
    %
    %.............
    %
    %
  [varargout{1:nargout}] = casadiMEX(891, varargin{:});
end
