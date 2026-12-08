classdef  CodeGenerator < SwigRef
    %CODEGENERATOR Helper class for C code generation.
    %
    %
    %
    %
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_ru
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function self = CodeGenerator(varargin)
    %CODEGENERATOR Constructor.
    %
    %  new_obj = CODEGENERATOR()
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/code_generator.hpp#L47
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/code_generator.cpp#L38-L227
    %
    %
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(985, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function varargout = add(self,varargin)
    %ADD Add a function (name generated)
    %
    %  ADD(self, Function f, bool with_jac_sparsity)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/code_generator.hpp#L50
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/code_generator.cpp#L399-L444
    %
    %
      [varargout{1:nargout}] = casadiMEX(986, self, varargin{:});
    end
    function varargout = dump(self,varargin)
    %DUMP Generate a file, return code as string.
    %
    %  char = DUMP(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/code_generator.hpp#L58
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/code_generator.cpp#L446-L450
    %
    %
      [varargout{1:nargout}] = casadiMEX(987, self, varargin{:});
    end
    function varargout = generate(self,varargin)
    %GENERATE Generate file(s)
    %
    %  char = GENERATE(self, char prefix)
    %
    %
    %The "prefix" argument will be prepended to the generated files and may be
    %a directory or a file prefix. returns the filename
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_rv
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/code_generator.hpp#L67
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/code_generator.cpp#L533-L604
    %
    %
      [varargout{1:nargout}] = casadiMEX(988, self, varargin{:});
    end
    function varargout = add_include(self,varargin)
    %ADD_INCLUDE Add an include file optionally using a relative path "..." instead of an
    %
    %  ADD_INCLUDE(self, char new_include, bool relative_path, char use_ifdef)
    %
    %absolute path <...>
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/code_generator.hpp#L70
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/code_generator.cpp#L1269-L1289
    %
    %
      [varargout{1:nargout}] = casadiMEX(989, self, varargin{:});
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(990, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
  end
end
