classdef  ModelicaParser < casadi.SharedObject & casadi.PrintableCommon & SwigRef
    %MODELICAPARSER Modelica parser.
    %
    %
    %
    %Can be used for parsing Modelica files into CasADi data structures.
    %
    %
    %
    %Authors: Joris Gillis
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2j3
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(977, self);
          self.SwigClear();
        end
    end
    function varargout = parse(self,varargin)
    %PARSE 
    %
    %  PARSE(self, char filename, char output_dir)
    %
    %
      [varargout{1:nargout}] = casadiMEX(980, self, varargin{:});
    end
    function self = ModelicaParser(varargin)
    %MODELICAPARSER 
    %
    %  new_obj = MODELICAPARSER()
    %  new_obj = MODELICAPARSER(char name)
    %
    %
      self@casadi.SharedObject(SwigRef.Null);
      self@casadi.PrintableCommon(SwigRef.Null);
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(981, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
  end
  methods(Static)
    function varargout = type_name(varargin)
    %TYPE_NAME Get type name.
    %
    %  char = TYPE_NAME()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2j4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/modelica_parser.hpp#L53
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/modelica_parser.hpp#L53-L53
    %
    %
     [varargout{1:nargout}] = casadiMEX(976, varargin{:});
    end
    function varargout = load_plugin(varargin)
    %LOAD_PLUGIN Load a plugin dynamically.
    %
    %  LOAD_PLUGIN(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/modelica_parser.hpp#L65
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/modelica_parser.cpp#L52-L54
    %
    %
     [varargout{1:nargout}] = casadiMEX(978, varargin{:});
    end
    function varargout = doc(varargin)
    %DOC Get solver specific documentation.
    %
    %  char = DOC(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/modelica_parser.hpp#L68
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/modelica_parser.cpp#L56-L58
    %
    %
     [varargout{1:nargout}] = casadiMEX(979, varargin{:});
    end
  end
end
