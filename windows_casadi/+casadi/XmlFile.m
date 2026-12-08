classdef  XmlFile < casadi.SharedObject & casadi.PrintableCommon & SwigRef
    %XMLFILE XML parser.
    %
    %
    %
    %Can be used for parsing XML files into CasADi data structures.
    %
    %
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7k
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1240, self);
          self.SwigClear();
        end
    end
    function self = XmlFile(varargin)
    %XMLFILE 
    %
    %  new_obj = XMLFILE()
    %  new_obj = XMLFILE(char name)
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
        tmp = casadiMEX(1243, varargin{:});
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
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7l
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/xml_file.hpp#L54
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/xml_file.hpp#L54-L54
    %
    %
     [varargout{1:nargout}] = casadiMEX(1239, varargin{:});
    end
    function varargout = load_plugin(varargin)
    %LOAD_PLUGIN Load a plugin dynamically.
    %
    %  LOAD_PLUGIN(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/xml_file.hpp#L66
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/xml_file.cpp#L56-L58
    %
    %
     [varargout{1:nargout}] = casadiMEX(1241, varargin{:});
    end
    function varargout = doc(varargin)
    %DOC Get solver specific documentation.
    %
    %  char = DOC(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/xml_file.hpp#L69
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/xml_file.cpp#L60-L62
    %
    %
     [varargout{1:nargout}] = casadiMEX(1242, varargin{:});
    end
  end
end
