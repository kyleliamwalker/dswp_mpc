classdef  Resource < casadi.SharedObject & casadi.PrintableCommon & SwigRef
    %RESOURCE RAII class for reading from a zip file.
    %
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2cn
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function varargout = path(self,varargin)
    %PATH Get path for a consumer.
    %
    %  char = PATH(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.hpp#L83
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.cpp#L70-L72
    %
    %
      [varargout{1:nargout}] = casadiMEX(1461, self, varargin{:});
    end
    function varargout = serialize(self,varargin)
    %SERIALIZE Serialize an object.
    %
    %  SERIALIZE(self, casadi::SerializingStream & s)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2cq
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.hpp#L88
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.cpp#L78-L80
    %
    %
      [varargout{1:nargout}] = casadiMEX(1462, self, varargin{:});
    end
    function varargout = change_option(self,varargin)
    %CHANGE_OPTION Change option after object creation for debugging.
    %
    %  CHANGE_OPTION(self, char option_name, GenericType option_value)
    %
    %
    %This is only possible for a selected number of options that do not change
    %the numerical results of the comput
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2d4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.hpp#L96
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.cpp#L74-L76
    %
    %
      [varargout{1:nargout}] = casadiMEX(1463, self, varargin{:});
    end
    function self = Resource(varargin)
    %RESOURCE 
    %
    %  new_obj = RESOURCE()
    %  new_obj = RESOURCE(char path)
    %
    %
    %.......
    %
    %::
    %
    %  RESOURCE()
    %
    %
    %
    %Default constructor.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.hpp#L56
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.cpp#L32-L33
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  RESOURCE(char path)
    %
    %
    %
    %Initialize with a path.
    %
    %If the path is a directory or empty, the path is passed through to the
    %consumer. Otherwise, the zip file is extracted to a temporary directory.
    %
    %Upon destruction, the temporary directory is removed.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2co
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.hpp#L54
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.cpp#L35-L42
    %
    %
    %.............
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
        tmp = casadiMEX(1465, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1466, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
    function varargout = type_name(varargin)
    %TYPE_NAME Readable name of the public class.
    %
    %  char = TYPE_NAME()
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.hpp#L59
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.hpp#L59-L59
    %
    %
     [varargout{1:nargout}] = casadiMEX(1459, varargin{:});
    end
    function varargout = test_cast(varargin)
    %TEST_CAST Check if a particular cast is allowed.
    %
    %  bool = TEST_CAST(casadi::SharedObjectInternal const * ptr)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.hpp#L62
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.cpp#L62-L64
    %
    %
     [varargout{1:nargout}] = casadiMEX(1460, varargin{:});
    end
    function varargout = deserialize(varargin)
    %DESERIALIZE Deserialize with type disambiguation.
    %
    %  Resource = DESERIALIZE(casadi::DeserializingStream & s)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2cr
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.hpp#L102
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/resource.cpp#L82-L84
    %
    %
     [varargout{1:nargout}] = casadiMEX(1464, varargin{:});
    end
  end
end
