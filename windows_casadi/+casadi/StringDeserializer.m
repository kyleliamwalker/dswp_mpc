classdef  StringDeserializer < casadi.DeserializerBase
    %STRINGDESERIALIZER 
    %
    %
    %
  methods
    function self = StringDeserializer(varargin)
    %STRINGDESERIALIZER Advanced deserialization of CasADi objects.
    %
    %  new_obj = STRINGDESERIALIZER()
    %
    %
    %
    %
    %See also: StringDeserializer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7r
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/serializer.hpp#L274
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/serializer.cpp#L115-L118
    %
    %
      self@casadi.DeserializerBase(SwigRef.Null);
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(1326, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1327, self);
          self.SwigClear();
        end
    end
    function varargout = decode(self,varargin)
    %DECODE Sets the string to deserialize objects from.
    %
    %  DECODE(self, char string)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7s
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/serializer.hpp#L281
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/serializer.cpp#L92-L98
    %
    %
      [varargout{1:nargout}] = casadiMEX(1328, self, varargin{:});
    end
  end
  methods(Static)
  end
end
