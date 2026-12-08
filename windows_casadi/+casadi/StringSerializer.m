classdef  StringSerializer < casadi.SerializerBase
    %STRINGSERIALIZER 
    %
    %
    %
  methods
    function self = StringSerializer(varargin)
    %STRINGSERIALIZER Advanced serialization of CasADi objects.
    %
    %  new_obj = STRINGSERIALIZER()
    %
    %
    %This class is intended for advanced users that want to circumvent the
    %restrictions of standard pickling/matlab save load, ie no raw SX/MX symbols
    %allowed.
    %
    %::
    %
    %  >> x = SX.sym('x');
    %  >> s = StringSerializer();
    %  >> s.pack(x);
    %  >> s.pack(sin(x));
    %  >> data = s.encode();
    %  >> s = StringDeserializer(data);
    %  >> a = s.unpack();
    %  >> b = s.unpack();
    %  >> a, b
    %  x
    %  sin(x)
    %  
    %
    %Note: Saving SX/MX objects individually has a substantial overhead (both
    %time and length of encoded string). You are encouraged to use the
    %vector/list variants of 'save' for SX/MX to reduce the overhead.
    %
    %
    %
    %See also: Function::save, Function::serialize, StringDeserializer,
    %FileSerializer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7o
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/serializer.hpp#L244
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/serializer.cpp#L38-L40
    %
    %
      self@casadi.SerializerBase(SwigRef.Null);
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(1321, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1322, self);
          self.SwigClear();
        end
    end
    function varargout = encode(self,varargin)
    %ENCODE Returns a string that holds the serialized objects.
    %
    %  char = ENCODE(self)
    %
    %
    %As a side effect, this method clears the internal buffer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7p
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/serializer.hpp#L252
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/serializer.cpp#L86-L91
    %
    %
      [varargout{1:nargout}] = casadiMEX(1323, self, varargin{:});
    end
  end
  methods(Static)
  end
end
