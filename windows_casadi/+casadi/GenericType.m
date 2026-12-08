classdef  GenericType < casadi.PrintableCommon & SwigRef
    %GENERICTYPE Generic data type, can hold different types such as bool, casadi_int,
    %
    %
    %std::string etc.
    %
    %
    %
    %Authors: Joel Andersson
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_17n
    %
    %
    %
  methods
    function varargout = serialize(self,varargin)
    %SERIALIZE Serialize an object.
    %
    %  SERIALIZE(self, casadi::SerializingStream & s)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_17r
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_type.hpp#L249
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_type.cpp#L773-L776
    %
    %
      [varargout{1:nargout}] = casadiMEX(46, self, varargin{:});
    end
    function self = GenericType(varargin)
    %GENERICTYPE 
    %
    %  new_obj = GENERICTYPE()
    %
    %
      self@casadi.PrintableCommon(SwigRef.Null);
      if nargin == 0 && ~isempty(self.swigPtr)
        return
      end
      if nargin==1 && strcmp(class(varargin{1}),'SwigRef')
        if ~isnull(varargin{1})
          self.swigPtr = varargin{1}.swigPtr;
        end
      else
        tmp = casadiMEX(48, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(49, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
    function varargout = deserialize(varargin)
    %DESERIALIZE Deserialize with type disambiguation.
    %
    %  GenericType = DESERIALIZE(casadi::DeserializingStream & s)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_17s
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_type.hpp#L254
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/generic_type.cpp#L778-L820
    %
    %
     [varargout{1:nargout}] = casadiMEX(47, varargin{:});
    end
  end
end
