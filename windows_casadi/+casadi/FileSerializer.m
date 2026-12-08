classdef  FileSerializer < casadi.SerializerBase
    %FILESERIALIZER 
    %
    %
    %
  methods
    function self = FileSerializer(varargin)
    %FILESERIALIZER Advanced serialization of CasADi objects.
    %
    %  new_obj = FILESERIALIZER()
    %
    %
    %
    %
    %See also: StringSerializer, FileDeserializer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7q
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/serializer.hpp#L262
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/serializer.cpp#L42-L46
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
        tmp = casadiMEX(1324, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1325, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
  end
end
