classdef  FileDeserializer < casadi.DeserializerBase
    %FILEDESERIALIZER 
    %
    %
    %
  methods
    function self = FileDeserializer(varargin)
    %FILEDESERIALIZER Advanced deserialization of CasADi objects.
    %
    %  new_obj = FILEDESERIALIZER()
    %
    %
    %
    %
    %See also: FileSerializer
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_7t
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/serializer.hpp#L291
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/serializer.cpp#L108-L113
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
        tmp = casadiMEX(1329, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1330, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
  end
end
