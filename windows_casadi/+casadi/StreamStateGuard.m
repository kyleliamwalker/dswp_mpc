classdef  StreamStateGuard < SwigRef
    %STREAMSTATEGUARD 
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(42, self);
          self.SwigClear();
        end
    end
    function self = StreamStateGuard(varargin)
    %STREAMSTATEGUARD 
    %
    %  new_obj = STREAMSTATEGUARD(std::ostream & os)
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
        tmp = casadiMEX(43, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
  end
  methods(Static)
  end
end
