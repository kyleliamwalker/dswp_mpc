classdef  OptiCallback < SwigRef
    %OPTICALLBACK Base class of iteration callbacks for Opti.
    %
    %
    %
    %Subclass and override call(i), then register with Opti::callback_class. In
    %Python and MATLAB, Opti::callback(fh) does this for a plain callable.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2my
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function self = OptiCallback(varargin)
    %OPTICALLBACK 
    %
    %  new_obj = OPTICALLBACK(self)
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
        if strcmp(class(self),'director_basic.OptiCallback')
          tmp = casadiMEX(1403, 0, varargin{:});
        else
          tmp = casadiMEX(1403, self, varargin{:});
        end
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function varargout = call(self,varargin)
    %CALL Called after every solver iteration with the iteration number.
    %
    %  CALL(self, int i)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2772
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/optistack.hpp#L2772-L2774
    %
    %
      [varargout{1:nargout}] = casadiMEX(1404, self, varargin{:});
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1405, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
  end
end
