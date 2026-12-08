classdef  GraphBuilder < casadi.SharedObject & casadi.PrintableCommon & SwigRef
    %GRAPHBUILDER A mutable, format-neutral interface to a computational-graph model.
    %
    %
    %
    %Two-stage workflow: explore and configure a model (introspection, dynamic-
    %dimension binding) with GraphBuilder, then freeze it into an immutable,
    %evaluable Function.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2jd
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function varargout = type_name(self,varargin)
    %TYPE_NAME Readable name of the class.
    %
    %  char = TYPE_NAME(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L56
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L56-L56
    %
    %
      [varargout{1:nargout}] = casadiMEX(911, self, varargin{:});
    end
    function varargout = name(self,varargin)
    %NAME Name of the model.
    %
    %  char = NAME(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L74
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L97-L100
    %
    %
      [varargout{1:nargout}] = casadiMEX(912, self, varargin{:});
    end
    function varargout = n_in(self,varargin)
    %N_IN Declared shape of a tensor (input or output) by name; -1 for dynamic
    %
    %  int = N_IN(self)
    %
    %dimensions.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L78
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L102-L102
    %
    %
      [varargout{1:nargout}] = casadiMEX(913, self, varargin{:});
    end
    function varargout = n_out(self,varargin)
    %N_OUT Declared shape of a tensor (input or output) by name; -1 for dynamic
    %
    %  int = N_OUT(self)
    %
    %dimensions.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L79
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L103-L103
    %
    %
      [varargout{1:nargout}] = casadiMEX(914, self, varargin{:});
    end
    function varargout = name_in(self,varargin)
    %NAME_IN Declared shape of a tensor (input or output) by name; -1 for dynamic
    %
    %  {char} = NAME_IN(self)
    %
    %dimensions.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L80
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L104-L104
    %
    %
      [varargout{1:nargout}] = casadiMEX(915, self, varargin{:});
    end
    function varargout = name_out(self,varargin)
    %NAME_OUT Declared shape of a tensor (input or output) by name; -1 for dynamic
    %
    %  {char} = NAME_OUT(self)
    %
    %dimensions.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L81
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L105-L105
    %
    %
      [varargout{1:nargout}] = casadiMEX(916, self, varargin{:});
    end
    function varargout = dimension(self,varargin)
    %DIMENSION Declared shape of a tensor (input or output) by name; -1 for dynamic
    %
    %  [int] = DIMENSION(self, char name)
    %
    %dimensions.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L83
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L106-L108
    %
    %
      [varargout{1:nargout}] = casadiMEX(917, self, varargin{:});
    end
    function varargout = dtype(self,varargin)
    %DTYPE Element type name of a tensor (input or output) by name (FLOAT, INT64, ...)
    %
    %  char = DTYPE(self, char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L85
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L109-L111
    %
    %
      [varargout{1:nargout}] = casadiMEX(918, self, varargin{:});
    end
    function varargout = dimension_param(self,varargin)
    %DIMENSION_PARAM Per-axis symbolic dimension name of a tensor by name ("" for static axes)
    %
    %  {char} = DIMENSION_PARAM(self, char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L87
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L112-L114
    %
    %
      [varargout{1:nargout}] = casadiMEX(919, self, varargin{:});
    end
    function varargout = dynamic_params(self,varargin)
    %DYNAMIC_PARAMS Names of the symbolic/dynamic dimensions in the model.
    %
    %  {char} = DYNAMIC_PARAMS(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L89
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L115-L117
    %
    %
      [varargout{1:nargout}] = casadiMEX(920, self, varargin{:});
    end
    function varargout = bind_dim(self,varargin)
    %BIND_DIM Bind a symbolic/dynamic dimension to a concrete size.
    %
    %  BIND_DIM(self, char param, int value)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L95
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L119-L121
    %
    %
      [varargout{1:nargout}] = casadiMEX(921, self, varargin{:});
    end
    function varargout = bind_shape(self,varargin)
    %BIND_SHAPE Pin the full shape of an input.
    %
    %  BIND_SHAPE(self, char input_name, [int] shape)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L97
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L122-L125
    %
    %
      [varargout{1:nargout}] = casadiMEX(922, self, varargin{:});
    end
    function varargout = set(self,varargin)
    %SET Bake a scalar value into an input.
    %
    %  SET(self, char input_name, [double] value)
    %  SET(self, char input_name, double value)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L101
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L129-L131
    %
    %
    %.......
    %
    %::
    %
    %  SET(self, char input_name, [double] value)
    %
    %
    %
    %Bake a fixed value into an input; it is fed at create() and not exposed as a
    %Function input.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L99
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L126-L128
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  SET(self, char input_name, double value)
    %
    %
    %
    %Bake a scalar value into an input.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L101
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L129-L131
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(923, self, varargin{:});
    end
    function varargout = create(self,varargin)
    %CREATE Freeze into an evaluable Function, default naming.
    %
    %  Function = CREATE(self)
    %  Function = CREATE(self, char name, struct opts)
    %  Function = CREATE(self, char name, {char} name_in, {char} name_out, struct opts)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2jg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L140
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L140-L140
    %
    %
    %.......
    %
    %::
    %
    %  CREATE(self)
    %
    %
    %
    %Freeze into an evaluable Function, default naming.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2jg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L140
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L140-L140
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  CREATE(self, char name, struct opts)
    %
    %
    %
    %Freeze into an evaluable Function, exposing all model inputs and outputs.
    %
    %
    %
    %Parameters:
    %    name: Name assigned to the resulting Function
    %    opts: See the full create() overload
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2jf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L135
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L139-L141
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  CREATE(self, char name, {char} name_in, {char} name_out, struct opts)
    %
    %
    %
    %Freeze into an evaluable Function.
    %
    %For a file f.onnx, black-box derivatives fall back to sibling fwd_f.onnx,
    %adj_f.onnx and jac_f.onnx when the model lacks the corresponding tensors.
    %Forward/reverse siblings use dynamic nfwd/nadj dimensions (fwd_dim/adj_dim).
    %Files are checked on derivative capability queries and loaded on demand.
    %Derivative models use the same rule recursively, e.g. fwd_adj_f.onnx or
    %adj_adj_f.onnx. Repeated AD modes follow CasADi tensor prefixes (adj2_,
    %adj3_, ...; fwd2_, fwd3_, ...) and use seed dimensions nadj2, nadj3, ... or
    %nfwd2, nfwd3, ... (suffixing adj_dim/fwd_dim). Serialized functions retain
    %the absolute source path for derivative lookup; constructed derivative
    %functions embed their model bytes.
    %
    %
    %
    %Parameters:
    %    name: Name assigned to the resulting Function
    %    name_in: Names of the inputs to expose (empty = all model inputs)
    %    name_out: Names of the outputs to expose (empty = all model outputs)
    %    opts: "symbolic" (bool, default false) and "backend" (numeric backend, default "ort"); any remaining options pass through to the backend.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2je
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L124
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L133-L138
    %
    %
    %.............
    %
    %
      [varargout{1:nargout}] = casadiMEX(924, self, varargin{:});
    end
    function varargout = export_onnx(self,varargin)
    %EXPORT_ONNX Export to an ONNX model file.
    %
    %  EXPORT_ONNX(self, char filename, struct opts)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2jh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L145
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L142-L144
    %
    %
      [varargout{1:nargout}] = casadiMEX(925, self, varargin{:});
    end
    function self = GraphBuilder(varargin)
    %GRAPHBUILDER 
    %
    %  new_obj = GRAPHBUILDER()
    %  new_obj = GRAPHBUILDER(char model_path, struct opts)
    %  new_obj = GRAPHBUILDER(Function f, struct opts)
    %
    %
    %.......
    %
    %::
    %
    %  GRAPHBUILDER()
    %
    %
    %
    %Default constructor.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L59
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L63-L64
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  GRAPHBUILDER(char model_path, struct opts)
    %
    %
    %
    %Construct from a model file (import lifecycle; format from the file suffix)
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L62
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L66-L76
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  GRAPHBUILDER(Function f, struct opts)
    %
    %
    %
    %Construct from a CasADi Function (export lifecycle)
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.hpp#L65
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/graph_builder.cpp#L78-L80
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
        tmp = casadiMEX(926, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(927, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
  end
end
