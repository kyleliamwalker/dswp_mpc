classdef  Importer < casadi.SharedObject & casadi.PrintableCommon & SwigRef
    %IMPORTER Importer.
    %
    %
    %
    %Just-in-time compilation of code
    %General informationList of plugins
    %- clang
    %
    %- shell
    %
    %Note: some of the plugins in this list might not be available on your
    %system.  Also, there might be extra plugins available to you that are not
    %listed here. You can obtain their documentation with
    %``Importer.doc("myextraplugin")``
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %clang
    %-----
    %
    %
    %
    %Interface to the JIT compiler CLANG
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_21v
    %
    %>List of available options
    %
    %+--------------+-----------------+-----------------------------------------+
    %|      Id      |      Type       |               Description               |
    %+==============+=================+=========================================+
    %| flags        | OT_STRINGVECTOR | Compile flags for the JIT compiler.     |
    %|              |                 | Default: None                           |
    %+--------------+-----------------+-----------------------------------------+
    %| include_path | OT_STRING       | Include paths for the JIT compiler. The |
    %|              |                 | include directory shipped with CasADi   |
    %|              |                 | will be automatically appended.         |
    %+--------------+-----------------+-----------------------------------------+
    %
    %
    %
    %--------------------------------------------------------------------------------
    %
    %shell
    %-----
    %
    %
    %
    %Interface to the JIT compiler SHELL
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_22w
    %
    %>List of available options
    %
    %+-----------------------+-----------------+--------------------------------+
    %|          Id           |      Type       |          Description           |
    %+=======================+=================+================================+
    %| cleanup               | OT_BOOL         | Cleanup temporary files when   |
    %|                       |                 | unloading. Default: true       |
    %+-----------------------+-----------------+--------------------------------+
    %| compiler              | OT_STRING       | Compiler command               |
    %+-----------------------+-----------------+--------------------------------+
    %| compiler_flags        | OT_STRINGVECTOR | Alias for 'compiler_flags'     |
    %+-----------------------+-----------------+--------------------------------+
    %| compiler_include_flag | OT_STRING       | Compiler flag to add an        |
    %|                       |                 | include directory. Default:    |
    %|                       |                 | '-I' ('/I' on MSVC)            |
    %+-----------------------+-----------------+--------------------------------+
    %| compiler_output_flag  | OT_STRING       | Compiler flag to denote object |
    %|                       |                 | output. Default: '-o '         |
    %+-----------------------+-----------------+--------------------------------+
    %| compiler_setup        | OT_STRING       | Compiler setup command.        |
    %|                       |                 | Intended to be fixed. The      |
    %|                       |                 | 'flag' option is the prefered  |
    %|                       |                 | way to set custom flags.       |
    %+-----------------------+-----------------+--------------------------------+
    %| directory             | OT_STRING       | Directory to put temporary     |
    %|                       |                 | objects in. Must end with a    |
    %|                       |                 | file separator.                |
    %+-----------------------+-----------------+--------------------------------+
    %| extra_suffixes        | OT_STRINGVECTOR | List of suffixes for extra     |
    %|                       |                 | files that the compiler may    |
    %|                       |                 | generate. Default: None        |
    %+-----------------------+-----------------+--------------------------------+
    %| flags                 | OT_STRINGVECTOR | Compile flags for the JIT      |
    %|                       |                 | compiler. Default: None        |
    %+-----------------------+-----------------+--------------------------------+
    %| include_dirs          | OT_STRINGVECTOR | List of include directories,   |
    %|                       |                 | each passed to the compiler    |
    %|                       |                 | prefixed with                  |
    %|                       |                 | 'compiler_include_flag'. OS-   |
    %|                       |                 | agnostic alternative to        |
    %|                       |                 | passing '-I...' via 'flags'.   |
    %|                       |                 | Default: None                  |
    %+-----------------------+-----------------+--------------------------------+
    %| linker                | OT_STRING       | Linker command                 |
    %+-----------------------+-----------------+--------------------------------+
    %| linker_flags          | OT_STRINGVECTOR | Linker flags for the JIT       |
    %|                       |                 | compiler. Default: None        |
    %+-----------------------+-----------------+--------------------------------+
    %| linker_output_flag    | OT_STRING       | Linker flag to denote shared   |
    %|                       |                 | library output. Default: '-o ' |
    %+-----------------------+-----------------+--------------------------------+
    %| linker_setup          | OT_STRING       | Linker setup command. Intended |
    %|                       |                 | to be fixed. The 'flag' option |
    %|                       |                 | is the prefered way to set     |
    %|                       |                 | custom flags.                  |
    %+-----------------------+-----------------+--------------------------------+
    %| name                  | OT_STRING       | The file name used to write    |
    %|                       |                 | out compiled                   |
    %|                       |                 | objects/libraries. The actual  |
    %|                       |                 | file names used depend on      |
    %|                       |                 | 'temp_suffix' and include      |
    %|                       |                 | extensions. Default:           |
    %|                       |                 | 'tmp_casadi_compiler_shell'    |
    %+-----------------------+-----------------+--------------------------------+
    %| temp_suffix           | OT_BOOL         | Use a temporary (seemingly     |
    %|                       |                 | random) filename suffix for    |
    %|                       |                 | file names. This is desired    |
    %|                       |                 | for thread-safety. This        |
    %|                       |                 | behaviour may defeat caching   |
    %|                       |                 | compiler wrappers. Default:    |
    %|                       |                 | true                           |
    %+-----------------------+-----------------+--------------------------------+
    %
    %
    %
    %Authors: Joris Gillis
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_161
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function varargout = plugin_name(self,varargin)
    %PLUGIN_NAME Query plugin name.
    %
    %  char = PLUGIN_NAME(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L118
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L76-L78
    %
    %
      [varargout{1:nargout}] = casadiMEX(1018, self, varargin{:});
    end
    function varargout = has_function(self,varargin)
    %HAS_FUNCTION 
    %
    %  bool = HAS_FUNCTION(self, char symname)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1019, self, varargin{:});
    end
    function varargout = has_meta(self,varargin)
    %HAS_META Does a meta entry exist?
    %
    %  bool = HAS_META(self, char cmd, int ind)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_165
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L145
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L88-L90
    %
    %
      [varargout{1:nargout}] = casadiMEX(1020, self, varargin{:});
    end
    function varargout = get_meta(self,varargin)
    %GET_META Get entry as a text.
    %
    %  char = GET_META(self, char cmd, int ind)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_166
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L150
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L92-L94
    %
    %
      [varargout{1:nargout}] = casadiMEX(1021, self, varargin{:});
    end
    function varargout = inlined(self,varargin)
    %INLINED Check if a function is inlined.
    %
    %  bool = INLINED(self, char symname)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L153
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L96-L98
    %
    %
      [varargout{1:nargout}] = casadiMEX(1022, self, varargin{:});
    end
    function varargout = body(self,varargin)
    %BODY Get the function body, if inlined.
    %
    %  char = BODY(self, char symname)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L156
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L100-L102
    %
    %
      [varargout{1:nargout}] = casadiMEX(1023, self, varargin{:});
    end
    function varargout = library(self,varargin)
    %LIBRARY Get library name.
    %
    %  char = LIBRARY(self)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L159
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L104-L106
    %
    %
      [varargout{1:nargout}] = casadiMEX(1024, self, varargin{:});
    end
    function varargout = serialize(self,varargin)
    %SERIALIZE Serialize an object.
    %
    %  SERIALIZE(self, casadi::SerializingStream & s)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_16c
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L211
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L108-L110
    %
    %
      [varargout{1:nargout}] = casadiMEX(1025, self, varargin{:});
    end
    function self = Importer(varargin)
    %IMPORTER 
    %
    %  new_obj = IMPORTER()
    %  new_obj = IMPORTER(char name, char compiler, struct opts)
    %
    %
    %.......
    %
    %::
    %
    %  IMPORTER()
    %
    %
    %
    %Default constructor.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L94
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L31-L32
    %
    %
    %.............
    %
    %
    %.......
    %
    %::
    %
    %  IMPORTER(char name, char compiler, struct opts)
    %
    %
    %
    %Importer factory.
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L97
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L34-L50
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
        tmp = casadiMEX(1027, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1028, self);
          self.SwigClear();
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
    %Extra doc: https://github.com/casadi/casadi/wiki/L_162
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L91
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L91-L91
    %
    %
     [varargout{1:nargout}] = casadiMEX(1013, varargin{:});
    end
    function varargout = test_cast(varargin)
    %TEST_CAST Check if a particular cast is allowed.
    %
    %  bool = TEST_CAST(casadi::SharedObjectInternal const * ptr)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L106
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L60-L62
    %
    %
     [varargout{1:nargout}] = casadiMEX(1014, varargin{:});
    end
    function varargout = has_plugin(varargin)
    %HAS_PLUGIN Check if a plugin is available.
    %
    %  bool = HAS_PLUGIN(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L109
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L64-L66
    %
    %
     [varargout{1:nargout}] = casadiMEX(1015, varargin{:});
    end
    function varargout = load_plugin(varargin)
    %LOAD_PLUGIN Explicitly load a plugin dynamically.
    %
    %  LOAD_PLUGIN(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L112
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L68-L70
    %
    %
     [varargout{1:nargout}] = casadiMEX(1016, varargin{:});
    end
    function varargout = doc(varargin)
    %DOC Get solver specific documentation.
    %
    %  char = DOC(char name)
    %
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L115
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L72-L74
    %
    %
     [varargout{1:nargout}] = casadiMEX(1017, varargin{:});
    end
    function varargout = deserialize(varargin)
    %DESERIALIZE Deserialize with type disambiguation.
    %
    %  Importer = DESERIALIZE(casadi::DeserializingStream & s)
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_16d
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.hpp#L216
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/importer.cpp#L112-L114
    %
    %
     [varargout{1:nargout}] = casadiMEX(1026, varargin{:});
    end
  end
end
