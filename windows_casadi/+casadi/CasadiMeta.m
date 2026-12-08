classdef  CasadiMeta < SwigRef
    %CASADIMETA Collects global CasADi meta information.
    %
    %
    %
    %
    %
    %Authors: Joris Gillis
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_23k
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function self = CasadiMeta(varargin)
    %CASADIMETA 
    %
    %  new_obj = CASADIMETA()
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
        tmp = casadiMEX(1089, varargin{:});
        self.swigPtr = tmp.swigPtr;
        tmp.SwigClear();
      end
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1090, self);
          self.SwigClear();
        end
    end
  end
  methods(Static)
    function varargout = version(varargin)
    %VERSION Obtain the version number of CasADi.
    %
    %  char const * = VERSION()
    %
    %
    %The format is 'x.y.z' or 'x.y.z+'
    %
    %The variant without + indicates that the version is an official release
    %
    %The variant with + indicates that the version is more recent than 'x.y.z',
    %and might be more recent than 'x.y.w' with w>z.
    %
    %
    %
    %See also: getGitRevision getGitDescribe
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_iz
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L56
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L30-L30
    %
    %
     [varargout{1:nargout}] = casadiMEX(1074, varargin{:});
    end
    function varargout = git_revision(varargin)
    %GIT_REVISION Obtain the git hash of this build.
    %
    %  char const * = GIT_REVISION()
    %
    %
    %(only available if built from a git repo)
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_j0
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L62
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L32-L32
    %
    %
     [varargout{1:nargout}] = casadiMEX(1075, varargin{:});
    end
    function varargout = git_describe(varargin)
    %GIT_DESCRIBE Obtain the git description of this build.
    %
    %  char const * = GIT_DESCRIBE()
    %
    %
    %(only available if built from a git repo)
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_j1
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L68
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L34-L34
    %
    %
     [varargout{1:nargout}] = casadiMEX(1076, varargin{:});
    end
    function varargout = feature_list(varargin)
    %FEATURE_LIST Obtain list of features that were compiled into this build.
    %
    %  char const * = FEATURE_LIST()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_j2
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L72
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L36-L36
    %
    %
     [varargout{1:nargout}] = casadiMEX(1077, varargin{:});
    end
    function varargout = build_type(varargin)
    %BUILD_TYPE Obtain build type: RELEASE/Debug.
    %
    %  char const * = BUILD_TYPE()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_j3
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L76
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L38-L38
    %
    %
     [varargout{1:nargout}] = casadiMEX(1078, varargin{:});
    end
    function varargout = compiler_id(varargin)
    %COMPILER_ID Obtain compiler identification.
    %
    %  char const * = COMPILER_ID()
    %
    %
    %Provided by
    %http://www.cmake.org/cmake/help/v2.8.10/cmake.html#variable:CMAKE_LANG_COMPILER_ID
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_j4
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L82
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L40-L40
    %
    %
     [varargout{1:nargout}] = casadiMEX(1079, varargin{:});
    end
    function varargout = compiler(varargin)
    %COMPILER Obtain compiler.
    %
    %  char const * = COMPILER()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_j5
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L86
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L42-L42
    %
    %
     [varargout{1:nargout}] = casadiMEX(1080, varargin{:});
    end
    function varargout = compiler_flags(varargin)
    %COMPILER_FLAGS Obtain compiler flags.
    %
    %  char const * = COMPILER_FLAGS()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_j6
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L90
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L44-L44
    %
    %
     [varargout{1:nargout}] = casadiMEX(1081, varargin{:});
    end
    function varargout = modules(varargin)
    %MODULES Obtain modules list.
    %
    %  char const * = MODULES()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_j7
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L94
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L46-L46
    %
    %
     [varargout{1:nargout}] = casadiMEX(1082, varargin{:});
    end
    function varargout = plugins(varargin)
    %PLUGINS Obtain plugins list.
    %
    %  char const * = PLUGINS()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_j8
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L98
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L48-L48
    %
    %
     [varargout{1:nargout}] = casadiMEX(1083, varargin{:});
    end
    function varargout = install_prefix(varargin)
    %INSTALL_PREFIX Obtain install prefix.
    %
    %  char const * = INSTALL_PREFIX()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_j9
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L102
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L50-L50
    %
    %
     [varargout{1:nargout}] = casadiMEX(1084, varargin{:});
    end
    function varargout = shared_library_prefix(varargin)
    %SHARED_LIBRARY_PREFIX Obtain shared library prefix.
    %
    %  char const * = SHARED_LIBRARY_PREFIX()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2be
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L107
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L52-L52
    %
    %
     [varargout{1:nargout}] = casadiMEX(1085, varargin{:});
    end
    function varargout = shared_library_suffix(varargin)
    %SHARED_LIBRARY_SUFFIX Obtain shared library suffix.
    %
    %  char const * = SHARED_LIBRARY_SUFFIX()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2bf
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L112
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L54-L54
    %
    %
     [varargout{1:nargout}] = casadiMEX(1086, varargin{:});
    end
    function varargout = object_file_suffix(varargin)
    %OBJECT_FILE_SUFFIX Obtain object file suffix.
    %
    %  char const * = OBJECT_FILE_SUFFIX()
    %
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2bg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L117
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L56-L56
    %
    %
     [varargout{1:nargout}] = casadiMEX(1087, varargin{:});
    end
    function varargout = lapack_libraries(varargin)
    %LAPACK_LIBRARIES LAPACK link line as configured by the build system.
    %
    %  char const * = LAPACK_LIBRARIES()
    %
    %
    %Semicolon-separated list of full library paths and/or -l flags (CMake's
    %native LAPACK_LIBRARIES form), mirroring whatever ``find_package(LAPACK)``
    %or ``WITH_BUILD_LAPACK`` resolved to. Empty when the build was configured
    %with WITH_LAPACK=OFF.
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2gh
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.hpp#L127
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/casadi_meta.cpp#L58-L58
    %
    %
     [varargout{1:nargout}] = casadiMEX(1088, varargin{:});
    end
  end
end
