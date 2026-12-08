classdef  DeserializerBase < SwigRef
    %DESERIALIZERBASE 
    %
    %
    %
  methods
    function this = swig_this(self)
      this = casadiMEX(3, self);
    end
    function delete(self)
        if self.swigPtr
          casadiMEX(1273, self);
          self.SwigClear();
        end
    end
    function varargout = internal_pop_type(self,varargin)
    %INTERNAL_POP_TYPE 
    %
    %  casadi::SerializerBase::SerializationType = INTERNAL_POP_TYPE(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1274, self, varargin{:});
    end
    function varargout = blind_unpack_sparsity(self,varargin)
    %BLIND_UNPACK_SPARSITY 
    %
    %  Sparsity = BLIND_UNPACK_SPARSITY(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1275, self, varargin{:});
    end
    function varargout = blind_unpack_mx(self,varargin)
    %BLIND_UNPACK_MX 
    %
    %  MX = BLIND_UNPACK_MX(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1276, self, varargin{:});
    end
    function varargout = blind_unpack_mx_v1(self,varargin)
    %BLIND_UNPACK_MX_V1 
    %
    %  MX = BLIND_UNPACK_MX_V1(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1277, self, varargin{:});
    end
    function varargout = blind_unpack_dm(self,varargin)
    %BLIND_UNPACK_DM 
    %
    %  DM = BLIND_UNPACK_DM(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1278, self, varargin{:});
    end
    function varargout = blind_unpack_sx(self,varargin)
    %BLIND_UNPACK_SX 
    %
    %  SX = BLIND_UNPACK_SX(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1279, self, varargin{:});
    end
    function varargout = blind_unpack_sx_v1(self,varargin)
    %BLIND_UNPACK_SX_V1 
    %
    %  SX = BLIND_UNPACK_SX_V1(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1280, self, varargin{:});
    end
    function varargout = blind_unpack_linsol(self,varargin)
    %BLIND_UNPACK_LINSOL 
    %
    %  Linsol = BLIND_UNPACK_LINSOL(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1281, self, varargin{:});
    end
    function varargout = blind_unpack_function(self,varargin)
    %BLIND_UNPACK_FUNCTION 
    %
    %  Function = BLIND_UNPACK_FUNCTION(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1282, self, varargin{:});
    end
    function varargout = blind_unpack_generictype(self,varargin)
    %BLIND_UNPACK_GENERICTYPE 
    %
    %  GenericType = BLIND_UNPACK_GENERICTYPE(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1283, self, varargin{:});
    end
    function varargout = blind_unpack_int(self,varargin)
    %BLIND_UNPACK_INT 
    %
    %  int = BLIND_UNPACK_INT(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1284, self, varargin{:});
    end
    function varargout = blind_unpack_double(self,varargin)
    %BLIND_UNPACK_DOUBLE 
    %
    %  double = BLIND_UNPACK_DOUBLE(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1285, self, varargin{:});
    end
    function varargout = blind_unpack_string(self,varargin)
    %BLIND_UNPACK_STRING 
    %
    %  char = BLIND_UNPACK_STRING(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1286, self, varargin{:});
    end
    function varargout = blind_unpack_sparsity_vector(self,varargin)
    %BLIND_UNPACK_SPARSITY_VECTOR 
    %
    %  {Sparsity} = BLIND_UNPACK_SPARSITY_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1287, self, varargin{:});
    end
    function varargout = blind_unpack_mx_vector(self,varargin)
    %BLIND_UNPACK_MX_VECTOR 
    %
    %  {MX} = BLIND_UNPACK_MX_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1288, self, varargin{:});
    end
    function varargout = blind_unpack_mx_vector_v1(self,varargin)
    %BLIND_UNPACK_MX_VECTOR_V1 
    %
    %  {MX} = BLIND_UNPACK_MX_VECTOR_V1(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1289, self, varargin{:});
    end
    function varargout = blind_unpack_dm_vector(self,varargin)
    %BLIND_UNPACK_DM_VECTOR 
    %
    %  {DM} = BLIND_UNPACK_DM_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1290, self, varargin{:});
    end
    function varargout = blind_unpack_sx_vector(self,varargin)
    %BLIND_UNPACK_SX_VECTOR 
    %
    %  {SX} = BLIND_UNPACK_SX_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1291, self, varargin{:});
    end
    function varargout = blind_unpack_sx_vector_v1(self,varargin)
    %BLIND_UNPACK_SX_VECTOR_V1 
    %
    %  {SX} = BLIND_UNPACK_SX_VECTOR_V1(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1292, self, varargin{:});
    end
    function varargout = blind_unpack_linsol_vector(self,varargin)
    %BLIND_UNPACK_LINSOL_VECTOR 
    %
    %  std::vector< casadi::Linsol,std::allocator< casadi::Linsol > > = BLIND_UNPACK_LINSOL_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1293, self, varargin{:});
    end
    function varargout = blind_unpack_function_vector(self,varargin)
    %BLIND_UNPACK_FUNCTION_VECTOR 
    %
    %  {Function} = BLIND_UNPACK_FUNCTION_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1294, self, varargin{:});
    end
    function varargout = blind_unpack_generictype_vector(self,varargin)
    %BLIND_UNPACK_GENERICTYPE_VECTOR 
    %
    %  {GenericType} = BLIND_UNPACK_GENERICTYPE_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1295, self, varargin{:});
    end
    function varargout = blind_unpack_int_vector(self,varargin)
    %BLIND_UNPACK_INT_VECTOR 
    %
    %  [int] = BLIND_UNPACK_INT_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1296, self, varargin{:});
    end
    function varargout = blind_unpack_double_vector(self,varargin)
    %BLIND_UNPACK_DOUBLE_VECTOR 
    %
    %  [double] = BLIND_UNPACK_DOUBLE_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1297, self, varargin{:});
    end
    function varargout = blind_unpack_string_vector(self,varargin)
    %BLIND_UNPACK_STRING_VECTOR 
    %
    %  {char} = BLIND_UNPACK_STRING_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1298, self, varargin{:});
    end
    function varargout = unpack_sparsity(self,varargin)
    %UNPACK_SPARSITY 
    %
    %  Sparsity = UNPACK_SPARSITY(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1299, self, varargin{:});
    end
    function varargout = unpack_mx(self,varargin)
    %UNPACK_MX 
    %
    %  MX = UNPACK_MX(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1300, self, varargin{:});
    end
    function varargout = unpack_dm(self,varargin)
    %UNPACK_DM 
    %
    %  DM = UNPACK_DM(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1301, self, varargin{:});
    end
    function varargout = unpack_sx(self,varargin)
    %UNPACK_SX 
    %
    %  SX = UNPACK_SX(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1302, self, varargin{:});
    end
    function varargout = unpack_linsol(self,varargin)
    %UNPACK_LINSOL 
    %
    %  Linsol = UNPACK_LINSOL(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1303, self, varargin{:});
    end
    function varargout = unpack_function(self,varargin)
    %UNPACK_FUNCTION 
    %
    %  Function = UNPACK_FUNCTION(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1304, self, varargin{:});
    end
    function varargout = unpack_generictype(self,varargin)
    %UNPACK_GENERICTYPE 
    %
    %  GenericType = UNPACK_GENERICTYPE(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1305, self, varargin{:});
    end
    function varargout = unpack_int(self,varargin)
    %UNPACK_INT 
    %
    %  int = UNPACK_INT(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1306, self, varargin{:});
    end
    function varargout = unpack_double(self,varargin)
    %UNPACK_DOUBLE 
    %
    %  double = UNPACK_DOUBLE(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1307, self, varargin{:});
    end
    function varargout = unpack_string(self,varargin)
    %UNPACK_STRING 
    %
    %  char = UNPACK_STRING(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1308, self, varargin{:});
    end
    function varargout = unpack_sparsity_vector(self,varargin)
    %UNPACK_SPARSITY_VECTOR 
    %
    %  {Sparsity} = UNPACK_SPARSITY_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1309, self, varargin{:});
    end
    function varargout = unpack_mx_vector(self,varargin)
    %UNPACK_MX_VECTOR 
    %
    %  {MX} = UNPACK_MX_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1310, self, varargin{:});
    end
    function varargout = unpack_dm_vector(self,varargin)
    %UNPACK_DM_VECTOR 
    %
    %  {DM} = UNPACK_DM_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1311, self, varargin{:});
    end
    function varargout = unpack_sx_vector(self,varargin)
    %UNPACK_SX_VECTOR 
    %
    %  {SX} = UNPACK_SX_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1312, self, varargin{:});
    end
    function varargout = unpack_linsol_vector(self,varargin)
    %UNPACK_LINSOL_VECTOR 
    %
    %  std::vector< casadi::Linsol,std::allocator< casadi::Linsol > > = UNPACK_LINSOL_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1313, self, varargin{:});
    end
    function varargout = unpack_function_vector(self,varargin)
    %UNPACK_FUNCTION_VECTOR 
    %
    %  {Function} = UNPACK_FUNCTION_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1314, self, varargin{:});
    end
    function varargout = unpack_generictype_vector(self,varargin)
    %UNPACK_GENERICTYPE_VECTOR 
    %
    %  {GenericType} = UNPACK_GENERICTYPE_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1315, self, varargin{:});
    end
    function varargout = unpack_int_vector(self,varargin)
    %UNPACK_INT_VECTOR 
    %
    %  [int] = UNPACK_INT_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1316, self, varargin{:});
    end
    function varargout = unpack_double_vector(self,varargin)
    %UNPACK_DOUBLE_VECTOR 
    %
    %  [double] = UNPACK_DOUBLE_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1317, self, varargin{:});
    end
    function varargout = unpack_string_vector(self,varargin)
    %UNPACK_STRING_VECTOR 
    %
    %  {char} = UNPACK_STRING_VECTOR(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1318, self, varargin{:});
    end
    function varargout = connect(self,varargin)
    %CONNECT 
    %
    %  CONNECT(self, SerializerBase s)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1319, self, varargin{:});
    end
    function varargout = reset(self,varargin)
    %RESET 
    %
    %  RESET(self)
    %
    %
      [varargout{1:nargout}] = casadiMEX(1320, self, varargin{:});
    end

    function out = unpack(self)
      type = casadi.SerializerBase.type_to_string(self.internal_pop_type);
      out = self.(['blind_unpack_' type]);
    end
      function self = DeserializerBase(varargin)
    %DESERIALIZERBASE 
    %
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
        error('No matching constructor');
      end
    end
  end
  methods(Static)
  end
end
