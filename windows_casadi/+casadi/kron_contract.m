function varargout = kron_contract(varargin)
    %KRON_CONTRACT Kronecker contraction, the adjoint of kron.
    %
    %  MX = KRON_CONTRACT(MX m, MX x, bool inner)
    %
    %
    %Contracts a matrix ``m`` whose dimensions are multiples of those of ``x``
    %(as produced by kron) against ``x``. With mB-by-nB the shape of ``x`` and
    %blocks M[i*mB+r, j*nB+s] of ``m:``
    %
    %
    %
    %- ``inner`` true: Y[i, j] = sum over (r, s) of M[i*mB+r, j*nB+s] * X[r, s]
    %- ``inner`` false: Y[r, s] = sum over (i, j) of X[i, j] * M[i*mB+r, j*nB+s]
    %
    %
    %
    %Closes the AD algebra of kron under arbitrary-order differentiation. A shape
    %that is not a multiple raises an error.
    %
    %::
    %
    %  >> M = MX.sym('M', 4, 4); X = MX.sym('X', 2, 2);
    %  >> f = Function('f', {M, X}, {kron_contract(M, X, true), kron_contract(M, X, false)});
    %  >> [a, b] = f(DM(reshape(0:15, 4, 4)'), DM.eye(2));
    %  >> a, b
    %  [[5, 9],
    %   [21, 25]]
    %  [[10, 12],
    %   [18, 20]]
    %  
    %
    %See also: kron
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2ho
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L5213
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L5213-L5215 
    %
  [varargout{1:nargout}] = casadiMEX(746, varargin{:});
end
