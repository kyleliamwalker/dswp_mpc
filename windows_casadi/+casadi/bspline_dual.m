function varargout = bspline_dual(varargin)
    %BSPLINE_DUAL Evaluate the B-spline basis functions at given points.
    %
    %  DM = BSPLINE_DUAL([double] x, {[double]} knots, [int] degree, struct opts)
    %
    %
    %Returns the sparse matrix of basis function values such that bspline_dual(x,
    %knots, degree) @ coeffs equals bspline(x, coeffs, knots, degree, 1) at the
    %same points. Each row corresponds to one evaluation point and each row sums
    %to one inside the knot range. Used to fit coefficients to data.
    %
    %
    %
    %Parameters:
    %    x: Evaluation points, flattened: n_points * n_dims numbers, point by point
    %    knots: One knot vector per dimension
    %    degree: Degree per dimension
    %    opts: "lookup_mode": list with one of "linear", "exact", "binary" per dimension
    %
    %
    %
    %Returns:
    %    n_points-by-n_coeffs DM
    %
    %::
    %
    %  >> knots = {[0 0 0 0 1 2 3 3 3 3]};
    %  >> B = MX.bspline_dual([0.5, 1.5], knots, 3);
    %  >> size(B), sum2(B)
    %  2 6
    %  [1, 1]
    %  >> B * DM((0:5)')
    %  [1.17708, 2.5]
    %  
    %
    %See also: bspline
    %
    %Extra doc: https://github.com/casadi/casadi/wiki/L_2qg
    %
    %Doc source:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.hpp#L3554
    %Implementation:
    %https://github.com/casadi/casadi/blob/main/casadi/core/mx.cpp#L2242-L2247 
    %
  [varargout{1:nargout}] = casadiMEX(1012, varargin{:});
end
