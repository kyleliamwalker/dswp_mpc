% Author: Dr. Kyle L. Walker
% Description: Calculates station keeping performance metrics over a window
% of the simulation: the Root Mean Square Error and maximum absolute error
% of the pose relative to the reference (pitch converted to degrees) and
% the mean estimated power consumption. Results are printed and returned.

function [ metrics ] = performance_metrics( state, ref_state, power )

% pose errors (x, z, theta)
metrics.rmse = rmse_calc( state(:,1:3), ref_state );
metrics.max_error = max( abs( state(:,1:3) - ref_state' ) );

% convert pitch to degrees
metrics.rmse(3) = rad2deg(metrics.rmse(3));
metrics.max_error(3) = rad2deg(metrics.max_error(3));

% mean power summed over the degrees of freedom
metrics.power = sum( mean(power, 1) );

fprintf('\n---------------- performance metrics ----------------\n');
fprintf('                 x (m)      z (m)      theta (deg)\n');
fprintf('RMSE        %10.4f %10.4f %10.4f\n', metrics.rmse);
fprintf('max error   %10.4f %10.4f %10.4f\n', metrics.max_error);
fprintf('mean power  %10.4f\n', metrics.power);
fprintf('-----------------------------------------------------\n');

end
