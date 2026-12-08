% Author: Dr. Kyle L. Walker
% Description: Estimates the power consumption associated with the control
% forces/moments tau using an empirical cubic fit of power against thrust.
% Applied per degree of freedom to the generalised forces, as in the
% original analysis, so the output is signed and indicative only.

function [ P ] = thruster_power( tau )

P = ( 0.0011 .* tau.^3 + 0.02078 .* tau.^2 + 0.297 .* tau )';

end
