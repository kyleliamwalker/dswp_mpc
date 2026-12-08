% Author: Dr. Kyle L. Walker
% Description: Calculates the proportional and derivative pose errors of the
% vehicle relative to its reference pose, using both the ground truth state
% and the state estimated by the Extended Kalman Filter. The EKF errors are
% the ones fed to the controllers. Integral errors are currently unused and
% held at zero.

function [ robot ] = calc_errors_ekf( robot, prev_error, prev_ekf_error, count )

des = robot.ref_state;
state = robot.state;

% assemble estimated state in the same layout as robot.state; surge/heave
% come from the ekf, pitch is taken directly from the ground truth
ekf_state = [ robot.ekf.x_hat(1:2); robot.state(3); ...
              robot.ekf.x_hat(3:4); robot.state(6); ...
              robot.ekf.plot.x_hat(count, 5:6)'; robot.state(9) ];

% ground truth errors
robot.p_error = des - state(1:length(des));
robot.i_error = [ 0; 0; 0 ];
robot.d_error = robot.p_error - prev_error;

% estimated errors (used for control)
robot.ekf.p_error = des - ekf_state(1:length(des));
robot.ekf.i_error = [ 0; 0; 0 ];
robot.ekf.d_error = robot.ekf.p_error - prev_ekf_error;

end
