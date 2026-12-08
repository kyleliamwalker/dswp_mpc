% Author: Dr. Kyle L. Walker
% Description: Cascaded PID controller with feedforward disturbance
% compensation. The predicted wave disturbance (from DSWP) is normalised by
% the maximum available thrust and added to the inner loop control effort.
% The resulting control effort is passed through the motor time constant
% and allocated to the thrusters.

function [ tau, gains, robot ] = ff_control( robot, jac, p_error, i_error, d_error, pred_dist, dt )

% normalised feedforward term
u_ff = pred_dist ./ robot.tau_max;

% estimated body-frame velocities (pitch rate from ground truth)
vel_state = [ robot.ekf.x_hat(3:4); robot.state(6) ];

Kp = robot.Kp;      Ki = robot.Ki;      Kd = robot.Kd;

% rotate earth-frame errors into the body frame
rot_p_error = jac' * p_error;
rot_i_error = jac' * i_error;
rot_d_error = jac' * d_error;

% outer loop: limit the position gain to max speed of the ROV - set to 1m/s
% here although max BROV2 is 1.5m/s just to be sure it's achievable.
pos_gains = Kp .* rot_p_error + Ki .* rot_i_error + Kd .* rot_d_error;
pos_gains( pos_gains >=  1) =  1;         pos_gains( pos_gains <= -1) = -1;

% inner loop: proportional velocity control plus feedforward
gains = 1.2 .* ( pos_gains - vel_state ) + u_ff;

% alternative single loop (PID + feedforward):
% gains = Kp .* rot_p_error + Ki .* rot_i_error + Kd .* rot_d_error + u_ff;

% saturate to [-1, 1]
gains( gains >=  1) =  1;         gains( gains <= -1) = -1;
robot.mu = gains;

% apply first-order motor lag and allocate to thrusters
tau_des = (1-exp(-dt/robot.t_m)) *  robot.tau_max .* gains;
mu = ucalloc(robot.K_u, robot.T_config, robot.T_weight, tau_des);
tau = robot.Tmax * robot.T_config * mu;

end
