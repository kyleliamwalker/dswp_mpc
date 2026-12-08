% Author: Dr. Kyle L. Walker
% Description: Converts the normalised control effort returned by the MPC
% into thruster forces. The effort is saturated, passed through the motor
% time constant and allocated to the thrusters.

function [ tau, gains, robot ] = mpc_mu_alloc( robot, gains, dt )

% saturate to [-1, 1]
gains( gains >=  1) =  1;         gains( gains <= -1) = -1;
robot.mu = gains;

% apply first-order motor lag and allocate to thrusters
Tmax = robot.Tmax;                  % max thrust
tau_des = (1-exp(-dt/robot.t_m)) *  robot.tau_max .* gains;
mu = ucalloc(robot.K_u, robot.T_config, robot.T_weight, tau_des);
tau = Tmax * robot.T_config * mu;

end
