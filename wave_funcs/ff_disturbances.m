% Author: Dr. Kyle L. Walker
% Description: Estimates the wave induced disturbance force acting on the
% vehicle at the current timestep, for use in feedforward control. Particle
% motions (including pitch) are evaluated at the estimated vehicle position
% from the DSWP spectrum, rotated into the body frame and passed through
% the added mass and damping disturbance model.

function [ dist ] = ff_disturbances( robot, waves, jac, t, count )

sim_waves = waves;

% particle motions at the estimated vehicle position
[ sim_waves ] = evaluate_particles( t(count), robot.ekf.state(1), ...
            robot.ekf.state(2), sim_waves );
% alternative 2nd order wave model:
% [ sim_waves ] = evaluate_2nd_order_particles( t(count), robot.ekf.state(1), ...
%             robot.ekf.state(2), sim_waves );

[ sim_waves ] = pitch_particles( robot, sim_waves, t(count), jac );

% rotate into body frame
v_b = jac' * [ sim_waves.vx; sim_waves.vz; sim_waves.v_theta ] ;
a_b = jac' * [ sim_waves.ax; sim_waves.az; sim_waves.a_theta ];

M_A = robot.M_A;
D_q = robot.D_v_quad;
D_l = robot.D_v_lin;

% disturbance model based on particle motion only (vehicle velocity not
% included)
dist = ( M_A*a_b + ( D_l + D_q.*abs(-v_b)) * (-v_b) );
% alternative with noisy particle estimates:
% dist = ( M_A*awgn(a_b, 10) + ( D_l + D_q.*abs(-awgn(v_b,10))) * (-awgn(v_b,10)) );

end
