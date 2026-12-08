% Author: Dr. Kyle L. Walker
% Description: Predicts the body-frame wave particle velocities and
% accelerations (including pitch) at the estimated vehicle position over
% each step of the MPC prediction horizon, using the DSWP spectrum.

function [ v_b_plot, a_b_plot ] = mpc_disturbances( robot, waves, jac, t, count )

sim_waves = waves;

for j = 1:robot.N+1

    k = count + j - 1;
    % particle motions at the estimated vehicle position
    [ sim_waves ] = evaluate_particles( t(k), robot.ekf.x_hat(1), ...
        robot.ekf.x_hat(2), sim_waves );
    % alternative using ground truth position:
    % [ sim_waves ] = evaluate_particles( t(k), robot.state(1), ...
    %     robot.state(2), sim_waves );
    % alternative 2nd order wave model:
    % [ sim_waves ] = evaluate_2nd_order_particles( t(k), robot.ekf.x_hat(1), ...
    %     robot.ekf.x_hat(2), sim_waves );
    [ sim_waves ] = pitch_particles( robot, sim_waves, t(k), jac );

    % rotate into body frame
    v_b = jac' * [ sim_waves.vx; sim_waves.vz; sim_waves.v_theta ];
    a_b = jac' * [ sim_waves.ax; sim_waves.az; sim_waves.a_theta ];

    v_b_plot(:,j) = v_b;
    a_b_plot(:,j) = a_b;

end

end
