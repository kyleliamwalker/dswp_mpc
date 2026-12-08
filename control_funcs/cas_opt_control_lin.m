% Author: Dr. Kyle L. Walker
% Description: Packs the current estimated state, predicted wave
% disturbances, linearisation point and reference pose into the parameter
% matrix expected by the linearised MPC (see setup_lp.m), then evaluates the
% CasADi solver to return the optimal normalised control inputs over the
% prediction horizon.

function [ u ] = cas_opt_control_lin( cas_func, robot, v_b, a_b )

% current state as [ u; w; q; x; z; theta ], using ekf estimates for
% surge/heave (noise is already accounted for within the ekf)
% alternative using ground truth state:
% sim_state = [ robot.state(4:6); robot.state(1:3) ];
sim_state = [ robot.ekf.x_hat(3:4); robot.state(6); ...
              robot.ekf.x_hat(1:2); robot.state(3)];

% reference state, with zero desired velocity
x_ref = [ 0; 0; 0; robot.ref_state ];

% provides the solver with the starting point
p_vec(1:6,1) = sim_state;

% predicted particle velocities/accelerations, linearisation point
% [ theta; u; w; q ] and reference at each step
for j = 1:robot.N+1

    p_vec(7:12,j) = [ v_b(:,j); a_b(:,j) ];
    p_vec(13:16,j) = [ sim_state(6); sim_state(1:3) ];
    p_vec(17:22,j) = x_ref;

end

u = full(cas_func(p_vec));

end
