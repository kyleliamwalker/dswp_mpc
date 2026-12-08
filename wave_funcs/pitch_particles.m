% Author: Dr. Kyle L. Walker
% Description: Estimates the wave induced pitch velocity and acceleration
% by discretising the vehicle into longitudinal strips, evaluating the
% particle motions at the centre of each strip and summing the resulting
% heave components divided by their lever arm about the centre of mass.

function [ waves ] = pitch_particles( robot, waves, t, jac )

% estimated vehicle position, pitch from ground truth
% alternative using ground truth position:
% x = robot.state(1);     z = robot.state(2);     theta = robot.state(3);
x = robot.ekf.x_hat(1);     z = robot.ekf.x_hat(2);     theta = robot.state(3);

% body longitudinal strip centres, relative to the centre of mass
strips = 10;
dx = robot.length/strips;
xvec = dx/2:dx:robot.length-dx/2 ;
Lx = xvec - robot.length/2;

v_rot = zeros(3,numel(Lx));
a_rot = zeros(3,numel(Lx));

v_theta = 0;     a_theta = 0;

for j = 1:length(Lx)

    % earth-frame location of strip centre
    x_local = x + cos(theta)*Lx(j);
    z_local = z + sin(theta)*Lx(j);

    [ loc_particles ] = evaluate_particles( t, x_local, ...
        z_local, waves );
    % alternative 2nd order wave model:
    % [ loc_particles ] = evaluate_2nd_order_particles( t, x_local, ...
    %     z_local, waves );

    % rotate into body frame
    v_rot(:,j) = jac' * [ loc_particles.vx; ...
        loc_particles.vz; 0 ];
    a_rot(:,j) = jac' * [ loc_particles.ax; ...
        loc_particles.az; 0 ];

    % heave component over lever arm contributes to pitch
    v_theta = v_theta + v_rot(2,j)/Lx(j);
    a_theta = a_theta + a_rot(2,j)/Lx(j);

end

waves.v_theta = v_theta;
waves.a_theta = a_theta;

end
