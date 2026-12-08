% Author: Dr. Kyle L. Walker
% Description: Launchpad for dynamically simulating a MPC controlled ROV in
% 3DOF (surge, heave, pitch) under the influence of wave disturbances, 
% incorporating moving-horizon disturbance rejection. For the control, 
% disturbances are estimated using a Deterministic Sea Wave Predictor (DSWP) 
% and a Linear Wave Theory (LWT) based disturbance model. Desired set-point 
% is altered by modifying ref_pose. An Extended Kalman Filter is employed 
% for estimating the vehicle state. A GIF is produced at the end of the
% simulation to visualise the vehicle motion.

%%
clear variables
% close all
clc

% add project folders to the MATLAB path
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'control_funcs'), fullfile(root, 'misc'), ...
    fullfile(root, 'wave_funcs'), fullfile(root, 'windows_casadi'));

% ask whether to produce the GIF animation (slow) or only the plots; when
% run with matlab -batch there is no user to ask, so default to plots only
if batchStartupOptionUsed
    make_gif = false;
else
    make_gif = strcmpi(strtrim(input( ...
        'Output GIF animation as well as plots? (y/n) [n]: ', 's')), 'y');
end

% set up time parameters
dt = 0.1;
t = dt:dt:500;
% set prediction distance and measurement time for dswp
dx = 50;
t_measure = 300;

% robustness testing: timing error (s) applied to the disturbance
% prediction, e.g. 0.25 for a fixed delay. Set random_timing_error = true
% to instead draw a random delay from [0, 1) s at each timestep.
timing_error = 0;
random_timing_error = false;

% set initial and desired rov pose
robot_pose = [ dx; -5; 0 ];
ref_pose = [ dx; -5; 0 ];

%% load wave parameters and vehicle specification
waves = dswp_load_waves( t, robot_pose(1), dx );
% alternative 2nd order wave model:
% waves = dswp_load_2nd_order_waves( t, robot_pose(1), dx );

brov2 = load_robot( robot_pose, ref_pose, t );
brov2.N = 15;           % set mpc prediction horizon

%% setup casadi solver for mpc
setting = "nlin";

if setting == "lin"  
    solver = setup_lp( brov2, dt );
else
    solver = setup_nlp( brov2, dt );
end

% initialise arrays to store wave height measurements and power usage
m_wave = zeros(1, numel(t));
P = zeros(numel(t), 3);

%% run dynamic simulation
for k = 1:numel(t)-brov2.N
    
    % store measure wave height at each timestep and add white noise
    m_wave(k) = awgn(waves.eta(k), 10);
    
    % when timestep exceeds measurement time, begin mpc control
    if t(k) > t_measure

        % jacobian for earth/body frame rotation
        jac = [ cos(brov2.state(3))  sin(brov2.state(3))  0;
                -sin(brov2.state(3)) cos(brov2.state(3))  0;
                    0           0       1];

        % filter measurements to remove noise
        filt_wave = smoothdata(m_wave(1:k), 'gaussian', 7);
        % obtain wave spectrum with dswp
        [ t_pred, dswp_waves ] = dswp(t(k), dx, filt_wave) ;
        dswp_waves.d = waves.d;
        dswp_waves.rho = waves.rho;
        % check predictable region exceeds mpc prediction horizon
        if t_pred - t(k) < brov2.N * dt
            disp(max(t_pred)-t(k));
            error("prediction length lower than prediction horizon");
        end
        
        % calculate estimated particle motions along prediction horizon
        [ dswp_waves ] = evaluate_particles( t_pred, brov2.ekf.x_hat(1), ...
            brov2.ekf.x_hat(2), dswp_waves );
        % alternative 2nd order wave model:
        % [ dswp_waves ] = evaluate_2nd_order_particles( t_pred, brov2.ekf.x_hat(1), ...
        %     brov2.ekf.x_hat(2), dswp_waves );

        % estimate wave profile along prediction horizon
        pred_wave = zeros(1,numel(t_pred));
        for i = 1:numel(dswp_waves.T)   
            pred_wave = pred_wave + dswp_waves.H(i) / 2 * ...
                cos(dswp_waves.k(i)*dx - dswp_waves.w(i)*t_pred + ...
                dswp_waves.E(i));
        end

        % calculate estimated disturbances to vehicle (pitch embedded),
        % including any timing error for robustness testing
        t_err = timing_error;
        if random_timing_error
            t_err = rand;
        end
        [ v_b_pred, a_b_pred ] = mpc_disturbances( brov2, dswp_waves, jac, t - t_err, k );
        waves.plot.vx_pred(k) = v_b_pred(1,1);          waves.plot.ax_pred(k) = a_b_pred(1,1);
        waves.plot.vz_pred(k) = v_b_pred(2,1);          waves.plot.az_pred(k) = a_b_pred(2,1);
        waves.plot.v_theta_pred(k) = v_b_pred(3,1);     waves.plot.a_theta_pred(k) = a_b_pred(3,1);

        % predicted disturbance force for the current step, same model as
        % the actual disturbance stored in dynamics.m
        nu = brov2.state(4:6);
        brov2.plot.dist_pred(k,:) = ( brov2.M_A*a_b_pred(:,1) + ...
            ( brov2.D_v_lin + brov2.D_v_quad .* abs(nu - v_b_pred(:,1)) ) ...
            * (nu - v_b_pred(:,1)) )';

        % use dswp prediction to calculate optimal control and allocate
        if setting == "lin"
            mu = cas_opt_control_lin( solver, brov2, v_b_pred, a_b_pred );
        else
            mu = cas_opt_control( solver, brov2, v_b_pred, a_b_pred );
        end
        
        brov2.plot.mu(k,:) = mu(:,1); 
        [ tau ] = mpc_mu_alloc( brov2, mu(:,1), dt );
        brov2.plot.tau(k,:) = tau(:,1);
        P(k,:) = thruster_power( tau );

        % get actual wave particles for simulation and plot
        [ waves ] = evaluate_particles( t, brov2.state(1), ...
            brov2.state(2), waves );
        % alternative 2nd order wave model:
        % [ waves ] = evaluate_2nd_order_particles( t, brov2.state(1), ...
        %     brov2.state(2), waves );
        [ waves ] = pitch_particles( brov2, waves, t(k), jac );
        waves.plot.vx(k) = waves.vx(k);    waves.plot.ax(k) = waves.ax(k);
        waves.plot.vz(k) = waves.vz(k);    waves.plot.az(k) = waves.az(k);
        waves.plot.v_theta(k) = waves.v_theta;   waves.plot.a_theta(k) = waves.a_theta;
        
        % rotate into body frame
        v_b = jac' * [ waves.vx(k); waves.vz(k); waves.v_theta ];
        a_b = jac' * [ waves.ax(k); waves.az(k); waves.a_theta ];
   
        % estimate state
        brov2 = state_estimator( brov2, tau(1:2), v_b(1:2), a_b(1:2), dt, k );
        % simulate rov dynamics, storing the actual disturbance force
        brov2 = dynamics( brov2, v_b, a_b, tau, jac, dt );
        brov2.plot.dist(k,:) = brov2.dist';

    end
    
    % plot everything and calculate errors
    brov2.plot.state(k,:) = brov2.state';
    [ brov2 ] = calc_errors_ekf( brov2, brov2.p_error, brov2.ekf.p_error, k );
    
    fprintf('timestep: %i \n', k);
end

%% produce gif to animate the rov behaviour under waves

if make_gif

    fig = figure('Position', [25 200 600 600]);
    filename = 'test.gif';

    x = 48:0.05:52;

    for j = t_measure/dt:length(brov2.plot.state(:,1))

        eta = zeros(numel(x),1);

        for jj = 1:numel(eta)
            for ii = 1:numel(waves.A)
                eta(jj) = eta(jj) + waves.A(ii) * cos( waves.k(ii)*x(jj) - ...
                    waves.w(ii)*t(j) + waves.E(ii) );
            end
        end

        area(x, eta, -15, 'facecolor', [0.3010 0.7450 0.9330]);
        ylim([-10 3]);
        xlim([min(x) max(x)]);
        hold on

        h = rectangle('Position', [brov2.plot.state(j,1)-brov2.length/2 brov2.plot.state(j,2)-brov2.height*2 ...
            brov2.length brov2.height*4], 'Curvature', 0.25);
        h.FaceColor = 'r';

        scatter(brov2.plot.state(j,1), brov2.plot.state(j,2), 50, 'ok', 'filled')
        plot(ref_pose(1), ref_pose(2), 'x', 'linewidth', 1.5);
        yline(0, 'r', 'linestyle', '--', 'linewidth', 1.5);
        hold off

        xlabel('x (m)', 'Interpreter', 'latex');
        ylabel('z (m)', 'Interpreter', 'latex');
        legend('Wave', 'ROV', 'Target', 'Still Water Line', 'Interpreter', 'latex');
        title("t = " + t(j) + "s", 'Interpreter', 'latex');

        drawnow

        frame = getframe(fig);
        im = frame2im(frame);
        [imind,cm] = rgb2ind(im,256);
        if j == t_measure/dt
            imwrite(imind,cm,filename,'gif', 'Loopcount',inf);
        else
            imwrite(imind,cm,filename,'gif','WriteMode','append');
        end

    end

end

%% performance metrics over the controlled period

ctrl = t(1:size(brov2.plot.state,1)) > t_measure;
metrics = performance_metrics( brov2.plot.state(ctrl,:), brov2.ref_state, P(ctrl,:) );

%% plot simulation outputs

start_index = t_measure/dt;

% predicted vs actual disturbance force
figure;
dof_labels = { 'surge (N)', 'heave (N)', 'pitch (Nm)' };
for i = 1:3
    subplot(3,1,i);
    plot(t(ctrl), brov2.plot.dist(ctrl,i), 'k', t(ctrl), brov2.plot.dist_pred(ctrl,i), 'r--');
    ylabel(dof_labels{i});
end
legend('actual', 'predicted');
xlabel('t (s)');

figure;
subplot(4,1,1);
plot(t(start_index:end-brov2.N), waves.pred(start_index:end-brov2.N));
subplot(4,1,2);
plot(t(start_index:end-brov2.N), brov2.plot.state(start_index:end,1), 'r');
subplot(4,1,3);
plot(t(start_index:end-brov2.N), brov2.plot.state(start_index:end,2), 'r');
subplot(4,1,4);
plot(t(start_index:end-brov2.N), rad2deg(brov2.plot.state(start_index:end,3)), 'r');
