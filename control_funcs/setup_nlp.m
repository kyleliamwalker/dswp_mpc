% Author: Dr. Kyle L. Walker
% Description: Sets up a Nonlinear Model Predictive Controller using
% CasADi. The prediction model includes linear and quadratic damping
% relative to the predicted wave particle velocities, wave induced inertial
% forces and the restoring moment. Returns a CasADi function mapping the
% parameter matrix (state, disturbances and reference) to the optimal
% control sequence over the horizon robot.N.

function [ cas_func ] = setup_nlp( robot, dt )

import casadi.*

%% initialise symbolically

% state, x = [ u; w; q; x; z; theta ]
px = MX.sym('px');  pz = MX.sym('pz');  pq = MX.sym('pq');
vx = MX.sym('vx');  vz = MX.sym('vz');  vq = MX.sym('vq');
x = [vx; vz; vq; px; pz; pq];

% normalised control inputs
ux = MX.sym('ux');  uz = MX.sym('uz');  uq = MX.sym('uq');
u = [ux; uz; uq];

% particle velocities and accelerations
vp_x = MX.sym('vp_x');  vp_z = MX.sym('vp_z');  vp_q = MX.sym('vp_q');
ap_x = MX.sym('ap_x');  ap_z = MX.sym('ap_z');  ap_q = MX.sym('ap_q');
d = [vp_x; vp_z; vp_q; ap_x; ap_z; ap_q];

M = robot.M_RB;
M_A = robot.M_A;
D_l = robot.D_v_lin;
D_q = robot.D_v_quad;
B = robot.tau_max;

% restoring moment
G = [ 0; 0; (robot.r_g(2)*robot.W-robot.r_b(2)*robot.B) * sin(x(6)) ];

% nonlinear dynamics (Coriolis terms neglected)
ode = [ -(M+M_A)^-1 * ( M_A*d(4:6) + ...
        ( D_l + D_q.*abs( x(1:3)-d(1:3) ) ) * ( x(1:3)-d(1:3) ) ...
        + G - (1-exp(-dt/robot.t_m)) * B.*u );
        x(1:3)];

f = Function('f', {x,u,d}, {ode});

%% integrator options

intg_options = struct;
intg_options.simplify = true;
intg_options.number_of_finite_elements = 4;

dae = struct;
dae.x = x;
dae.p = [u;d];
dae.ode = f(x,u,d);

intg = integrator('intg', 'rk', dae, 0, dt, intg_options);   % integrate over one timestep

res = intg('x0', x, 'p', [u;d]);
x_next = res.xf;

% discrete one-step state transition
F = Function('F',{x,u,d},{x_next},{'x','u','d'},{'x_next'});

%% opti stack setup

opti = casadi.Opti();

Nc = robot.N;

x = opti.variable(6,Nc+1);
u = opti.variable(3,Nc);
p = opti.parameter(18,Nc+1);    % state (6), dist (6), ref_state (6)

% weights on state error, control effort and control rate
Q = 250;
R = 1;
P = 1;

opti.minimize(Q*sumsqr(x(1:6,:)-p(13:end,:)) + ...
    R*sumsqr(u) + ...
    P*sumsqr(diff(u(1,:)))+P*sumsqr(diff(u(2,:)))+P*sumsqr(diff(u(3,:))) );

% dynamics constraints along the horizon
for k = 1:Nc
    opti.subject_to(x(:,k+1) == F(x(:,k),u(:,k),p(7:12,k)));
end

% input bounds and initial state
opti.subject_to(-1<=u<=1);
opti.subject_to(x(:,1)==p(1:6,1));

% NOTE: terminal constraints still to be derived

% sqp solver with qrqp, all printing suppressed
opts = struct;
% expand the MX graph into SX, much faster to evaluate for small problems
opts.expand = true;
opts.qpsol = 'qrqp';
opts.print_header = false;
opts.print_iteration = false;
opts.print_time = false;
opts.qpsol_options.print_iter = false;
opts.qpsol_options.print_header = false;
opts.qpsol_options.print_info = false;
opti.solver('sqpmethod',opts);

%% generate function to map from parameters to optimal control

cas_func = opti.to_function('cas_func',{p},{u},{'p'},{'u_opt'});

end
