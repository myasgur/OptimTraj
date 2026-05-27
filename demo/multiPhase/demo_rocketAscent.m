% function demo_rocketAscent()
% demo_rocketAscent.m
%
% Two-phase minimum-fuel rocket trajectory:
%   Phase 1: Powered ascent (thrust ON, fuel burning)
%   Phase 2: Coasting (thrust OFF, fuel constant)
%
% State:   x = [height; velocity; mass]
% Control: u = [thrust]  (Phase 1 only, held at 0 for Phase 2)
%
% Objective: minimize final mass loss = maximize mass at burnout
%            Equivalently: minimize integral of thrust over Phase 1.
%
% Linkage: state continuity at phase junction.
%
% This demo illustrates:
%   * Different dynamics per phase (with/without fuel consumption)
%   * Inter-phase linkage constraints
%   * Per-phase bounds on different subsets of controls

fprintf('=============================================================\n');
fprintf('  Multi-Phase Rocket Ascent Demo\n');
fprintf('=============================================================\n');

%% -------- Problem parameters -----------------------------------------
g      = 9.81;     % m/s^2  gravity
Isp    = 300;      % s      specific impulse
g0     = 9.81;     % m/s^2  standard gravity (for Isp calculation)
m0     = 1000;     % kg     initial mass
mDry   = 400;      % kg     dry mass (no fuel)
T_max  = 15000;    % N      max thrust
h_tgt  = 20000;    % m      target altitude
v_tgt  = 0;        % m/s    target velocity at apogee (coast ends here)

%% -------- Phase 1: Powered ascent ------------------------------------
% Dynamics:  dh/dt = v,   dv/dt = T/m - g,   dm/dt = -T/(Isp*g0)
ph1.func.dynamics = @(t,x,u) [ ...
    x(2,:);                              % dh/dt = v
    u(1,:) ./ x(3,:) - g;               % dv/dt = T/m - g
    -u(1,:) / (Isp * g0)];              % dm/dt = -T/(Isp*g0)

ph1.func.pathObj  = @(t,x,u) u(1,:);   % minimize thrust (= fuel use)
ph1.func.pathCst  = [];
ph1.func.bndCst   = [];
ph1.func.bndObj   = [];

% Bounds
ph1.bounds.initialTime.low = 0;  ph1.bounds.initialTime.upp = 0;
ph1.bounds.finalTime.low   = 5;  ph1.bounds.finalTime.upp   = 90;

ph1.bounds.initialState.low = [0; 0; m0];
ph1.bounds.initialState.upp = [0; 0; m0];
ph1.bounds.finalState.low   = [0; 0; mDry];
ph1.bounds.finalState.upp   = [h_tgt; 500; m0];

ph1.bounds.state.low = [0;    -100;  mDry];
ph1.bounds.state.upp = [h_tgt; 500;  m0  ];

ph1.bounds.control.low = 0;
ph1.bounds.control.upp = T_max;

% Initial guess: linear trajectory
tg1 = linspace(0, 30, 20);
ph1.guess.time    = tg1;
ph1.guess.state   = [linspace(0, 5000, 20); ...
                      linspace(0,  200, 20); ...
                      linspace(m0, 600, 20)];
ph1.guess.control = T_max * 0.7 * ones(1, 20);

%% -------- Phase 2: Coast (no thrust) ---------------------------------
% Dynamics:  dh/dt = v,   dv/dt = -g   (mass constant)
ph2.func.dynamics = @(t,x,u) [ ...
    x(2,:);                              % dh/dt = v
    -g * ones(1, size(x,2))];           % dv/dt = -g

ph2.func.pathObj  = [];
ph2.func.pathCst  = [];
ph2.func.bndCst   = @(t0,x0,tF,xF) deal([], xF(2) - v_tgt);  % v=0 at apogee
ph2.func.bndObj   = [];

% Bounds
ph2.bounds.initialTime.low = 5;   ph2.bounds.initialTime.upp = 60;
ph2.bounds.finalTime.low   = 30;  ph2.bounds.finalTime.upp   = 200;

ph2.bounds.state.low = [0;    -200];
ph2.bounds.state.upp = [h_tgt; 500];
ph2.bounds.initialState.low = [0;    0];
ph2.bounds.initialState.upp = [h_tgt; 500];
ph2.bounds.finalState.low   = [h_tgt*0.5; -1];
ph2.bounds.finalState.upp   = [h_tgt;      1];

ph2.bounds.control.low = 0;   % dummy control (unused in dynamics)
ph2.bounds.control.upp = 0;

% Initial guess
tg2 = linspace(30, 100, 20);
ph2.guess.time    = tg2;
ph2.guess.state   = [linspace(5000, h_tgt, 20); ...
                      linspace(200,    0,   20)];
ph2.guess.control = zeros(1, 20);

%% -------- Linkage: state continuity + time continuity ---------------
% Phase 1 has 3 states [h, v, m]; Phase 2 has 2 states [h, v].
% We link h and v (indices 1,2 of Phase 1  -> indices 1,2 of Phase 2).
stateMap = [1 1 2 1;   % ph1.xF(1) == ph2.x0(1)   (height)
            1 2 2 2];  % ph1.xF(2) == ph2.x0(2)   (velocity)

problem.phase(1) = ph1;
problem.phase(2) = ph2;

problem.linkCst = @(ph) rocketLinkCst(ph, stateMap);
problem.linkObj = [];

%% -------- Solver options ---------------------------------------------
problem.options.method       = 'trapezoid';
problem.options.trapezoid.nGrid = 30;
problem.options.verbose      = 1;
problem.options.nlpOpt = optimset('Display','iter','MaxFunEvals',5e5,...
                                  'MaxIter',500,'TolFun',1e-5,'TolCon',1e-5,'Algorithm','sqp');

%% -------- Solve -------------------------------------------------------
soln = optimTraj(problem);

%% -------- Plot results -----------------------------------------------
t1 = soln.phase(1).grid.time;
x1 = soln.phase(1).grid.state;
u1 = soln.phase(1).grid.control;

t2 = soln.phase(2).grid.time;
x2 = soln.phase(2).grid.state;
u2 = soln.phase(2).grid.control;

% Concatenate phases for plotting
t_all = [];
x_all = [];
u_all = [];
phBounds = [];

for i = 1:length(problem.phase)
    t_i = soln.phase(i).grid.time;
    x_i = soln.phase(i).grid.state;
    u_i = soln.phase(i).grid.control;
    if i > 1
        % t_i = t_i(2:end);  % avoid duplicate junction point
        % x_i = x_i(:,2:end);
        x_i = [x_i; x_all(3,end)*ones(1,size(x_i,2))]; %#ok<AGROW> % Duplicate final mass and append to phase 2 state history
        % u_i = u_i(:,2:end);
    end
    t_all = [t_all, t_i];      %#ok<AGROW>
    x_all = [x_all, x_i];      %#ok<AGROW>
    u_all = [u_all, u_i];      %#ok<AGROW>
    phBounds = [phBounds, t_i(end)]; %#ok<AGROW>
end


f=figure('Name','Rocket Ascent - Multi-Phase');

% Query the base color style ('light' or 'dark')
highlightColor = 'k';
if strcmp(f.Theme.BaseColorStyle, 'dark')
    highlightColor = 'w';
end
% Set shared plotting options
opts = {'Color',highlightColor,'LineStyle','--','LineWidth',0.8};

subplot(2,2,1); hold on;
drawPhaseLines(phBounds,opts{:});
plot(t1, x1(1,:)/1e3, 'r-o', 'MarkerSize',4);
plot(t2, x2(1,:)/1e3, 'b-o', 'MarkerSize',4);
xlabel('Time (s)'); ylabel('Altitude (km)');
title('Altitude vs Time');
legend('Powered','Coast'); grid on;

subplot(2,2,2); hold on;
drawPhaseLines(phBounds,opts{:});
plot(t1, x1(2,:), 'r-o', 'MarkerSize',4);
plot(t2, x2(2,:), 'b-o', 'MarkerSize',4);
xlabel('Time (s)'); ylabel('Velocity (m/s)');
title('Velocity vs Time'); legend('Powered','Coast'); grid on;

subplot(2,2,3); hold on
drawPhaseLines(phBounds,opts{:});
plot(t_all, x_all(3,:), 'b-o', 'MarkerSize',4);
xlabel('Time (s)'); ylabel('Mass (kg)');
title('Vehicle Mass'); grid on;

subplot(2,2,4); hold on
drawPhaseLines(phBounds,opts{:});
plot(t_all, u_all/1e3, '-o','Color',highlightColor, 'MarkerSize',4);
xlabel('Time (s)'); ylabel('Thrust (kN)');
title('Thrust Profile'); grid on;

fprintf('\n--- Solution Summary ---\n');
fprintf('Phase 1 duration: %.2f s\n', t1(end) - t1(1));
fprintf('Phase 2 duration: %.2f s\n', t2(end) - t2(1));
fprintf('Burnout altitude: %.1f m\n',  x1(1,end));
fprintf('Burnout velocity: %.1f m/s\n', x1(2,end));
fprintf('Fuel used:        %.1f kg\n',  m0 - x1(3,end));
fprintf('Max altitude:     %.1f m\n',   max(x2(1,:)));




function [c, ceq] = rocketLinkCst(phases, stateMap)
% Linkage: h and v continuous; time continuous at junction.
c = [];
nLinks = size(stateMap, 1);
ceq = zeros(nLinks + 1, 1);
for k = 1:nLinks
    from_p = stateMap(k,1); from_s = stateMap(k,2);
    to_p   = stateMap(k,3); to_s   = stateMap(k,4);
    ceq(k) = phases(from_p).xF(from_s) - phases(to_p).x0(to_s);
end
ceq(end) = phases(1).tF - phases(2).t0;   % time continuity
end
