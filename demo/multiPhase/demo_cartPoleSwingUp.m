% demo_cartPoleSwingUp.m
%
% Three-phase cart-pole swing-up problem:
%   Phase 1: Initial swing-up  (free cart motion, pendulum from down)
%   Phase 2: Inversion hold    (maintain inverted pendulum for T_hold seconds)
%   Phase 3: Return to origin  (bring cart back while keeping pole up)
%
% State:   x = [cart_pos; cart_vel; pole_angle; pole_rate]
%   pole_angle = 0      -> hanging down
%   pole_angle = pi     -> inverted (upright)
%
% Control: u = [cart_force]
%
% This demo illustrates:
%   * Three phases with identical dynamics but different boundary targets
%   * Phase 2 enforces pole near pi (inverted) as a path constraint
%   * Full state + time continuity linkage
%   * Minimizing control effort (integral of u^2)

fprintf('=============================================================\n');
fprintf('  Multi-Phase Cart-Pole Swing-Up Demo\n');
fprintf('=============================================================\n');

%% -------- Physical parameters ----------------------------------------
mc    = 1.0;    % kg  cart mass
mp    = 0.1;    % kg  pole mass
L     = 0.5;    % m   pole half-length
g     = 9.81;   % m/s^2
T_hold = 2.0;  % s   duration of hold phase (fixed)

% Dynamics (shared by all phases)
dynFun = @(t,x,u) cartPoleDynamics(t, x, u, mc, mp, L, g);

% Path cost: minimize u^2
pathObj = @(t,x,u) u(1,:).^2;

%% -------- Phase 1: Swing-up -----------------------------------------
ph1.func.dynamics = dynFun;
ph1.func.pathObj  = pathObj;
ph1.func.pathCst  = [];
ph1.func.bndObj   = [];
ph1.func.bndCst   = @(t0,x0,tF,xF) deal(t0-tF, []); % time increases

ph1.bounds.initialTime.low = 0;  ph1.bounds.initialTime.upp = 0;
ph1.bounds.finalTime.low   = 1;  ph1.bounds.finalTime.upp   = 8;

% Start: pole hanging, cart at origin
ph1.bounds.initialState.low = [0; 0; 0; 0];
ph1.bounds.initialState.upp = [0; 0; 0; 0];

% End: pole near inverted
ph1.bounds.finalState.low = [-2; -5; pi-0.1; -1];
ph1.bounds.finalState.upp = [ 2;  5; pi+0.1;  1];

ph1.bounds.state.low = [-3; -10; -pi; -10];
ph1.bounds.state.upp = [ 3;  10;  3*pi;  10];
ph1.bounds.control.low = -50;
ph1.bounds.control.upp =  50;

nSteps = 30;
tg1 = linspace(0, 4, nSteps);
ph1.guess.time    = tg1;
ph1.guess.state   = [zeros(1,nSteps); zeros(1,nSteps); linspace(0,pi,nSteps); zeros(1,nSteps)];
ph1.guess.control = 5*sin(linspace(0,pi,nSteps));

%% -------- Phase 2: Hold inverted ------------------------------------
ph2.func.dynamics = dynFun;
ph2.func.pathObj  = pathObj;
ph2.func.bndObj   = [];
ph2.func.bndCst   = @(t0,x0,tF,xF) deal([], t0+T_hold-tF); % ensure tF == t0 + T_hold

% Path constraint: keep pole near inverted
ph2.func.pathCst = @(t,x,u) deal([], x(3,:)' - pi);  % ceq: theta = pi (approx)
% (For a real problem you'd use an inequality |theta - pi| <= tol instead)

ph2.bounds.initialTime.low = 1;           
ph2.bounds.initialTime.upp = 10;
ph2.bounds.finalTime.low   = ph2.bounds.initialTime.low+T_hold;    
ph2.bounds.finalTime.upp   = ph2.bounds.initialTime.upp+T_hold;

ph2.bounds.state.low = [-3; -5; pi-0.3; -3];
ph2.bounds.state.upp = [ 3;  5; pi+0.3;  3];
ph2.bounds.initialState.low = [-2; -5; pi-0.1; -1];
ph2.bounds.initialState.upp = [ 2;  5; pi+0.1;  1];
ph2.bounds.finalState.low   = [-2; -5; pi-0.1; -1];
ph2.bounds.finalState.upp   = [ 2;  5; pi+0.1;  1];
ph2.bounds.control.low = -30;
ph2.bounds.control.upp =  30;

nSteps = 20;
tg2 = linspace(4, 6, nSteps);
ph2.guess.time    = tg2;
ph2.guess.state   = [zeros(1,nSteps); zeros(1,nSteps); pi*ones(1,nSteps); zeros(1,nSteps)];
ph2.guess.control = zeros(1,nSteps);

%% -------- Phase 3: Return to origin ---------------------------------
ph3.func.dynamics = dynFun;
ph3.func.pathObj  = pathObj;
ph3.func.pathCst  = [];
ph3.func.bndObj   = [];

% Final: cart back at origin, pole up, everything still
ph3.func.bndCst = @(t0,x0,tF,xF) deal(t0-tF, xF - [0;0;pi;0]);

ph3.bounds.initialTime.low = ph2.bounds.finalTime.low;      
ph3.bounds.initialTime.upp = ph2.bounds.finalTime.upp;
ph3.bounds.finalTime.low   = ph2.bounds.finalTime.low + 2;  
ph3.bounds.finalTime.upp   = ph2.bounds.finalTime.upp + 5;

ph3.bounds.state.low = [-3; -10; pi-0.5; -10];
ph3.bounds.state.upp = [ 3;  10; pi+0.5;  10];
ph3.bounds.initialState.low = [-2; -5; pi-0.1; -1];
ph3.bounds.initialState.upp = [ 2;  5; pi+0.1;  1];
ph3.bounds.finalState.low   = [-0.05; -0.1; pi-0.05; -0.1];
ph3.bounds.finalState.upp   = [ 0.05;  0.1; pi+0.05;  0.1];
ph3.bounds.control.low = -50;
ph3.bounds.control.upp =  50;

nSteps = 30;
tg3 = linspace(6, 10, nSteps);
ph3.guess.time    = tg3;
ph3.guess.state   = [zeros(1,nSteps); zeros(1,nSteps); pi*ones(1,nSteps); zeros(1,nSteps)];
ph3.guess.control = zeros(1,nSteps);

%% -------- Assemble multi-phase problem ------------------------------
problem.phase(1) = ph1;
problem.phase(2) = ph2;
problem.phase(3) = ph3;

% Full state + time continuity across all junctions
problem.linkCst = @linkCstFull;
problem.linkObj = [];

%% -------- Solver options --------------------------------------------
problem.options.method          = 'trapezoid';
problem.options.trapezoid.nGrid = 25;
problem.options.verbose         = 1;
problem.options.nlpOpt = optimset('Display','iter','MaxFunEvals',8e4,...
                                  'MaxIter',800,'TolFun',1e-5,'TolCon',1e-5);

%% -------- Solve -----------------------------------------------------
soln = optimTraj(problem);

%% -------- Plot -------------------------------------------------------
% Concatenate phases for plotting
t_all = [];
x_all = [];
u_all = [];
phBounds = [];

for i = 1:3
    t_i = soln.phase(i).grid.time;
    x_i = soln.phase(i).grid.state;
    u_i = soln.phase(i).grid.control;
    if i > 1
        t_i = t_i(2:end);  % avoid duplicate junction point
        x_i = x_i(:,2:end);
        u_i = u_i(:,2:end);
    end
    t_all = [t_all, t_i];      %#ok<AGROW>
    x_all = [x_all, x_i];      %#ok<AGROW>
    u_all = [u_all, u_i];      %#ok<AGROW>
    phBounds = [phBounds, t_i(end)]; %#ok<AGROW>
end

f=figure('Name','Cart-Pole Swing-Up - Multi-Phase');

% Query the base color style ('light' or 'dark')
highlightColor = 'k';
if strcmp(f.Theme.BaseColorStyle, 'dark')
    highlightColor = 'w';
end
% Set shared plotting options
opts = {'Color',highlightColor,'LineStyle','--','LineWidth',0.8};

subplot(3,2,1);
plot(t_all, x_all(1,:), 'b-'); grid on;
xlabel('Time (s)'); ylabel('Position (m)'); title('Cart Position');
drawPhaseLines(phBounds,opts{:});

subplot(3,2,2);
plot(t_all, x_all(2,:), 'b-'); grid on;
xlabel('Time (s)'); ylabel('Velocity (m/s)'); title('Cart Velocity');
drawPhaseLines(phBounds,opts{:});

subplot(3,2,3);
plot(t_all, x_all(3,:)*180/pi, 'r-'); grid on;
xlabel('Time (s)'); ylabel('Angle (deg)'); title('Pole Angle');
yline(180,'--','Color',highlightColor);
drawPhaseLines(phBounds,opts{:});

subplot(3,2,4);
plot(t_all, x_all(4,:)*180/pi, 'r-'); grid on;
xlabel('Time (s)'); ylabel('Rate (deg/s)'); title('Pole Rate');
drawPhaseLines(phBounds,opts{:});

subplot(3,2,[5,6]);
plot(t_all, u_all(1,:), '-','Color',highlightColor); grid on;
xlabel('Time (s)'); ylabel('Force (N)'); title('Cart Force (Control)');
drawPhaseLines(phBounds,opts{:});

fprintf('\n--- Solution Summary ---\n');
tFinal = soln.phase(3).grid.time(end);
fprintf('Phase 1 (swing-up) ends at: %.2f s\n', soln.phase(1).grid.time(end));
fprintf('Phase 2 (hold)     ends at: %.2f s\n', soln.phase(2).grid.time(end));
fprintf('Phase 3 (return)   ends at: %.2f s\n', tFinal);
fprintf('Total time: %.2f s\n', tFinal);


function dx = cartPoleDynamics(~, x, u, mc, mp, L, g)
    % Equations of motion for cart-pole system.
    %   x = [cart_pos; cart_vel; pole_angle; pole_rate]
    %   u = [cart_force]
    
    q   = x(3,:);   % pole angle
    dq  = x(4,:);   % pole angular rate
    F   = u(1,:);   % cart force
    
    sinQ = sin(q); cosQ = cos(q);
    den  = mc + mp.*sinQ.^2;
    
    ddx  = (F + mp.*sinQ.*(L.*dq.^2 + g.*cosQ)) ./ den;
    ddq  = (-F.*cosQ - mp.*L.*dq.^2.*sinQ.*cosQ - (mc+mp).*g.*sinQ) ./ (L .* den);
    
    dx = [x(2,:); ddx; x(4,:); ddq];
end
