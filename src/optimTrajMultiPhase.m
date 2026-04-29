function soln = optimTrajMultiPhase(problem)
% soln = optimTrajMultiPhase(problem)
%
% Solves a multi-phase trajectory optimization problem by building a single
% combined NLP and calling fmincon once.
%
% This function is called automatically by optimTraj when
% problem.phase is present.  Do not call it directly.
%
% ALGORITHM OVERVIEW
% ------------------
%   1. Validate and fill defaults for each phase.
%   2. Transcribe each phase independently (trapezoid by default) to get
%      local decision-variable vectors z_i, bounds, and constraint handles.
%   3. Stack all z_i into one global vector z = [z_1; z_2; ... z_N].
%   4. Evaluate the combined objective  = sum(phaseObj_i) + linkObj
%      and combined constraints         = [phaseCst_i; linkCst].
%   5. Call fmincon on the combined NLP.
%   6. Unpack and return per-phase solution structs.
%
% See optimTraj.m for the full problem/solution specification.

%-- Validate & fill defaults ---------------------------------------------
nPhase = length(problem.phase);
if nPhase < 1
    error('optimTraj:multiPhase', 'problem.phase must have at least one element.');
end

% Fill defaults for top-level options
if ~isfield(problem, 'options') || isempty(problem.options)
    problem.options = getDefaultOptions(struct('options',[])).options;
end
Opt = problem.options(1);   % Use first options struct for multi-phase
if ~isfield(Opt, 'method'), Opt.method = 'trapezoid'; end
if ~isfield(Opt, 'verbose'), Opt.verbose = 1; end
if ~isfield(Opt, 'nlpOpt')
    Opt.nlpOpt = optimset('Display','iter','MaxFunEvals',1e5,'MaxIter',1000,...
                          'TolFun',1e-6,'TolCon',1e-6,'TolX',1e-6);
end

% Validate linkage functions
if ~isfield(problem, 'linkCst'), problem.linkCst = []; end
if ~isfield(problem, 'linkObj'), problem.linkObj = []; end

if Opt.verbose > 0
    disp('==========================================================');
    fprintf('Running OptimTraj (multi-phase), nPhase = %d\n', nPhase);
    fprintf('Transcription method: %s\n', Opt.method);
    disp('==========================================================');
end

%-- Validate each phase and determine grid sizes -------------------------
% Use a cell array during processing to avoid MATLAB's "dissimilar
% structures" error, which fires when you assign a struct with new fields
% into an existing struct array element.
phaseCell = cell(nPhase, 1);
for i = 1:nPhase
    ph_i = problem.phase(i);               % extract scalar struct
    ph_i = phaseInputValidation(ph_i, i);  % fills missing func/bounds fields
    ph_i = phaseGetOptions(ph_i, Opt);     % adds ph_i.options
    phaseCell{i} = ph_i;
end

%-- Transcribe each phase: build local pack info & bounds ----------------
phasePack  = cell(nPhase, 1);   % packing info for each phase
phaseNGrid = zeros(nPhase, 1);  % number of grid points per phase

for i = 1:nPhase
    phase_i = phaseCell{i};
    nGrid_i           = phase_i.options.nGrid;
    phaseNGrid(i)     = nGrid_i;
    weights_i         = ones(nGrid_i, 1);
    weights_i([1,end]) = 0.5;
    phase_i.func.weights   = weights_i;
    phase_i.func.defectCst = @trapezoidDefects;   % default: trapezoid

    % Override defect function for hermiteSimpson
    if strcmpi(Opt.method, 'hermiteSimpson')
        nGrid_i_hs = 2*nGrid_i - 1;   % hermite-Simpson uses 2N-1 points
        phaseNGrid(i) = nGrid_i_hs;
        phase_i.func.defectCst = @hermiteSimpsonDefects;
        w = ones(nGrid_i_hs, 1);
        w(1:2:end) = 4/6; w(2:2:end) = 2/6;
        w([1 end]) = 1/6;
        phase_i.func.weights = w;
    end

    phasePack{i} = buildPhasePack(phase_i, phaseNGrid(i));
    phaseCell{i} = phase_i;   % store updated struct back into cell
end

%-- Build global decision variable vector --------------------------------
[zGuess, zLow, zUpp, globalPack] = buildGlobalDecVar(phaseCell, phasePack, phaseNGrid);

%-- Define combined objective and constraint functions -------------------
objFun = @(z) combinedObjective(z, globalPack, phaseCell, phasePack, ...
                                 problem.linkObj);
cstFun = @(z) combinedConstraints(z, globalPack, phaseCell, phasePack, ...
                                   problem.linkCst);

%-- Set up and call fmincon ----------------------------------------------
P_nlp.objective  = objFun;
P_nlp.nonlcon    = cstFun;
P_nlp.x0         = zGuess;
P_nlp.lb         = zLow;
P_nlp.ub         = zUpp;
P_nlp.Aineq = []; P_nlp.bineq = [];
P_nlp.Aeq   = []; P_nlp.beq   = [];
P_nlp.options    = Opt.nlpOpt;
P_nlp.solver     = 'fmincon';

if Opt.verbose > 0
    nDecVar = length(zGuess);
    fprintf('  Total decision variables: %d\n', nDecVar);
    [~, ceq0] = cstFun(zGuess);
    fprintf('  Total equality constraints: %d\n', length(ceq0));
end

tic;
[zSoln, objVal, exitFlag, output] = fmincon(P_nlp);
nlpTime = toc;

%-- Unpack solution into per-phase structs --------------------------------
soln.phase = unpackSolution(zSoln, globalPack, phaseCell, phasePack, phaseNGrid, Opt.method);
soln.info         = output;
soln.info.nlpTime = nlpTime;
soln.info.exitFlag = exitFlag;
soln.info.objVal  = objVal;
soln.problem      = problem;

if Opt.verbose > 0
    fprintf('  Exit flag: %d  |  Obj: %.6g  |  Time: %.2f s\n', ...
            exitFlag, objVal, nlpTime);
end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                        SUB-FUNCTIONS                                    %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function pack = buildPhasePack(ph, nGrid)
% Build the packing struct for a single phase.
%   Decision variables for phase i:  [t0_i; tF_i; vec(x_i); vec(u_i)]
%   Size: 2 + nState*nGrid + nControl*nGrid

G = ph.guess;
nState   = size(G.state, 1);
nControl = size(G.control, 1);

% Build index arrays (same pattern as original directCollocation)
indz  = reshape(2 + (1:nState*nGrid + nControl*nGrid), nState+nControl, nGrid);
tIdx  = 1:2;
xIdx  = indz(1:nState, :);
uIdx  = indz(nState + (1:nControl), :);

pack.nTime    = nGrid;
pack.nState   = nState;
pack.nControl = nControl;
pack.tIdx     = tIdx;
pack.xIdx     = xIdx;
pack.uIdx     = uIdx;
pack.nDecVar  = 2 + (nState + nControl) * nGrid;
end


function [zGuess, zLow, zUpp, globalPack] = buildGlobalDecVar(phase, phasePack, phaseNGrid)
% Stack local decision variable vectors and bounds into global vectors.
% globalPack.offsets(i) = index of the first dec-var of phase i in z.
% phase is a cell array of phase structs.

nPhase = length(phase);
offsets = zeros(nPhase+1, 1);
for i = 1:nPhase
    offsets(i+1) = offsets(i) + phasePack{i}.nDecVar;
end
nTotal = offsets(end);

zGuess = zeros(nTotal, 1);
zLow   = zeros(nTotal, 1);
zUpp   = zeros(nTotal, 1);

for i = 1:nPhase
    nGrid_i  = phaseNGrid(i);
    G        = phase{i}.guess;
    B        = phase{i}.bounds;
    pk       = phasePack{i};
    off      = offsets(i);

    % Build local guess vector
    t_guess = linspace(G.time(1), G.time(end), nGrid_i);
    x_guess = interp1(G.time', G.state',   t_guess', 'linear', 'extrap')';
    u_guess = interp1(G.time', G.control', t_guess', 'linear', 'extrap')';

    z_i = packPhaseDecVar(t_guess, x_guess, u_guess, pk);
    zGuess(off + (1:pk.nDecVar)) = z_i;

    % Build local lower bound vector
    tLow = linspace(B.initialTime.low, B.finalTime.low, nGrid_i);
    xLow = [B.initialState.low, ...
            repmat(B.state.low, 1, nGrid_i-2), ...
            B.finalState.low];
    uLow = repmat(B.control.low, 1, nGrid_i);
    zLow(off + (1:pk.nDecVar)) = packPhaseDecVar(tLow, xLow, uLow, pk);

    % Build local upper bound vector
    tUpp = linspace(B.initialTime.upp, B.finalTime.upp, nGrid_i);
    xUpp = [B.initialState.upp, ...
            repmat(B.state.upp, 1, nGrid_i-2), ...
            B.finalState.upp];
    uUpp = repmat(B.control.upp, 1, nGrid_i);
    zUpp(off + (1:pk.nDecVar)) = packPhaseDecVar(tUpp, xUpp, uUpp, pk);
end

globalPack.nPhase  = nPhase;
globalPack.offsets = offsets;
globalPack.nTotal  = nTotal;
end


function z_i = packPhaseDecVar(t, x, u, pack)
% Pack time, state, control arrays for one phase into a column vector.
nGrid    = pack.nTime;
nState   = pack.nState;
nControl = pack.nControl;

z_i = zeros(pack.nDecVar, 1);
z_i(pack.tIdx) = [t(1); t(end)];
z_i(pack.xIdx(:)) = reshape(x, nState*nGrid, 1);
z_i(pack.uIdx(:)) = reshape(u, nControl*nGrid, 1);
end


function [t, x, u] = unpackPhaseDecVar(z_i, pack)
% Unpack phase decision variable vector into t, x, u.
nGrid    = pack.nTime;
nState   = pack.nState;
nControl = pack.nControl;

t = linspace(z_i(pack.tIdx(1)), z_i(pack.tIdx(2)), nGrid);
x = reshape(z_i(pack.xIdx(:)), nState,   nGrid);
u = reshape(z_i(pack.uIdx(:)), nControl, nGrid);
end


function cost = combinedObjective(z, globalPack, phase, phasePack, linkObj)
% Evaluate the total objective across all phases plus the link cost.

nPhase = globalPack.nPhase;
cost   = 0;

for i = 1:nPhase
    off  = globalPack.offsets(i);
    pk   = phasePack{i};
    z_i  = z(off + (1:pk.nDecVar));
    [t, x, u] = unpackPhaseDecVar(z_i, pk);

    F    = phase{i}.func;
    dt_i = (t(end) - t(1)) / (pk.nTime - 1);
    if ~isempty(F.pathObj)
        integrand = F.pathObj(t, x, u);
        cost = cost + dt_i * (integrand * F.weights);
    end

    % Boundary cost
    if ~isempty(F.bndObj)
        cost = cost + F.bndObj(t(1), x(:,1), t(end), x(:,end));
    end
end

% Inter-phase / global link cost
if ~isempty(linkObj)
    bndVals = extractBoundaryValues(z, globalPack, phase, phasePack);
    cost    = cost + linkObj(bndVals);
end
end


function [c, ceq] = combinedConstraints(z, globalPack, phase, phasePack, linkCst)
% Collect defect + path + boundary constraints from all phases, then link.

nPhase  = globalPack.nPhase;
c_all   = [];
ceq_all = [];

for i = 1:nPhase
    off  = globalPack.offsets(i);
    pk   = phasePack{i};
    z_i  = z(off + (1:pk.nDecVar));
    [t, x, u] = unpackPhaseDecVar(z_i, pk);

    F    = phase{i}.func;
    dt_i = (t(end) - t(1)) / (pk.nTime - 1);
    f       = F.dynamics(t, x, u);
    defects = F.defectCst(dt_i, x, f);
    ceq_dyn = reshape(defects, numel(defects), 1);

    % Path constraints
    if isempty(F.pathCst)
        c_path   = [];
        ceq_path = [];
    else
        [c_p, ceq_p] = F.pathCst(t, x, u);
        c_path   = c_p(:);
        ceq_path = ceq_p(:);
    end

    % Boundary constraints
    if isempty(F.bndCst)
        c_bnd   = [];
        ceq_bnd = [];
    else
        [c_b, ceq_b] = F.bndCst(t(1), x(:,1), t(end), x(:,end));
        c_bnd   = c_b(:);
        ceq_bnd = ceq_b(:);
    end

    c_all   = [c_all;   c_path;   c_bnd  ];  %#ok<AGROW>
    ceq_all = [ceq_all; ceq_dyn; ceq_path; ceq_bnd]; %#ok<AGROW>
end

% Inter-phase linkage constraints
if ~isempty(linkCst)
    bndVals = extractBoundaryValues(z, globalPack, phase, phasePack);
    [c_link, ceq_link] = linkCst(bndVals);
    c_all   = [c_all;   c_link(:)  ];
    ceq_all = [ceq_all; ceq_link(:)];
end

c   = c_all;
ceq = ceq_all;
end


function bndVals = extractBoundaryValues(z, globalPack, phase, phasePack)
% Return a struct array with boundary values for each phase.
% bndVals(i).t0, .x0, .tF, .xF

nPhase = globalPack.nPhase;
bndVals(nPhase) = struct('t0',[],'x0',[],'tF',[],'xF',[]);

for i = 1:nPhase
    off  = globalPack.offsets(i);
    pk   = phasePack{i};
    z_i  = z(off + (1:pk.nDecVar));
    [t, x, ~] = unpackPhaseDecVar(z_i, pk);
    bndVals(i).t0 = t(1);
    bndVals(i).x0 = x(:, 1);
    bndVals(i).tF = t(end);
    bndVals(i).xF = x(:, end);
end
end


function phaseSoln = unpackSolution(zSoln, globalPack, phase, phasePack, phaseNGrid, method)
% Unpack the global solution vector into per-phase solution structs.

nPhase = globalPack.nPhase;
phaseSoln(nPhase) = struct('grid',[],'interp',[],'info',[]);

for i = 1:nPhase
    off  = globalPack.offsets(i);
    pk   = phasePack{i};
    z_i  = zSoln(off + (1:pk.nDecVar));
    [tSoln, xSoln, uSoln] = unpackPhaseDecVar(z_i, pk);

    phaseSoln(i).grid.time    = tSoln;
    phaseSoln(i).grid.state   = xSoln;
    phaseSoln(i).grid.control = uSoln;

    % Interpolation functions
    phaseSoln(i).interp.state = ...
        @(t) interp1(tSoln', xSoln', t', 'linear', nan)';
    phaseSoln(i).interp.control = ...
        @(t) interp1(tSoln', uSoln', t', 'linear', nan)';

    % Error estimate (trapezoid collocation constraint)
    F        = phase{i}.func;
    fSoln    = F.dynamics(tSoln, xSoln, uSoln);
    nSeg     = phaseNGrid(i) - 1;
    nState   = pk.nState;

    dt_i = (tSoln(end) - tSoln(1)) / (phaseNGrid(i) - 1);
    defects_i = F.defectCst(dt_i, xSoln, fSoln);
    phaseSoln(i).info.maxDefect = max(abs(defects_i(:)));

    % Piecewise-quadratic state interpolation (same as trapezoid.m)
    phaseSoln(i).interp.state = @(t) bSpline2(tSoln, xSoln, fSoln, t);
    phaseSoln(i).interp.control = @(t) interp1(tSoln', uSoln', t', 'linear', nan)';
end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                    DEFECT FUNCTIONS                                     %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function defects = trapezoidDefects(dt, x, f)
% Trapezoid rule defects: x_{k+1} - x_k - dt/2*(f_k + f_{k+1}) = 0
nTime  = size(x, 2);
idxL   = 1:(nTime-1);
idxU   = 2:nTime;
defects = x(:,idxU) - x(:,idxL) - 0.5*dt*(f(:,idxL) + f(:,idxU));
end

function defects = hermiteSimpsonDefects(dt, x, f)
% Hermite-Simpson defects for grid laid out as [x0, xm, x1, xm, x2 ...]
% (Odd indices = primary nodes, even indices = midpoints)
nFull  = size(x, 2);          % should be 2*nSeg+1  (i.e. odd)
nSeg   = (nFull - 1) / 2;
i0 = 1:2:(nFull-2);           % left  primary nodes
im = 2:2:(nFull-1);           % midpoints
i1 = 3:2:nFull;               % right primary nodes

% Hermite interpolation constraint at midpoints
defects_mid = x(:,im) - 0.5*(x(:,i0)+x(:,i1)) - (dt/8)*(f(:,i0)-f(:,i1));

% Simpson quadrature constraint
defects_seg = x(:,i1) - x(:,i0) - (dt/6)*(f(:,i0) + 4*f(:,im) + f(:,i1));

defects = [defects_mid, defects_seg];
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                    INTERPOLATION HELPER                                 %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function x = bSpline2(tGrid, xGrid, fGrid, t)
% Piecewise quadratic interpolation (copied from trapezoid.m for self-containment)
[~, n] = size(xGrid);
k = length(t);
x = zeros(size(xGrid,1), k);
[~, bin] = histc(t, [-inf, tGrid, inf]);
bin = bin - 1;
for i = 1:(n-1)
    idx = (bin == i);
    if any(idx)
        h     = tGrid(i+1) - tGrid(i);
        delta = t(idx) - tGrid(i);
        x(:,idx) = bSpline2Core(h, delta, xGrid(:,i), fGrid(:,i), fGrid(:,i+1));
    end
end
outOfBounds = (bin == 0) | (bin == n+1);
x(:, outOfBounds) = nan;
if any(t == tGrid(end))
    x(:, t == tGrid(end)) = xGrid(:,end);
end
end

function x = bSpline2Core(h, delta, xLow, fLow, fUpp)
col  = ones(size(delta));
row  = ones(size(xLow));
delta = row * delta;
xLow  = xLow * col;
fLow  = fLow * col;
fUpp  = fUpp * col;
fDel  = (0.5/h) * (fUpp - fLow);
x = delta .* (delta .* fDel + fLow) + xLow;
end