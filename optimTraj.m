function soln = optimTraj(problem)
% soln = optimTraj(problem)
%
% Solves a (single- or multi-phase) trajectory optimization problem.
%
% =========================================================================
% SINGLE-PHASE USAGE  (backwards-compatible with original OptimTraj)
% =========================================================================
%
%   problem.func     -- struct of function handles (dynamics, pathObj, ...)
%   problem.bounds   -- struct of bound structs  (state, control, time, ...)
%   problem.guess    -- struct with fields: time, state, control
%   problem.options  -- scalar or array of option structs
%
%   soln             -- struct (or struct array if options is an array)
%                       .grid   .interp   .info   .problem
%
% =========================================================================
% MULTI-PHASE USAGE  (new interface, inspired by GPOPS-II)
% =========================================================================
%
%   problem.phase(i)   -- per-phase problem structs, each with sub-fields:
%
%     .func.dynamics(t,x,u)          -- phase dynamics
%     .func.pathObj(t,x,u)           -- phase path-cost integrand  [opt]
%     .func.bndObj(t0,x0,tF,xF)     -- phase boundary cost         [opt]
%     .func.pathCst(t,x,u)           -- phase path constraints      [opt]
%     .func.bndCst(t0,x0,tF,xF)     -- phase boundary constraints  [opt]
%
%     .bounds.initialTime.low / .upp
%     .bounds.finalTime.low   / .upp
%     .bounds.state.low       / .upp   [nState_i, 1]
%     .bounds.initialState.low/ .upp   [nState_i, 1]
%     .bounds.finalState.low  / .upp   [nState_i, 1]
%     .bounds.control.low     / .upp   [nControl_i, 1]
%
%     .guess.time     [1, nGuess_i]
%     .guess.state    [nState_i, nGuess_i]
%     .guess.control  [nControl_i, nGuess_i]
%
%   problem.linkCst(phases)   -- [opt] inter-phase linkage constraints
%     Signature:  [c, ceq] = linkCst(phases)
%     where phases(i).t0, .x0, .tF, .xF are the boundary values of phase i.
%     c   <= 0  (inequality)
%     ceq == 0  (equality)
%     Common use: enforce continuity   ceq = phases(i).xF - phases(i+1).x0
%
%   problem.linkObj(phases)   -- [opt] inter-phase / global objective term
%     Signature:  obj = linkObj(phases)
%
%   problem.options  -- scalar option struct (same fields as single-phase)
%       .method      -- transcription method applied to EVERY phase
%       .nlpOpt      -- fmincon options
%       .verbose     -- 0/1/2/3
%
% OUTPUT:
%   soln.phase(i)   -- per-phase solution structs  (grid, interp, info)
%   soln.info       -- top-level NLP info  (exitFlag, objVal, nlpTime, ...)
%   soln.problem    -- problem as solved (with defaults filled in)
%
% =========================================================================
% NOTES
% =========================================================================
%   * If problem.options is a struct array, optimTraj will warm-start each
%     successive solve with the previous solution (same as single-phase).
%   * The multi-phase solve builds ONE combined NLP sent to fmincon, so
%     inter-phase linkage constraints are handled exactly.
%   * Each phase can have a different number of states and controls.
%   * Analytic gradients are NOT yet supported in multi-phase mode.
%
% See also: optimTrajMultiPhase, phaseInputValidation, phaseDefaultOptions

%-- Detect single- vs multi-phase ----------------------------------------
if isfield(problem, 'phase')
    soln = optimTrajMultiPhase(problem);
else
    soln = optimTrajSinglePhase(problem);
end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function soln = optimTrajSinglePhase(problem)
% Legacy single-phase solve (backwards-compatible).

problem = inputValidation(problem);
problem = getDefaultOptions(problem);

nIter = length(problem.options);
soln(nIter) = struct('grid',[],'interp',[],'info',[],'problem',[]);
P = problem;

for iter = 1:nIter
    P.options = problem.options(iter);

    if P.options.verbose > 0
        disp('~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~');
        disp(['Running OptimTraj (single-phase), iteration ' num2str(iter)]);
    end

    if iter > 1
        P.guess = soln(iter-1).grid;
    end

    switch P.options.method
        case 'trapezoid'
            soln(iter) = trapezoid(P);
        case 'hermiteSimpson'
            soln(iter) = hermiteSimpson(P);
        case 'chebyshev'
            soln(iter) = chebyshev(P);
        case 'multiCheb'
            soln(iter) = multiCheb(P);
        case 'rungeKutta'
            soln(iter) = rungeKutta(P);
        case 'gpops'
            soln(iter) = gpopsWrapper(P);
        otherwise
            error('Invalid method. Type: ''help optimTraj'' for a valid list.');
    end
end
end
