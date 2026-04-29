function [c, ceq] = linkCstContinuity(phases, stateMap)
% [c, ceq] = linkCstContinuity(phases, stateMap)
%
% Pre-built linkage constraint that enforces state continuity between
% consecutive phases.  Each row of stateMap specifies which state indices
% to link across the phase junction.
%
% USAGE (inside optimTraj problem setup):
%
%   problem.linkCst = @(ph) linkCstContinuity(ph);
%      -- links ALL states of phase i to phase i+1  (assumes same nState)
%
%   problem.linkCst = @(ph) linkCstContinuity(ph, stateMap);
%      -- stateMap(k,:) = [phase_from, state_from_idx, phase_to, state_to_idx]
%         Enforces phases(phase_from).xF(state_from_idx) ==
%                   phases(phase_to).x0(state_to_idx)
%
% INPUTS:
%   phases   -- struct array from optimTrajMultiPhase (bndVals)
%               Each element has: .t0, .x0, .tF, .xF
%   stateMap -- [nLinks, 4] mapping matrix  (optional)
%               If omitted: full continuity between consecutive phases.
%
% OUTPUTS:
%   c   -- [] (no inequality constraints generated)
%   ceq -- column vector of continuity equality constraints

c = [];
nPhase = length(phases);

if nargin < 2 || isempty(stateMap)
    % Default: link ALL states between every consecutive pair
    ceq = [];
    for i = 1:(nPhase-1)
        ceq = [ceq; phases(i).xF - phases(i+1).x0]; %#ok<AGROW>
    end
else
    % User-specified map
    nLinks = size(stateMap, 1);
    ceq    = zeros(nLinks, 1);
    for k = 1:nLinks
        from_phase = stateMap(k, 1);
        from_state = stateMap(k, 2);
        to_phase   = stateMap(k, 3);
        to_state   = stateMap(k, 4);
        ceq(k) = phases(from_phase).xF(from_state) - ...
                 phases(to_phase).x0(to_state);
    end
end
end