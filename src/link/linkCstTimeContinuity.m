function [c, ceq] = linkCstTimeContinuity(phases)
% [c, ceq] = linkCstTimeContinuity(phases)
%
% Enforces that the final time of phase i equals the initial time of
% phase i+1.  Use when time must be continuous across phases.
%
% USAGE:
%   problem.linkCst = @(ph) linkCstTimeContinuity(ph);

c   = [];
nPhase = length(phases);
ceq = zeros(nPhase-1, 1);
for i = 1:(nPhase-1)
    ceq(i) = phases(i).tF - phases(i+1).t0;
end
end