function [c, ceq] = linkCstFull(phases)
% [c, ceq] = linkCstFull(phases)
%
% Enforces both state AND time continuity across all consecutive phase
% boundaries.  Convenience wrapper combining the two common link types.
%
% USAGE:
%   problem.linkCst = @(ph) linkCstFull(ph);

[c1, ceq1] = linkCstContinuity(phases);
[c2, ceq2] = linkCstTimeContinuity(phases);
c   = [c1;   c2  ];
ceq = [ceq1; ceq2];
end