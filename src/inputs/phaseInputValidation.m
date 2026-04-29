function ph = phaseInputValidation(ph, phaseIndex)
% ph = phaseInputValidation(ph, phaseIndex)
%
% Validates and fills default values for a single phase struct.
% Called by optimTrajMultiPhase for each element of problem.phase.
%
% INPUTS:
%   ph         -- phase struct (problem.phase(i))
%   phaseIndex -- integer index of this phase (for error messages)
%
% OUTPUTS:
%   ph         -- validated and completed phase struct

tag = sprintf('problem.phase(%d)', phaseIndex);

%--- Function handles ---------------------------------------------------
if ~isfield(ph, 'func')
    error('optimTraj:phaseValidation', ...
          '%s.func cannot be omitted.', tag);
end
if ~isfield(ph.func, 'dynamics') || isempty(ph.func.dynamics)
    error('optimTraj:phaseValidation', ...
          '%s.func.dynamics cannot be omitted.', tag);
end
if ~isfield(ph.func, 'pathObj'),  ph.func.pathObj = []; end
if ~isfield(ph.func, 'bndObj'),   ph.func.bndObj  = []; end
if ~isfield(ph.func, 'pathCst'),  ph.func.pathCst = []; end
if ~isfield(ph.func, 'bndCst'),   ph.func.bndCst  = []; end

%--- Initial guess -------------------------------------------------------
if ~isfield(ph, 'guess')
    error('optimTraj:phaseValidation', ...
          '%s.guess cannot be omitted.', tag);
end
if ~isfield(ph.guess, 'time')
    error('optimTraj:phaseValidation', ...
          '%s.guess.time cannot be omitted.', tag);
end
if ~isfield(ph.guess, 'state')
    error('optimTraj:phaseValidation', ...
          '%s.guess.state cannot be omitted.', tag);
end
if ~isfield(ph.guess, 'control')
    error('optimTraj:phaseValidation', ...
          '%s.guess.control cannot be omitted.', tag);
end

[checkOne, nTimeGuess] = size(ph.guess.time);
[nState, checkTS]      = size(ph.guess.state);
[nControl, checkTC]    = size(ph.guess.control);

if nTimeGuess < 2 || checkOne ~= 1
    error('optimTraj:phaseValidation', ...
          '%s.guess.time must be [1, nTime] with nTime >= 2.', tag);
end
if checkTS ~= nTimeGuess
    error('optimTraj:phaseValidation', ...
          '%s.guess.state must be [nState, nTime].', tag);
end
if checkTC ~= nTimeGuess
    error('optimTraj:phaseValidation', ...
          '%s.guess.control must be [nControl, nTime].', tag);
end

%--- Bounds --------------------------------------------------------------
if ~isfield(ph, 'bounds'), ph.bounds = struct(); end

ph.bounds.initialTime  = checkLowUpp(ph.bounds, 'initialTime',  1,       1,  tag);
ph.bounds.finalTime    = checkLowUpp(ph.bounds, 'finalTime',    1,       1,  tag);
ph.bounds.state        = checkLowUpp(ph.bounds, 'state',        nState,  1,  tag);
ph.bounds.initialState = checkLowUpp(ph.bounds, 'initialState', nState,  1,  tag);
ph.bounds.finalState   = checkLowUpp(ph.bounds, 'finalState',   nState,  1,  tag);
ph.bounds.control      = checkLowUpp(ph.bounds, 'control',      nControl,1,  tag);

% Enforce t0 <= tF
if ph.bounds.initialTime.low > ph.bounds.finalTime.low || ...
   ph.bounds.initialTime.upp > ph.bounds.finalTime.upp
    error('optimTraj:phaseValidation', ...
          '%s: finalTime bounds must be >= initialTime bounds.', tag);
end

end


%--- Helper: check / fill a bounds sub-struct ----------------------------
function b = checkLowUpp(bounds, field, nRow, nCol, tag)
if ~isfield(bounds, field)
    b = struct('low', -inf(nRow,nCol), 'upp', inf(nRow,nCol));
    return;
end
b = bounds.(field);

if ~isfield(b, 'low'), b.low = -inf(nRow, nCol); end
if ~isfield(b, 'upp'), b.upp =  inf(nRow, nCol); end

if ~isequal(size(b.low), [nRow, nCol])
    error('optimTraj:phaseValidation', ...
          '%s.bounds.%s.low must be [%d, %d].', tag, field, nRow, nCol);
end
if ~isequal(size(b.upp), [nRow, nCol])
    error('optimTraj:phaseValidation', ...
          '%s.bounds.%s.upp must be [%d, %d].', tag, field, nRow, nCol);
end
if any(b.upp(:) - b.low(:) < 0)
    error('optimTraj:phaseValidation', ...
          '%s.bounds.%s.upp must be >= .low everywhere.', tag, field);
end
end
