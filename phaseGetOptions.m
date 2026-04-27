function ph = phaseGetOptions(ph, globalOpt)
% ph = phaseGetOptions(ph, globalOpt)
%
% Fills per-phase transcription options, inheriting from the global options
% struct.  Phase-level overrides take precedence.
%
% INPUTS:
%   ph        -- phase struct (already validated by phaseInputValidation)
%   globalOpt -- top-level options struct from problem.options
%
% OUTPUTS:
%   ph        -- phase struct with ph.options filled in

if ~isfield(ph, 'options'), ph.options = struct(); end

% Inherit method from global options
if ~isfield(ph.options, 'method')
    if isfield(globalOpt, 'method')
        ph.options.method = globalOpt.method;
    else
        ph.options.method = 'trapezoid';
    end
end

% Number of grid points
if ~isfield(ph.options, 'nGrid')
    % Try method-specific global setting first
    method = ph.options.method;
    if isfield(globalOpt, method) && isfield(globalOpt.(method), 'nGrid')
        ph.options.nGrid = globalOpt.(method).nGrid;
    elseif isfield(globalOpt, 'defaultAccuracy')
        switch lower(globalOpt.defaultAccuracy)
            case 'low',    ph.options.nGrid = 10;
            case 'medium', ph.options.nGrid = 25;
            case 'high',   ph.options.nGrid = 50;
            otherwise,     ph.options.nGrid = 25;
        end
    else
        ph.options.nGrid = 25;   % sensible default
    end
end

% Verbosity
if ~isfield(ph.options, 'verbose')
    if isfield(globalOpt, 'verbose')
        ph.options.verbose = globalOpt.verbose;
    else
        ph.options.verbose = 1;
    end
end

end
