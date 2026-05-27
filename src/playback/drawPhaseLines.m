function drawPhaseLines(tBounds,varargin)
% Draw vertical dashed lines at phase boundaries
    ax = gca;
    xline(ax, tBounds(1:end-1),'HandleVisibility','off', varargin{:});
end
