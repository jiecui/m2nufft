classdef NUHybrid < mtnusp.NUContinuous
    % Class NUHYBRID coherency between a continuous signal and a point process

    % Copyright 2022-2026 Richard J. Cui. Created: Sun 07/17/2022  2:31:32.066 PM
    % $Revision: 0.2 $  $Date: Tue 12/29/2026  8:15:00.000 PM $
    %
    % Rocky Creek Dr. NE
    % Rochester, MN 55906, USA
    %
    % Email: richard.cui@utoronto.ca

    properties

    end % properties

    methods

        function this = NUHybrid(x, t)
            arguments
                x (:, :) double = double.empty(1, 0) % continuous signal n x channels
                t (1, :) double = double.empty(1, 0) % time instances of sampling signal
            end % arguments

            this@mtnusp.NUContinuous(x, t);
        end

    end % methods

    % other methods
    % -------------
    methods
        varargout = nucoherencycpb(this, varargin) % coherency between nonuniformly sampled continous signal and binned point process
    end % methods
end % classdef

% [EOF]
