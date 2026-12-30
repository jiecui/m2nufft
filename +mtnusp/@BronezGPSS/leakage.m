function gamma = leakage(lambda)
    % MTNUSP.BRONEZGPSS.LEAKAGE estimate the leakage, or the sidelobe energy, of weight sequences
    %
    % Syntax:
    %
    % Input(s):
    %
    % Output(s):
    %
    % Example:
    %
    % Note:
    %
    % References:
    %
    % See also .

    % Richard J. Cui. Created: Tue 12/19/2023  9:07:47.643 AM
    % $Revision: 0.2 $  $Date: Tue 12/29/2026  8:15:00.000 PM $
    %
    % Mayo Clinic Foundation
    % Rochester, MN 55901, USA
    %
    % Email: Cui.Jie@mayo.edu

    % ======================================================================
    % parse inputs
    % ======================================================================
    arguments
        lambda (1, :) double {mustBeReal, mustBeFinite, mustBeNonnegative} % eigenvalues
    end % positional

    % ======================================================================
    % main
    % ======================================================================
    gamma = 10 * log10(1 - min(lambda, 1)); % sidelobe energy (dB); clamp round-off above 1

end % function leakage

% [EOF]
