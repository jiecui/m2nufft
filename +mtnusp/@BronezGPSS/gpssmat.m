function R = gpssmat(fc, fw, t)
    % MTNUSP.BRONEZGPSS.GPSSMAT construct GPSS matrix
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
    %   Rows and columns of R follow the order of t.
    %
    % References:
    %
    % See also .

    % 2023-2026 Richard J. Cui. Created: Tue 12/12/2023  5:46:36.143 PM
    % $Revision: 0.5 $  $Date: Tue 12/29/2026  8:39:36.873 PM $
    %
    % Mayo Clinic Foundation
    % Rochester, MN 55901, USA
    %
    % Email: Cui.Jie@mayo.edu

    % ======================================================================
    % parse inputs
    % ======================================================================
    arguments
        fc (1, 1) double % center frequency of frequency band of interest (Hz)
        fw (1, 1) double % half-band width (Hz)
        t (:, 1) double % time points
    end % positional

    % ======================================================================
    % main
    % ======================================================================
    % calculate the GPSS Matrix
    % -------------------------
    N = length(t);
    R = zeros(N, N);

    for i = 1:N

        for j = i:N

            tau_ij = t(i) - t(j);

            if tau_ij == 0
                R(i, j) = 2 * fw; % diagonal or duplicate time points
                R(j, i) = 2 * fw;
            else
                R(i, j) = sin(2 * pi * fw * tau_ij) / (pi * tau_ij) ...
                    * exp(2 * pi * 1j * fc * tau_ij);
                R(j, i) = conj(R(i, j));
            end % for j

        end % for i

    end % function gpssmat

    % deal with MATLAB numerical issue
    % --------------------------------
    R(abs(R) < 1e-10) = 0;

end % function gpssmat

% [EOF]
