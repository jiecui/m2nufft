function L = band_noise_factor(t, fmin, fmax)
    % BAND_NOISE_FACTOR factor of the covariance matrix of band-limited white noise
    %
    % Syntax:
    %   L = band_noise_factor(t, fmin, fmax)
    %
    % Input(s):
    %   t           - [array] time points (s)
    %   fmin        - [double] minimum frequency of the noise (Hz)
    %   fmax        - [double] maximum frequency of the noise (Hz)
    %
    % Output(s):
    %   L           - [array] N x N matrix. L * randn(N, 1) is real noise
    %                 sampled at t with unit power density in
    %                 fmin <= |f| <= fmax and zero elsewhere.
    %
    % Example:
    %
    % Note:
    %
    % References:
    %
    % See also mtnusp.BronezGPSS.gpssmat.

    % Copyright 2026 Richard J. Cui. Created: Tue 12/29/2026  8:45:00.000 PM
    % $Revision: 0.1 $  $Date: Tue 12/29/2026  8:45:00.000 PM $
    %
    % Mayo Clinic Foundation
    % Rochester, MN 55901, USA
    %
    % Email: Cui.Jie@mayo.edu

    % ======================================================================
    % parse inputs
    % ======================================================================
    arguments
        t (:, 1) double
        fmin (1, 1) double {mustBeNonnegative}
        fmax (1, 1) double {mustBeGreaterThan(fmax, fmin)}
    end % positional

    % ======================================================================
    % main
    % ======================================================================
    R = mtnusp.BronezGPSS.gpssmat(0, fmax, t);

    if fmin == 0
        L = chol(R, 'lower');
    else
        % nearly singular because of the empty band |f| < fmin, so chol fails
        R = R - mtnusp.BronezGPSS.gpssmat(0, fmin, t);
        [V, d] = eig((R + R') / 2, 'vector');
        L = V .* sqrt(max(d, 0))';
    end % if

end % function band_noise_factor

% [EOF]
