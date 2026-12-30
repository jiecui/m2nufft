function [pxx, px] = spectrumgpss(this)
    % MTNUSP.BRONEZGPSS.GPSSSPECTRUM power spectrum estimation using GPSS tapering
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

    % Richard J. Cui. Created: Fri 12/22/2023  5:46:06.170 PM
    % $Revision: 0.5 $  $Date: Tue 12/29/2026  9:37:04.782 PM $
    %
    % Mayo Clinic Foundation
    % Rochester, MN 55901, USA
    %
    % Email: Cui.Jie@mayo.edu

    % ======================================================================
    % parse inputs
    % ======================================================================
    arguments
        this (1, 1) mtnusp.BronezGPSS
    end % positional

    % ======================================================================
    % main
    % ======================================================================
    % estmate the integrated power (selects the dominant eigs if needed)
    % ------------------------------------------------------------------
    px = this.est_int_spectrum();

    % convert to power density
    % ------------------------
    bw = px.Upper_Hz - px.Lower_Hz;
    pxx = px.IntPower ./ bw; % accumulated power

end % function gpssspectrum

% [EOF]
