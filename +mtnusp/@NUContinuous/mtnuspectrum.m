function [S, f] = mtnuspectrum(this, x, t, options)
    % NUCONTINUOUS.MTNUSPECTRUM spectral estimation using MTNUFFT method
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
    %   NormMethod is 'BGNorm' by default, which is less biased than 'L2Norm'
    %   for irregular sampling. Given Tapers are not normalized, so they must
    %   match NormMethod, e.g., the third output of mtnufft called with the
    %   same NormMethod and Halfbandwidth.
    %
    %   DuplicateTimes sets how samples with the same time stamp are merged:
    %   "average" (default) or "random" (choose one of them; use rng to
    %   repeat the choice).
    %
    % References:
    %
    % See also .

    % Copyright 2023-2026 Richard J. Cui. Created: Wed 10/11/2023 10:27:08.208 PM
    % $Revision: 0.9 $  $Date: Tue 12/29/2026 10:43:12.600 PM $
    %
    % Rocky Creek Dr. NE
    % Rochester, MN 55906, USA
    %
    % Email: richard.cui@utoronto.ca

    % ======================================================================
    % parse inputs
    % ======================================================================
    arguments
        this (1, 1) mtnusp.NUContinuous
        x (:, :) double = double.empty(1, 0) % input signal either vector or matrix n x channels
        t (1, :) double = double.empty(1, 0) % time vector of sampling instants
    end % positional

    arguments
        options.Halfbandwidth (1, 1) double = .05 % half bandwidth of analysis bands (Hz)
        options.MaxFrequency (1, 1) double = nan % maximum frequency of signal x (Hz) (nan: average Nyquist)
        options.NormMethod (1, 1) string ...
            {mustBeMember(options.NormMethod, {'L2Norm', 'BGNorm'})} = 'BGNorm' % normalization method
        options.NumberTapers (1, 1) double = nan % number of tapers
        options.TimeHalfbandwidth (1, 1) double = 0 % TW = time x halfbandwidth
        options.Tapers (:, :) double = double.empty(1, 0) % tapers to use for multitaper method
        options.QuerryFrequencies (1, :) double = double.empty(1, 0) % frequencies of evaluation
        options.DuplicateTimes (1, 1) string ...
            {mustBeMember(options.DuplicateTimes, ["average", "random"])} = "average" % samples with the same time stamp
    end % optional

    % ======================================================================
    % main
    % ======================================================================
    % estimate the power spectrum
    % ---------------------------
    % mtnufft fills in empty inputs and the default frequencies and tapers
    [J, f] = this.mtnufft(x, t, ...
        QuerryFrequencies = options.QuerryFrequencies, ...
        MaxFrequency = options.MaxFrequency, ...
        NormMethod = options.NormMethod, ...
        Halfbandwidth = options.Halfbandwidth, ...
        TimeHalfbandwidth = options.TimeHalfbandwidth, ...
        Tapers = options.Tapers, ...
        NumberTapers = options.NumberTapers, ...
        DuplicateTimes = options.DuplicateTimes); % J = f x tapers x channels
    S = mean(abs(J) .^ 2, 2); % average over tapers
    S = reshape(S, size(J, 1), []); % frequencies x channels

end % function mtnuspectrum

% [EOF]
