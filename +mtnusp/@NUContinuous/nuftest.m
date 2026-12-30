function [Fval, A, f, sig, sd] = nuftest(this, x, t, options)
    % MTNUSP.NUCONTINUOUS.NUFTEST compute F-test of nonuniformly sampled signals using Thomson's multitaper method
    %
    % Syntax:
    %
    % Input(s):
    %
    % Output(s):
    %   Fval        - (F-statistic in frequency x channels/trials format)
    %   A           - (Line amplitude for X in frequency x channels/trials form)
    %   f           - (frequencies of evaluation)
    %   sig         - (F distribution (1-p)% confidence level)
    %   sd          - (standard deviation of the amplitude A)
    %
    % Example:
    %
    % Note:
    %   The default normalization 'BGNorm' follows Eq. 11 of Cui et al.
    %   (2025). Set MaxFrequency if the signal band differs from the average
    %   Nyquist frequency.
    %
    %   DuplicateTimes sets how samples with the same time stamp are merged:
    %   "average" (default) or "random" (choose one of them; use rng to
    %   repeat the choice).
    %
    % References:
    %
    %   Percival, D. B., & Walden, A. T. (1993). Spectral analysis for
    %       physical applications : multitaper and conventional univeriate
    %       techniques. Cambridge; New York, NY, USA: Cambridge University
    %       Press.
    %
    % See also ftestc (chronux).

    % 2022-2026 Richard J. Cui. Created: Sun 06/19/2022  5:00:37.191 PM
    % $Revision: 1.0 $  $Date: Tue 12/29/2026 10:34:19.161 PM $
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
        options.TimeHalfbandwidth (1, 1) double = 0 % TW = time x halfbandwidth (0: T x Halfbandwidth)
        options.QuerryFrequencies (1, :) double = double.empty(1, 0) % frequencies of evaluation
        options.Tapers (:, :) double = double.empty(1, 0) % tapers at sampling instants (default: interpolated DPSS)
        options.NumberTapers (1, 1) double = nan % number of tapers (ignored if Tapers is given)
        options.PValue (1, 1) double = 0.05
        options.NormMethod (1, 1) string ...
            {mustBeMember(options.NormMethod, {'L2Norm', 'BGNorm'})} = 'BGNorm' % taper normalization
        options.Halfbandwidth (1, 1) double = .05 % half bandwidth of analysis bands (Hz)
        options.MaxFrequency (1, 1) double = nan % maximum frequency of signal x (Hz) (nan: average Nyquist)
        options.DuplicateTimes (1, 1) string ...
            {mustBeMember(options.DuplicateTimes, ["average", "random"])} = "average" % samples with the same time stamp
    end % optional

    % ======================================================================
    % main
    % ======================================================================
    % parameters
    % ----------
    if isempty(x)
        x = this.Signal;
        assert(~isempty(x), 'NUContinuous.nuftest: x is empty')
    end % if

    if isvector(x)
        x = x(:);
    end % if

    if isempty(t)
        t = this.SamplingTimes;
        assert(~isempty(t), 'NUContinuous.nuftest: t is empty')
    end % if

    assert(size(x, 1) == numel(t), 'NUContinuous.nuftest: x and t must have the same length')
    [t, x, tapers] = mtnusp.merge_duplicates(t, x, options.DuplicateTimes, options.Tapers);

    % compute F-test (Eqs. 30 and 31 of Cui et al., 2025)
    % ---------------------------------------------------
    [N, C] = size(x);
    avg_d_t = (max(t) - min(t)) / (N - 1);

    % eigencoefficients and the tapers at the sampling instants used to get them
    [J, f, D] = this.mtnufft(x, t, ...
        QuerryFrequencies = options.QuerryFrequencies, ...
        TimeHalfbandwidth = options.TimeHalfbandwidth, ...
        NumberTapers = options.NumberTapers, ...
        Tapers = tapers, ...
        NormMethod = options.NormMethod, ...
        Halfbandwidth = options.Halfbandwidth, ...
        MaxFrequency = options.MaxFrequency);
    K = size(D, 2);
    assert(K >= 2, 'NUContinuous.nuftest: at least 2 tapers are required')

    % H0 must carry the same scale factor as J
    switch options.NormMethod
        case 'L2Norm'
            scale = avg_d_t;
        case 'BGNorm'
            scale = 1 / sqrt(2 * options.Halfbandwidth);
    end % switch

    Nf = numel(f);
    H0 = sum(D(:, :, 1), 1) * scale; % 1 x K
    H0sq = sum(H0 .^ 2);
    A = reshape(sum(J .* H0, 2), Nf, C) / H0sq; % amplitudes - f x C
    Jhat = reshape(A, Nf, 1, C) .* H0; % fitted value for the fft

    % F-statistic
    num = (K - 1) .* (abs(A) .^ 2) .* H0sq; %numerator for F-statistic
    den = reshape(sum(abs(J - Jhat) .^ 2, 2), Nf, C); % denominator for F-statistic
    Fval = num ./ den; % F-statisitic
    sig = finv(1 - options.PValue, 2, 2 * K - 2); % F-distribution (1-p) percential
    var = den ./ ((K - 1) * H0sq); % variance of amplitude (unbiased; ftestc of Chronux divides by K)
    sd = sqrt(var); % standard deviation of amplitude

end % function nuftest

% [EOF]
