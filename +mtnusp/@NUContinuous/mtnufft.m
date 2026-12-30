function [J, f, D] = mtnufft(this, x, t, options)
    % MTNUSP.NUCONTINUOUS.MTNUFFT Compute nonuniform FFT using multitaper method
    %
    % Syntax:
    %   [J, f, D] = mtnufft(this)
    %   [J, f, D] = mtnufft(this, x)
    %   [J, f, D] = mtnufft(this, x, t)
    %   [J, f, D] = mtnufft(this, x, t, Name, Value)
    %
    % Input(s):
    %   this        - mtnusp.NUContinuous object
    %   x           - input signal either vector or matrix n x channels
    %   t           - time vector of sampling instants
    %
    % Name-Value Pair(s):
    %   'Halfbandwidth'     - half bandwidth of analysis bands (Hz)
    %                         Default: 0.05
    %   'MaxFrequency'      - maximum frequency of signal x (Hz), used by BGNorm
    %                         Default: nan (use average Nyquist frequency)
    %   'NumberTapers'      - number of tapers (ignored if Tapers is given)
    %                         Default: nan (use 2*TW-1)
    %   'NormMethod'        - normalization method
    %                         'BGNorm'  - normalize taper to be consistent with Bronez GPSS (default)
    %                         'L2Norm'  - normalize taper to unit L2 norm
    %   'TimeHalfbandwidth' - TW = time x halfbandwidth
    %                         Default: 0 (use T x Halfbandwidth)
    %   'Tapers'            - tapers at the sampling instants, N x K
    %                         Default: [] (use interpolated DPSS)
    %   'QuerryFrequencies' - frequencies of evaluation
    %                         Default: [] (use (0:N-1)/T)
    %   'DuplicateTimes'    - how to merge samples with the same time stamp
    %                         'average' - mean of the samples (default)
    %                         'random'  - one sample chosen at random (use rng
    %                                     to repeat the choice)
    %
    % Output(s):
    %   J           - nonuniform FFT of signal x at frequencies f
    %   f           - frequencies of evaluation
    %   D           - taper sequence at time instants t (at unique(t, 'stable')
    %                 if t has duplicates)
    %
    % Example:
    %   % generate nonuniformly sampled signal
    %   fs = 1; % sampling frequency (Hz)
    %   T = 100; % duration (seconds)
    %   N = fs * T; % number of samples
    %   t = sort(T * rand(N, 1)); % random sampling instants
    %   x = sin(2 * pi * .1 * t) + 0.5 * randn(N, 1); % signal samples
    %   nus = mtnusp.NUContinuous(x, t);
    %
    % Note:
    %   Given Tapers are not normalized, so they must match NormMethod, e.g.,
    %   the output D of a call with the same NormMethod and Halfbandwidth.
    %
    % References:
    %
    %   Dutt, A., & Rokhlin, V. (1993). Fast Fourier Transforms for
    %        Nonequispaced Data. SIAM Journal on Scientific Computing,14(6),
    %        1368-1393. doi:10.1137/0914081
    %
    %   Springford, A., Eadie, G. M., & Thomson, D. J. (2020). Improving the
    %        Lomb–Scargle Periodogram with the Thomson Multitaper. The
    %        Astronomical Journal, 159(5), 205. doi:10.3847/1538-3881/ab7fa1
    %
    % See also .

    % 2022-2026 Richard J. Cui. Created: Sat 06/18/2022 10:27:31.613 PM
    % $Revision: 1.8 $  $Date: Tue 12/29/2026 10:43:12.599 PM $
    %
    % Rocky Creek Dr. NE
    % Rochester, MN 55906, USA
    %
    % Email: richard.jie.cui@gmail.com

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
        options.NumberTapers (1, 1) double = nan % number of tapers
        options.NormMethod (1, 1) string ...
            {mustBeMember(options.NormMethod, {'L2Norm', 'BGNorm'})} = 'BGNorm' % normalization method
        options.TimeHalfbandwidth (1, 1) double = 0 % TW = time x halfbandwidth
        options.Tapers (:, :) double = double.empty(1, 0) % tapers to use for multitaper method
        options.QuerryFrequencies (1, :) double = double.empty(1, 0) % frequencies of evaluation
        options.DuplicateTimes (1, 1) string ...
            {mustBeMember(options.DuplicateTimes, ["average", "random"])} = "average" % samples with the same time stamp
    end % optional

    f_w = options.Halfbandwidth;
    fmax = options.MaxFrequency;
    assert(isnan(fmax) || fmax > 0, 'NUContinuous.mtnufft: fmax must be positive')
    norm_method = options.NormMethod;

    % ======================================================================
    % main
    % ======================================================================
    % parameters
    % ----------
    if isempty(x)
        x = this.Signal;
        assert(~isempty(x), 'NUContinuous.mtnufft: x is empty')
    end % if

    if isvector(x)
        x = x(:);
    end % if

    if isempty(t)
        t = this.SamplingTimes;
        assert(~isempty(t), 'NUContinuous.mtnufft: t is empty')
    end % if

    % normalize t (x, t and tapers may be in any order, as long as they match)
    t = t - min(t);

    assert(size(x, 1) == numel(t), 'NUContinuous.mtnufft: x and t must have the same length')
    [t, x, tapers] = mtnusp.merge_duplicates(t, x, options.DuplicateTimes, options.Tapers);

    % * options
    TW = options.TimeHalfbandwidth;
    fvec = options.QuerryFrequencies;
    num_taper = options.NumberTapers;

    % compute taper sequence (default: DPSS)
    % --------------------------------------
    % * average sampling interval
    N = length(t);
    D = max(t);
    avg_d_t = D / (N - 1); % consistent with uniformly sampled signal
    T = avg_d_t * N;

    if isnan(fmax)
        fmax = 1 / (2 * avg_d_t);
    end % if

    % * frequency points of interest
    if isempty(fvec)
        fvec = (0:N - 1) / T;
    end % if

    f = fvec;

    % * calculate uniform Slepian (DPSS)
    if TW == 0
        TW = T * f_w;
    end % if

    if isnan(num_taper)
        K = floor(2 * TW - 1);
    else
        K = num_taper;
    end % if

    if isempty(tapers)
        assert(K >= 1, ...
        'NUContinuous.mtnufft: no taper; increase TimeHalfbandwidth or Halfbandwidth')
        tapers = dpss(N, TW, K);
        % ***********************************************************
        % * interpolate Slepian (DPSS) to time instants of sampling *
        % ***********************************************************
        % This part is a core idea. Need error analysis (Springford 2020).
        v = (0:N - 1) * avg_d_t; % time vector of sampling instants of DPSS

        dps_x = zeros(size(tapers));

        for k = 1:K
            dps_k = interp1(v, tapers(:, k), t, 'spline');
            dps_x(:, k) = dps_k;
        end % for

        % normalization
        switch norm_method
            case 'L2Norm'

                for k = 1:K
                    dps_k = dps_x(:, k);
                    dps_x(:, k) = dps_k / norm(dps_k, 2); % normalize DPSS
                end % for

                dps_x = dps_x * sqrt(1 / avg_d_t); % make it consistent with Percival book (Chronux)

            case 'BGNorm'
                dps_x = dps_x .* sqrt(2 * f_w ./ band_energy(dps_x, t, fmax));
        end % switch

    else

        if isrow(tapers) == true
            dps_x = tapers.';
        else
            dps_x = tapers;
        end % if

        K = size(dps_x, 2);

    end % if

    assert(size(dps_x, 1) == N, ...
    'NUContinuous.mtnufft: Taper must have the same length as t')

    % compute multitaper spectrum of nonuniformly sampled data
    % --------------------------------------------------------
    num_chans = size(x, 2);
    D = dps_x(:, :, ones(1, num_chans));
    Y = x(:, :, ones(1, K));
    Y = permute(Y, [1, 3, 2]);
    X = Y .* D;
    J = nufft(X, t, fvec);

    switch norm_method
        case 'L2Norm'
            J = J * avg_d_t; % make consistent with Percival book (Chronux)
        case 'BGNorm'
            J = J / sqrt(2 * f_w);
    end % switch

end % function mtnufft

% ==========================================================================
% subroutines
% ==========================================================================
function r = band_energy(V, t, fmax)
    % energy of each taper in the signal band [-fmax, fmax], which equals
    % diag(V' * R * V) with R = gpssmat(0, fmax, t)

    arguments
        V (:, :) double % real tapers N x K
        t (1, :) double % time points
        fmax (1, 1) double % maximum frequency of the signal (Hz)
    end % positional

    N = size(V, 1);
    num_nodes = 10; % per panel
    num_panels = ceil(2 * fmax * (max(t) - min(t))) + 1;

    if N <= 2000 || num_nodes * num_panels >= N ^ 2
        R = mtnusp.BronezGPSS.gpssmat(0, fmax, t);
        r = sum(V .* (R * V), 1);
        return
    end % if

    % long signals: integrate the taper spectra instead of building R (N x N).
    % A panel spans at most half a cycle of the fastest oscillation of |W|^2,
    % so Gauss-Legendre quadrature is accurate to round-off.
    k = 1:num_nodes - 1;
    b = k ./ sqrt(4 * k .^ 2 - 1);
    [U, nodes] = eig(diag(b, 1) + diag(b, -1), 'vector');
    weights = 2 * U(1, :)' .^ 2;
    width = fmax / num_panels;
    block = 200000; % panels per call, to limit memory
    r = zeros(1, size(V, 2));

    % the same node of all panels forms a uniform frequency grid, for which
    % nufft is much faster than for arbitrary frequencies
    for m = 1:num_nodes

        for first = 0:block:num_panels - 1
            num = min(block, num_panels - first);
            f0 = width * (first + (nodes(m) + 1) / 2);
            W = nufft(V .* exp(-2i * pi * f0 * t(:)), t * width, 0:num - 1);
            r = r + weights(m) * width * sum(abs(W) .^ 2, 1); % both signs of f
        end % for

    end % for

end % function

% [EOF]
