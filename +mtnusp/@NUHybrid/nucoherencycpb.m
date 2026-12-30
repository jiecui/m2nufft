function [C, phi, S12, S1, S2, f, zerosp, confC, phistd, Cerr] = nucoherencycpb(this, y, x, t, options)
    % NUHYBRID.NUCOHERENCYCPB multitaper coherency between nonuniformly sampled continuous and binned point process
    %
    % Syntax:
    %   [C, phi, S12, S1, S2, f, zerosp] = nucoherencycpb(this, y, x, t, Name, Value)
    %
    % Input(s):
    %
    % Output(s):
    %
    % Example:
    %
    % Note:
    %   Need Chronux software toolbox.
    %
    %   DuplicateTimes sets how samples with the same time stamp are merged:
    %   "average" (default) or "random" (choose one of them; use rng to
    %   repeat the choice).
    %   A random choice is the same for x and y.
    %
    % References:
    %
    % See also .

    % 2022-2026 Richard J. Cui. Created: Wed 07/06/2022 10:31:30.356 PM
    % $Revision: 0.7 $  $Date: Tue 12/29/2026 10:43:12.601 PM $
    %
    % Rocky Creek Dr. NE
    % Rochester, MN 55906, USA
    %
    % Email: richard.cui@utoronto.ca

    % ======================================================================
    % parse inputs
    % ======================================================================
    arguments
        this (1, 1) mtnusp.NUHybrid
        y (:, :) double % binned point process - samples x channels/trials
        x (:, :) double = [] % input nonuniform signal either vector or matrix - samples x channels/trials
        t (1, :) double = [] % time vector of nonuniformly sampling instants
    end % positional

    arguments
        options.TimeHalfbandwidth (1, 1) double = 0 % TW = time x halfbandwidth
        options.QuerryFrequencies (1, :) double = double.empty(1, 0) % frequencies of evaluation
        options.Tapers (:, :) double = double.empty(1, 0) % tapers to use for multitaper method
        options.NumberTapers (1, 1) double = nan % number of tapers
        options.TrialAverage (1, 1) logical = false % average across trials/channels
        options.FiniteSizeCorrection (1, 1) logical = false % wheter use finite size correction
        options.ErrorType (1, :) double = 0 % error calculation  - optional (Default 0).
        % [1 p] - Theoretical error bars;
        % [2 p] - Jackknife error bars;
        % [0 p] or 0 - no error bars (confC, phistd and Cerr are empty)
        % p     - p-value for estimation (e.g., 0.05)
        options.Halfbandwidth (1, 1) double = .05 % half bandwidth, used if TimeHalfbandwidth is 0
        options.DuplicateTimes (1, 1) string ...
            {mustBeMember(options.DuplicateTimes, ["average", "random"])} = "average" % samples with the same time stamp
    end % optional

    % ======================================================================
    % main
    % ======================================================================
    % parameters
    % ----------
    % * required
    if isvector(y)
        y = y(:);
    end % if

    if isempty(x)
        x = this.Signal;
        assert(~isempty(x), 'NUHybrid.nucoherencycpb: x is empty')
    end % if

    if isvector(x)
        x = x(:);
    end % if

    if isempty(t)
        t = this.SamplingTimes;
        assert(~isempty(t), 'NUHybrid.nucoherencycpb: t is empty')
    end % if

    % normalize t (x, y and t may be in any order, as long as they match)
    t = t - min(t);

    assert(size(x, 1) == numel(t), 'NUHybrid.nucoherencycpb: x and t must have the same length')
    assert(size(x, 1) == size(y, 1), 'NUHybrid.nucoherencycpb: x and y must have the same number of samples')
    assert(size(x, 2) == size(y, 2), 'NUHybrid.nucoherencycpb: x and y must have the same number of trials/channels')

    [t, xy] = mtnusp.merge_duplicates(t, [x, y], options.DuplicateTimes);
    x = xy(:, 1:end / 2);
    y = xy(:, end / 2 + 1:end);

    % * options
    TW = options.TimeHalfbandwidth;
    fvec = options.QuerryFrequencies;
    tapers = options.Tapers;
    num_taper = options.NumberTapers;
    trialave = options.TrialAverage;
    fscorr = options.FiniteSizeCorrection;
    err = options.ErrorType;

    % compute taper sequence (default: DPSS)
    % --------------------------------------
    % * average sampling interval
    [N, Ch] = size(y);
    D = max(t);
    avg_d_t = D / (N - 1); % consistent with uniformly sampled signal
    T = avg_d_t * N;

    if isempty(fvec)
        fvec = (0:N - 1) / T;
    end % if

    f = fvec;

    % * calculate uniform Slepian (DPSS)
    if TW == 0
        TW = T * options.Halfbandwidth;
    end % if

    if isnan(num_taper)
        K = floor(2 * TW - 1);
    else
        K = num_taper;
    end % if

    if isempty(tapers)
        assert(K >= 1, ...
        'NUHybrid.nucoherencycpb: no taper; increase TimeHalfbandwidth or Halfbandwidth')
        tapers = dpss(N, TW, K);
    elseif isrow(tapers) == true
        tapers = tapers.';
    end % if

    assert(size(tapers, 1) == N, ...
    'NUHybrid.nucoherencycpb: Taper must have the same length as the distinct time points in t')

    % compute multitaper coherency of nonuniformly sampled and binned point process data
    % ----------------------------------------------------------------------------------
    % * interpolate the tapers to the sampling instants, as mtnufftpb does
    v = (0:N - 1) * avg_d_t;
    tapers_t = interp1(v, tapers, t(:), 'spline');
    tapers_t = tapers_t ./ vecnorm(tapers_t);

    % * Fourier transform of nonuniformly sampled continous signal
    % (L2Norm because tapers_t have unit L2 norm)
    J1 = this.mtnufft(x, t, QuerryFrequencies = fvec, Tapers = tapers_t, NormMethod = "L2Norm");

    % * FFT of nonuniformly binned point process
    pb = mtnusp.NUPointbinned();
    [J2, ~, ~, Npt] = pb.mtnufftpb(y, t, QuerryFrequencies = fvec, Tapers = tapers);

    zerosp = zeros(1, Ch);
    zerosp(Npt == 0) = true; % set the channles/trials where no points were found to be TRUE

    % * power spectra
    % (reshape, not squeeze, which would turn 1 x 1 x Ch into a column)
    S1 = reshape(mean(conj(J1) .* J1, 2), [], Ch); % frequencies x channels
    S2 = reshape(mean(conj(J2) .* J2, 2), [], Ch);
    S12 = reshape(mean(conj(J1) .* J2, 2), [], Ch);

    if trialave == true
        S1 = mean(S1, 2);
        S2 = mean(S2, 2);
        S12 = mean(S12, 2);
    end

    % * coherency
    C12 = S12 ./ sqrt(S1 .* S2);
    C = abs(C12);
    phi = angle(C12);

    % output
    % ------
    confC = [];
    phistd = [];
    Cerr = [];

    if err(1) == 0
        return
    end % if

    C_err = C;

    if err(1) == 1 && isrow(C)
        C_err = C(:); % coherr needs a column for theoretical errors at a single frequency
    end % if

    if nargout >= 10

        if fscorr == true
            [confC, phistd, Cerr] = coherr(C_err, J1, J2, err, trialave, [], Npt);
        else
            [confC, phistd, Cerr] = coherr(C_err, J1, J2, err, trialave);
        end

    elseif nargout >= 8

        if fscorr == true
            [confC, phistd] = coherr(C_err, J1, J2, err, trialave, [], Npt);
        else
            [confC, phistd] = coherr(C_err, J1, J2, err, trialave);
        end

    end

end % function nucoherencycpb

% [EOF]
