function [J, f, Mpt, Npt] = mtnufftpb(this, y, t, options)
    % NUPOINTBINNED.MTNUFFTPB calculate NUFFT of binned point process
    %
    % Syntax:
    %
    % Input(s):
    %
    % Output(s):
    % 	J 	        - [array] FFT of nonuniformly sampled data in form f x K x C,
    %		          where 'f' is the frequency index, 'K' is the number of
    % 		          tapers and 'C' is the number of channels/trials.
    %   f 	        - [array] frequencies of interest
    %   Mpt         - [array] mean point rate per sample (i.e. number of points
    %                 per sample) in each channel - 1 x C
    %   Npt 	    - [array] number of points in each channel - 1 x C
    %
    % Example:
    %
    % Note:
    %   DuplicateTimes sets how samples with the same time stamp are merged:
    %   "average" (default) or "random" (choose one of them; use rng to
    %   repeat the choice).
    %
    % References:
    %
    % See also .

    % 2022-2026 Richard J. Cui. Created: Mon 07/11/2022 11:22:09.279 PM
    % $Revision: 0.5 $  $Date: Tue 12/29/2026  9:20:00.000 PM $
    %
    % Rocky Creek Dr. NE
    % Rochester, MN 55906, USA
    %
    % Email: richard.cui@utoronto.ca

    % ======================================================================
    % parse inputs
    % ======================================================================
    arguments
        this (1, 1) mtnusp.NUPointbinned
        y (:, :) double % binned point process - samples x channels/trials
        t (1, :) double % time vector of sampling instants
    end % positional

    arguments
        options.TimeHalfbandwidth (1, 1) double = 0 % TW = time x halfbandwidth
        options.QuerryFrequencies (1, :) double = double.empty(1, 0) % frequencies of evaluation
        options.Tapers (:, :) double = double.empty(1, 0) % tapers on the uniform grid (default: DPSS)
        options.NumberTapers (1, 1) double = nan % number of tapers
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

    % normalize t (y and t may be in any order, as long as they match)
    t = t - min(t);

    assert(size(y, 1) == numel(t), 'NUPointbinned.mtnufftpb: y and t must have the same length')
    [t, y] = mtnusp.merge_duplicates(t, y, options.DuplicateTimes);

    % * options
    TW = options.TimeHalfbandwidth;
    fvec = options.QuerryFrequencies;
    tapers = options.Tapers;
    num_taper = options.NumberTapers;

    % point process
    % -------------
    [N, C] = size(y); % size of binned data
    Npt = sum(y, 1); % size of data - 1 x C
    Mpt = Npt / N; % mean rate for each channel - 1 x C

    % compute taper sequence (default: DPSS)
    % --------------------------------------
    % * average sampling interval
    D = max(t);
    avg_d_t = D / (N - 1); % consistent with uniformly sampled signal
    T = avg_d_t * N;

    % * frequency points of interest
    if isempty(fvec)
        fvec = (0:N - 1) / T;
    end % if

    f = fvec;
    num_fvec = length(fvec);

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
        'NUPointbinned.mtnufftpb: no taper; increase TimeHalfbandwidth or Halfbandwidth')
        tapers = dpss(N, TW, K);
    else

        if isrow(tapers) == true
            tapers = tapers.';
        end % if

        K = size(tapers, 2);
    end % if

    assert(size(tapers, 1) == N, ...
    'NUPointbinned.mtnufftpb: Taper must have the same length as the distinct time points in t')

    % * interpolate Slepian (DPSS) to time instants of sampling
    v = (0:N - 1) * avg_d_t; % time vector of sampling instants of DPSS

    dps_x = zeros(N, K);

    for k = 1:K
        dps_k = interp1(v, tapers(:, k), t, 'spline');
        dps_x(:, k) = dps_k / norm(dps_k, 2); % normalize DPSS
    end % for

    dps_x = dps_x(:, :, ones(1, C)); % add channel/trial indices

    % * FFT of the tapers at the sampling instants
    H = nufft(dps_x, t, fvec); % - f x K x C

    % nonuniform Fourier transform of binned point process
    % ----------------------------------------------------
    y = y(:, :, ones(1, K)); % add taper indices to the data
    y = permute(y, [1 3 2]); % permute the data to be of the same dimensions as dps_x - sample x K x C
    y_proj = y .* dps_x; % multiply data by the tapers
    % * nonuniform FFT of the projected data
    J = nufft(y_proj, t, fvec);
    % * crucial to subtract the mean rate
    M = Mpt(:); % column vector
    meanpt = M(:, ones(1, K), ones(1, num_fvec)); % add taper and frequency indices
    meanpt = permute(meanpt, [3 2 1]); % permute to get the same dimensions as H - f x K x C
    J = J - H .* meanpt; % subtract the dc

end % function mtnufftpb

% [EOF]
