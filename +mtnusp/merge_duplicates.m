function [t, x, tapers] = merge_duplicates(t, x, method, tapers)
    % MTNUSP.MERGE_DUPLICATES merge samples that share a time stamp and omit missing ones
    %
    % Syntax:
    %   [t, x] = mtnusp.merge_duplicates(t, x)
    %   [t, x] = mtnusp.merge_duplicates(t, x, method)
    %   [t, x, tapers] = mtnusp.merge_duplicates(t, x, method, tapers)
    %
    % Input(s):
    %   t           - [array] time points, 1 x N
    %   x           - [array] samples, N x channels
    %   method      - [string] what to keep for each duplicated time stamp
    %                 "average" - mean of the samples (default)
    %                 "random"  - one sample chosen at random with equal
    %                             probability, the same one for all channels
    %   tapers      - [array] tapers at the time points, N x K (optional)
    %
    % Output(s):
    %   t           - distinct time points, in order of first appearance
    %   x           - samples at t
    %   tapers      - tapers at t
    %
    % Example:
    %   rng(1) % makes the random choice repeatable
    %   [t, x] = mtnusp.merge_duplicates([0, 1, 1, 2], [5; 1; 3; 7], "random")
    %
    % Note:
    %   Samples with NaN in t or in any channel of x are omitted first, with a
    %   warning (MTNUSP:missingSamples). The inputs are returned unchanged if
    %   there are no missing samples or duplicates. Tapers that do not have N
    %   rows are returned unchanged. "random" draws from
    %   the global random number stream only if there are duplicates.
    %
    % References:
    %
    % See also unique, rng.

    % Copyright 2026 Richard J. Cui. Created: Tue 12/29/2026  9:18:33.514 PM
    % $Revision: 0.2 $  $Date: Tue 12/29/2026  9:37:04.797 PM $
    %
    % Mayo Clinic Foundation
    % Rochester, MN 55901, USA
    %
    % Email: Cui.Jie@mayo.edu

    % ======================================================================
    % parse inputs
    % ======================================================================
    arguments
        t (1, :) double
        x (:, :) double
        method (1, 1) string {mustBeMember(method, ["average", "random"])} = "average"
        tapers (:, :) double = double.empty(1, 0)
    end % positional

    % ======================================================================
    % main
    % ======================================================================
    N = numel(t);
    assert(size(x, 1) == N, 'MTNUSP:merge_duplicates:length', ...
    'x and t must have the same length')

    % omit missing samples
    % --------------------
    rows = find(~(isnan(t(:)) | any(isnan(x), 2)));
    n = numel(rows);
    assert(n > 0 || N == 0, 'MTNUSP:merge_duplicates:noSamples', 'All samples contain NaN')

    if n < N
        warning('MTNUSP:missingSamples', 'Omitted %d of %d samples that contain NaN.', N - n, N)
        t = t(rows);
        x = x(rows, :);
    end % if

    % merge duplicates
    % ----------------
    [t_unique, first, group] = unique(t(:), 'stable');
    M = numel(t_unique);

    if M == N
        return
    end % if

    if M < n

        switch method
            case "average"
                x = (sparse(group, 1:n, 1, M, n) * x) ./ accumarray(group, 1);
            case "random"
                % the first member of each group in a random order
                order = randperm(n);
                [~, pick] = unique(group(order), 'first');
                x = x(order(pick), :);
        end % switch

    end % if

    t = t_unique.';

    if isrow(tapers)
        tapers = tapers.';
    end % if

    if size(tapers, 1) == N
        tapers = tapers(rows(first), :);
    end % if

end % function merge_duplicates

% [EOF]
