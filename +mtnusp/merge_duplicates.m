function [t, x, tapers] = merge_duplicates(t, x, method, tapers)
    % MTNUSP.MERGE_DUPLICATES merge samples that share a time stamp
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
    %   The inputs are returned unchanged if there are no duplicates. Tapers
    %   that do not have N rows are returned unchanged. "random" draws from
    %   the global random number stream only if there are duplicates.
    %
    % References:
    %
    % See also unique, rng.

    % Copyright 2026 Richard J. Cui. Created: Tue 12/29/2026  9:20:00.000 PM
    % $Revision: 0.1 $  $Date: Tue 12/29/2026  9:20:00.000 PM $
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
    [t_unique, first, group] = unique(t(:), 'stable');
    M = numel(t_unique);

    if M == N
        return
    end % if

    switch method
        case "average"
            x = (sparse(group, 1:N, 1, M, N) * x) ./ accumarray(group, 1);
        case "random"
            % the first member of each group in a random order
            order = randperm(N);
            [~, pick] = unique(group(order), 'first');
            x = x(order(pick), :);
    end % switch

    t = t_unique.';

    if isrow(tapers)
        tapers = tapers.';
    end % if

    if size(tapers, 1) == N
        tapers = tapers(first, :);
    end % if

end % function merge_duplicates

% [EOF]
