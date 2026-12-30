function num_workers = num_parallel_workers(do_par)
    % NUM_PARALLEL_WORKERS number of workers for the analysis parfor loops
    %
    % Syntax:
    %   num_workers = num_parallel_workers(do_par)
    %
    % Input(s):
    %   do_par      - [logical] use parallel computing
    %
    % Output(s):
    %   num_workers - [double] number of workers; 0 means run serially
    %
    % Example:
    %
    % Note:
    %   dpss calls a MEX function, which thread-based workers cannot run. A
    %   process-based pool is opened if no pool exists.
    %
    % References:
    %
    % See also parfor, parpool.

    % Copyright 2026 Richard J. Cui. Created: Tue 12/29/2026  8:15:00.000 PM
    % $Revision: 0.1 $  $Date: Tue 12/29/2026  8:15:00.000 PM $
    %
    % Mayo Clinic Foundation
    % Rochester, MN 55901, USA
    %
    % Email: Cui.Jie@mayo.edu

    % ======================================================================
    % parse inputs
    % ======================================================================
    arguments
        do_par (1, 1) logical
    end % positional

    % ======================================================================
    % main
    % ======================================================================
    num_workers = 0;

    if ~do_par
        return
    end % if

    pool = gcp('nocreate');

    if isempty(pool)
        pool = parpool(parcluster('local'));
    end % if

    if isa(pool, 'parallel.ThreadPool')
        warning('MTNUSP:threadPool', ...
        'dpss cannot run on a thread pool. Running serially; use delete(gcp) to enable parallel computing.')
    else
        num_workers = pool.NumWorkers;
    end % if

end % function num_parallel_workers

% [EOF]
