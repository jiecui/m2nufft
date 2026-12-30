function tests = test_m2nufft
    % TEST_M2NUFFT regression tests of the M2NuFFT package
    %
    % Syntax:
    %   results = runtests('tests')
    %   results = runtests('tests', 'ProcedureName', 'testResampleKeepsLine')
    %
    % Note:
    %   Needs the Signal Processing, Statistics and Parallel Computing
    %   toolboxes. No parallel pool is opened. The jitter model test also needs
    %   Chronux and is skipped without it.

    % Copyright 2026 Richard J. Cui. Created: Tue 12/29/2026  8:15:00.000 PM
    % $Revision: 0.3 $  $Date: Tue 12/29/2026  9:20:00.000 PM $
    %
    % Mayo Clinic Foundation
    % Rochester, MN 55901, USA
    %
    % Email: Cui.Jie@mayo.edu

    tests = functiontests(localfunctions);
end % function

% ==========================================================================
% fixtures
% ==========================================================================
function setupOnce(testCase)
    repo = fileparts(fileparts(mfilename('fullpath')));
    testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
        {repo, fullfile(repo, 'functions')}));
    testCase.TestData.visible = get(groot, 'DefaultFigureVisible');
    set(groot, 'DefaultFigureVisible', 'off');
end % function

function teardownOnce(testCase)
    set(groot, 'DefaultFigureVisible', testCase.TestData.visible);
end % function

% ==========================================================================
% F-test
% ==========================================================================
function testFtestAmplitudeForNonUnitInterval(testCase)
    N = 64;
    t = (0:N - 1) * 0.1;
    f0 = 8 / (N * 0.1);
    nus = mtnusp.NUContinuous(3 * cos(2 * pi * f0 * t), t);

    [~, A] = nus.nuftest(TimeHalfbandwidth = 4, QuerryFrequencies = [f0, 2 * f0], ...
        NormMethod = "L2Norm", MaxFrequency = 5);

    verifyEqual(testCase, abs(A(1)), 1.5, RelTol = 0.01)
end % function

function testFtestUsesInterpolatedTapers(testCase)
    [x, t] = jittered_signal(64);
    nus = mtnusp.NUContinuous(x, t);
    args = {'QuerryFrequencies', linspace(.05, .45, 9), 'TimeHalfbandwidth', 4};
    [~, ~, D] = nus.mtnufft(args{:}, 'NormMethod', 'BGNorm');

    verifyEqual(testCase, nus.nuftest(args{:}), nus.nuftest(args{:}, 'Tapers', D), ...
        RelTol = 1e-10)
end % function

% ==========================================================================
% spectrum
% ==========================================================================
function testSpectrumUsesGivenSignalAndTimes(testCase)
    [x, t] = jittered_signal(64);
    x2 = flipud(x) * 10;
    t2 = 2 * t;

    S = mtnusp.NUContinuous(x, t).mtnuspectrum(x2, t2, TimeHalfbandwidth = 4);
    expected = mtnusp.NUContinuous(x2, t2).mtnuspectrum(TimeHalfbandwidth = 4);

    verifyEqual(testCase, S, expected)
end % function

function testDefaultTimeHalfbandwidth(testCase)
    x = jittered_signal(64);
    nus = mtnusp.NUContinuous(x, 0:63);

    verifyEqual(testCase, nus.mtnuspectrum(), ...
        nus.mtnuspectrum(TimeHalfbandwidth = 64 * 0.05))
end % function

function testBGNormOfLongSignalMatchesGpssMatrix(testCase)
    N = 2100; % above the size where the N x N matrix is avoided
    [x, t] = jittered_signal(N);
    t = t / 10;
    fq = [.5, 1, 4];
    args = {'QuerryFrequencies', fq, 'TimeHalfbandwidth', 4};
    nus = mtnusp.NUContinuous(x, t);

    % 2 * fw / (w' * R * w) normalization, computed with the matrix
    [~, ~, w] = nus.mtnufft(args{:});
    R = mtnusp.BronezGPSS.gpssmat(0, 3, t);
    J = nufft(x .* w ./ sqrt(sum(w .* (R * w), 1)), t, fq);

    verifyEqual(testCase, nus.mtnuspectrum(args{:}, 'NormMethod', "BGNorm", 'MaxFrequency', 3), ...
        mean(abs(J) .^ 2, 2), RelTol = 1e-8)
end % function

function testDefaultMaxFrequencyFollowsSamplingRate(testCase)
    x = jittered_signal(64);
    nus = mtnusp.NUContinuous(x, (0:63) / 10);
    args = {'QuerryFrequencies', [1, 2, 3], 'TimeHalfbandwidth', 4};

    verifyEqual(testCase, nus.nuftest(args{:}), nus.nuftest(args{:}, 'MaxFrequency', 5), RelTol = 1e-10)
end % function

function testMergeDuplicates(testCase)
    t = [3, 1, 1, 2, 1]; % unsorted, three samples at t = 1
    x = [30, -30; 10, -10; 11, -11; 20, -20; 15, -15];

    [tm, xm] = mtnusp.merge_duplicates(t, x);
    verifyEqual(testCase, tm, [3, 1, 2])
    verifyEqual(testCase, xm, [30, -30; 12, -12; 20, -20], AbsTol = 1e-12)

    s_old = rng(1);
    testCase.addTeardown(@() rng(s_old))
    picks = zeros(3000, 1);

    for k = 1:numel(picks)
        [~, xm] = mtnusp.merge_duplicates(t, x, "random");
        assertEqual(testCase, xm(:, 1), -xm(:, 2)) % same sample for all channels
        assertEqual(testCase, xm([1, 3], 1), [30; 20])
        picks(k) = xm(2, 1);
    end % for

    % each of the three samples is chosen about 1000 times
    counts = [nnz(picks == 10), nnz(picks == 11), nnz(picks == 15)];
    verifyEqual(testCase, sum(counts), numel(picks))
    verifyEqual(testCase, counts, [1000, 1000, 1000], AbsTol = 130) % 5 sigma
end % function

function testAllMethodsMergeDuplicates(testCase)
    [x, t] = jittered_signal(64);
    t([10, 11]) = t(9); % three samples at one time stamp
    y = double(x > 0);
    s_old = rng;
    testCase.addTeardown(@() rng(s_old))
    fq = linspace(.05, .45, 9);
    q = {'QuerryFrequencies', fq, 'TimeHalfbandwidth', 4};
    ls = {'InputFrequencies', fq, 'TimeHalfbandwidth', 4};
    bz = {'AnalysisBand', [.2, .05], 'LambdaFactor', 4};
    pb = mtnusp.NUPointbinned();
    estimators = { ...
        @(x, y, t, varargin) mtnusp.NUContinuous(x, t).mtnuspectrum(q{:}, varargin{:}), ...
        @(x, y, t, varargin) mtnusp.NUContinuous(x, t).mtnufft(q{:}, varargin{:}), ...
        @(x, y, t, varargin) mtnusp.NUContinuous(x, t).nuftest(q{:}, varargin{:}), ...
        @(x, y, t, varargin) mtnusp.NUContinuous(x, t).pmtlomb(ls{:}, varargin{:}), ...
        @(x, y, t, varargin) mtnusp.NUContinuous(x, t).mtlsspectrum(ls{:}, varargin{:}), ...
        @(x, y, t, varargin) mtnusp.BronezGPSS(t, x, bz{:}, varargin{:}).spectrumgpss(), ...
        @(x, y, t, varargin) pb.mtnufftpb(y, t, q{:}, varargin{:}), ...
        @(x, y, t, varargin) mtnusp.NUHybrid(x, t).nucoherencycpb(y, q{:}, varargin{:})};

    for method = ["average", "random"]
        rng(2)
        [tm, xy] = mtnusp.merge_duplicates(t, [x, y], method);

        for k = 1:numel(estimators)
            expected = estimators{k}(xy(:, 1), xy(:, 2), tm);
            rng(2)
            actual = estimators{k}(x, y, t, 'DuplicateTimes', method);
            verifyTrue(testCase, all(isfinite(actual), 'all'))
            verifyEqual(testCase, actual, expected, func2str(estimators{k}))
        end % for

    end % for

    rng(2)
    verifyEqual(testCase, estimators{1}(x, y, t), ...
        estimators{1}(x, y, t, 'DuplicateTimes', "average")) % default
end % function

function testGivenTapersWithDuplicateTimes(testCase)
    [x, t] = jittered_signal(64);
    t(10) = t(9);
    nus = mtnusp.NUContinuous(x, t);
    q = {'QuerryFrequencies', linspace(.05, .45, 9)};
    tapers = [ones(64, 1), t(:)]; % one row per original sample
    merged = tapers([1:9, 11:64], :);

    verifyEqual(testCase, nus.nuftest(q{:}, 'Tapers', tapers), nus.nuftest(q{:}, 'Tapers', merged))
    verifyEqual(testCase, nus.mtnuspectrum(q{:}, 'Tapers', tapers), nus.mtnuspectrum(q{:}, 'Tapers', merged))
end % function

function testSampleOrderDoesNotMatter(testCase)
    [x, t] = jittered_signal(64);
    p = randperm(RandStream('mt19937ar', 'Seed', 3), 64);
    sorted = mtnusp.NUContinuous(x, t);
    shuffled = mtnusp.NUContinuous(x(p), t(p));
    fq = linspace(.05, .45, 9);

    for norm_method = ["L2Norm", "BGNorm"]
        args = {'QuerryFrequencies', fq, 'TimeHalfbandwidth', 4, 'NormMethod', norm_method};
        verifyEqual(testCase, shuffled.mtnuspectrum(args{:}), sorted.mtnuspectrum(args{:}), RelTol = 1e-8)
        verifyEqual(testCase, shuffled.nuftest(args{:}), sorted.nuftest(args{:}), RelTol = 1e-8)
    end % for

    args = {'InputFrequencies', fq, 'TimeHalfbandwidth', 4};
    verifyEqual(testCase, shuffled.pmtlomb(args{:}), sorted.pmtlomb(args{:}), RelTol = 1e-8)

    y = double(x > 0);
    C = mtnusp.NUHybrid(x, t).nucoherencycpb(y, TimeHalfbandwidth = 4);
    C_shuffled = mtnusp.NUHybrid(x(p), t(p)).nucoherencycpb(y(p), TimeHalfbandwidth = 4);
    verifyEqual(testCase, C_shuffled, C, AbsTol = 1e-8)
end % function

% ==========================================================================
% Lomb-Scargle
% ==========================================================================
function testLombScargle(testCase)
    [x, t] = jittered_signal(64);
    nus = mtnusp.NUContinuous(x, t);
    fq = linspace(.05, .45, 20);
    args = {'TimeHalfbandwidth', 4, 'InputFrequencies', fq};

    p = nus.pmtlomb(x, t, args{:});
    verifyEqual(testCase, nus.pmtlomb(x, t + 100, args{:}), p, RelTol = 1e-8)

    p2 = nus.pmtlomb([x, 2 * x], t, args{:});
    verifyEqual(testCase, p2(:, :, 2), 4 * p, RelTol = 1e-10)
    verifySize(testCase, nus.mtlsspectrum([x, 2 * x], t, args{:}), [20, 2])

    p1 = nus.pmtlomb(TimeHalfbandwidth = 4, InputFrequencies = fq(5));
    verifyEqual(testCase, p1, p(5, :), RelTol = 1e-10)

    [~, f] = nus.pmtlomb(TimeHalfbandwidth = 4);
    avg_nyquist = (numel(t) - 1) / (2 * (t(end) - t(1)));
    verifyEqual(testCase, f(end), avg_nyquist, RelTol = 0.05)
end % function

% ==========================================================================
% sampling times and reproducibility
% ==========================================================================
function testSeededSamplingRepeats(testCase)
    bg = mtnusp.BronezGPSS();

    for method = ["RJS", "RPS", "TB2_RV", "TB3_RV"]
        args = {20, method, 'Seed', 7, 'TimeStart', 1, 'TimeEnd', 20};
        t1 = bg.get_time_points(args{:});
        randn(5); % advance the global stream
        verifyEqual(testCase, bg.get_time_points(args{:}), t1, method)
    end % for

end % function

function testErrorAnalysisIndependentOfOrder(testCase)
    args = {'NumTrials', 2, 'NumFreqPoints', 3, 'DoParallel', false};

    alone = mtnu_error_analysis(42, args{:}, 'TimePointsMethod', "Jittering");
    after = mtnu_error_analysis(42, args{:}, 'TimePointsMethod', ["Uniform", "Jittering"]);

    verifyEqual(testCase, after.Jittering, alone.Jittering)
end % function

function testErrorAnalysisOptions(testCase)
    args = {'NumTrials', 20, 'NumFreqPoints', 5, 'DoParallel', false, 'TimePointsMethod', "Uniform"};

    e = mtnu_error_analysis(42, args{:}, 'Duration', 45); % 2 * TW is not an integer
    verifyTrue(testCase, all(isfinite(e.Uniform.MTNUFFT_mean)))

    e = mtnu_error_analysis(42, args{:}, 'MinFrequency', 0.1);
    verifyEqual(testCase, e.Uniform.Frequency([1, end]), [.15; .45], AbsTol = 1e-12)
    verifyLessThan(testCase, e.Uniform.MTNUFFT_mean, 20) % dB^2
    verifyLessThan(testCase, e.Uniform.BGFixed_mean, 20)
end % function

function testBandNoiseCovariance(testCase)
    [~, t] = jittered_signal(30);
    L = band_noise_factor(t, 0.1, 0.4);
    lag = t' - t;
    R = 2 * integral(@(f) cos(2 * pi * f * lag), 0.1, 0.4, ArrayValued = true);

    verifyEqual(testCase, L * L', R, AbsTol = 1e-8)
end % function

% ==========================================================================
% Bronez GPSS
% ==========================================================================
function testLeakageAndAdaptiveSelection(testCase)
    x = jittered_signal(30);

    for method = ["leakage", "adaptive"]
        bg = mtnusp.BronezGPSS(1:30, x, SelectionMethod = method, ...
            AnalysisBand = [.2, .05], LambdaFactor = -10);
        pxx = bg.spectrumgpss();
        verifyTrue(testCase, isfinite(pxx) && pxx > 0, method)

        bg = mtnusp.BronezGPSS(1:30, x, SelectionMethod = method);
        verifyError(testCase, @() bg.spectrumgpss(), 'MTNUSP:BronezGPSS:LambdaFactor')
    end % for

    bg = mtnusp.BronezGPSS(1:30, x);
    bg.TimePoints(30) = 29; % bypasses the merging in the constructor
    verifyError(testCase, @() bg.spectrumgpss(), 'MTNUSP:BronezGPSS:duplicateTimes')
end % function

function testTimePointsAreRequired(testCase)
    verifyError(testCase, @() mtnusp.BronezGPSS.gpssmat(0, .5), 'MATLAB:minrhs')
    pb = mtnusp.NUPointbinned();
    verifyError(testCase, @() pb.mtnufftpb(ones(8, 1)), 'MATLAB:minrhs')
end % function

% ==========================================================================
% hybrid coherency
% ==========================================================================
function testCoherencyOfPointProcessWithItself(testCase)
    stream = RandStream('mt19937ar', 'Seed', 1);
    y = double(rand(stream, 64, 1) > 0.5);
    [~, t] = jittered_signal(64);
    hybrid = mtnusp.NUHybrid(y - mean(y), t);

    % ErrorType defaults to "no error bars", so confC must be empty
    [C, phi, ~, ~, ~, ~, ~, confC] = hybrid.nucoherencycpb(y, TimeHalfbandwidth = 4);

    verifyEqual(testCase, C, ones(64, 1), AbsTol = 1e-6)
    verifyEqual(testCase, phi, zeros(64, 1), AbsTol = 1e-6)
    verifyEmpty(testCase, confC)
end % function

function testConstantPointProcessHasNoPower(testCase)
    [~, t] = jittered_signal(64);

    J = mtnusp.NUPointbinned().mtnufftpb(ones(64, 1), t, TimeHalfbandwidth = 4);

    verifyEqual(testCase, abs(J), zeros(size(J)), AbsTol = 1e-10)
end % function

% ==========================================================================
% jitter model
% ==========================================================================
function testJitterModelIsGaussianCharacteristicFunction(testCase)
    assumeNotEmpty(testCase, which('dpsschk'), 'Chronux is not on the path')
    sigma = 0.02;
    f = [1, 5, 10];

    [~, ~, phi2] = mtnusp.NUPoint.jitter_spectrum_model(100, 1, sigma, 20, Frequency = f);

    verifyEqual(testCase, phi2, exp(- (2 * pi * sigma * f) .^ 2), RelTol = 1e-12)
end % function

% ==========================================================================
% helper functions
% ==========================================================================
function testResampleKeepsLine(testCase)
    stream = RandStream('mt19937ar', 'Seed', 1);
    tx = 150 + sort(10 * rand(stream, 1, 300));

    [y, ty] = rs_nonuniform_sig(2 * tx(:) + 5, tx, 8);

    verifyEqual(testCase, y(:), 2 * ty(:) + 5, AbsTol = 1e-9)
end % function

function testSpeedPlotLabelsFollowTable(testCase)
    s = table(["Uniform"; "MissingPoints"; "ArithmeticSampling"; "Jittering"], ...
        'VariableNames', "TimePointMethod");

    for name = ["MTNUFFT", "MTLS", "BGFixed", "BGAdaptive"]
        s.(name + "_mean") = (1:4)' * 10;
        s.(name + "_std") = ones(4, 1);
    end % for

    testCase.addTeardown(@() close('all'))
    plot_speed_analysis(s)
    verifyEqual(testCase, string(get(gca, 'XTickLabel')), ...
        ["Uniform"; "Missing"; "Arithmetic"; "Jittering"])

    plot_speed_analysis(s, TimePointsMethod = "Jittering")
    verifyEqual(testCase, string(get(gca, 'XTickLabel')), "Jittering")
    verifyNumElements(testCase, findobj(gca, 'Type', 'bar'), 4)
end % function

% ==========================================================================
% test data
% ==========================================================================
function [x, t] = jittered_signal(N)
    stream = RandStream('mt19937ar', 'Seed', 5);
    t = (0:N - 1) + 0.2 * randn(stream, 1, N);
    t = sort(t) - min(t);
    x = randn(stream, N, 1);
end % function

% [EOF]
