function tests = test_m2nufft
    % TEST_M2NUFFT regression tests of the M2NuFFT package
    %
    % Syntax:
    %   results = runtests('tests')
    %   results = runtests('tests', 'ProcedureName', 'testResampleKeepsLine')
    %
    % Note:
    %   Needs the Signal Processing, Statistics and Parallel Computing
    %   toolboxes. No parallel pool is opened.

    % Copyright 2026 Richard J. Cui. Created: Tue 12/29/2026  8:15:00.000 PM
    % $Revision: 0.1 $  $Date: Tue 12/29/2026  8:15:00.000 PM $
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
    end % for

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
    hybrid = mtnusp.NUHybrid(y - mean(y), 0:63);

    [C, phi] = hybrid.nucoherencycpb(y, TimeHalfbandwidth = 4);

    verifyEqual(testCase, C, ones(64, 1), AbsTol = 1e-6)
    verifyEqual(testCase, phi, zeros(64, 1), AbsTol = 1e-6)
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
