function plot_speed_analysis(s_table, options)
    % PLOT.PLOT_SPEED_ANALYSIS plot the speed analysis of the NUSP object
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
    %
    % References:
    %
    % See also .

    % 2024-2026 Richard J. Cui. Created: Mon 07/08/2024 11:43:03.811 PM
    % $Revision: 0.2 $  $Date: Tue 12/29/2026  8:15:00.000 PM $
    %
    % Mayo Clinic Foundation
    % Rochester, MN 55901, USA
    %
    % Email: Cui.Jie@mayo.edu

    % ======================================================================
    % parse inputs
    % ======================================================================
    arguments
        s_table (:, :) table
    end % positional

    arguments
        options.TimePointsMethod (1, :) string ...
            {mustBeMember(options.TimePointsMethod, ...
             ["Uniform", "Jittering", "MissingPoints", "ArithmeticSampling"])} ...
            = ["Uniform", "Jittering", "MissingPoints", "ArithmeticSampling"] % method to generate time points
        options.YLim (1, 2) double {mustBeReal, mustBeFinite} = [1, 2000] % y axis limit (dB)
    end % optional

    tp_method = options.TimePointsMethod;
    y_lim = options.YLim;

    % ======================================================================
    % main
    % ======================================================================
    % plot speed analysis
    % -------------------
    d_str = ["MTNUFFT_mean", "MTLS_mean", "BGFixed_mean", "BGAdaptive_mean"];
    e_str = ["MTNUFFT_std", "MTLS_std", "BGFixed_std", "BGAdaptive_std"];

    % * build array
    rows = s_table(ismember(s_table.TimePointMethod, tp_method), :);
    data = table2array(rows(:, d_str));
    err = table2array(rows(:, e_str));
    num_tp = size(data, 1);

    % * create grouped bar plot (rows: sampling schemes, columns: estimators)
    figure
    bh = bar(gca, 1:num_tp, data);
    hold on

    % * add error bars
    for k = 1:numel(bh)
        errorbar(bh(k).XEndPoints, data(:, k), err(:, k), 'k', 'linestyle', 'none');
    end

    hold off

    % * add other info
    tp_label = replace(string(rows.TimePointMethod), ...
        ["MissingPoints", "ArithmeticSampling"], ["Missing", "Arithmetic"]);
    set(gca, 'XTick', 1:num_tp, 'XTickLabel', tp_label)
    set(gca, 'YScale', 'log')
    ylim(y_lim)
    legend(bh([2:4, 1]), ["MTLS", "BGFixed", "BGAdaptive", "MTNUFFT"])
    xlabel('Sampling scheme')
    ylabel('Number of spectra (/s)')
    title('Speed of spectral estimation')

end % function plot_speed_analysis

% [EOF]
