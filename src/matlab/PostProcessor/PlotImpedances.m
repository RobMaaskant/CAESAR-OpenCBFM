function PlotImpedances(Const, Zant)

    figure;
    plot(Const.Freq ./ 1e9, real(shiftdim(Zant(1, 1, :), 1)), '-b', 'LineWidth', 2);
    hold on;
    plot(Const.Freq ./ 1e9, imag(shiftdim(Zant(1, 1, :), 1)), '-r', 'LineWidth', 2);
    legend('Real part of Z11', 'Imaginary part of Z11');
    xlabel('Frequency    [GHz]', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Input Impedance    [\Omega]', 'FontSize', 12, 'FontWeight', 'bold');
    grid on;
    set(gca, 'FontSize', 12);
    set(gca, 'FontWeight', 'bold');
    if size(Zant, 1) > 1
        figure;
        plot(Const.Freq ./ 1e9, real(shiftdim(Zant(1, 2, :), 1)), '-b', 'LineWidth', 2);
        hold on;
        plot(Const.Freq ./ 1e9, imag(shiftdim(Zant(1, 2, :), 1)), '-r', 'LineWidth', 2);
        legend('Real part of  Z12', 'Imaginary part of Z12');
        xlabel('Frequency    [GHz]', 'FontSize', 12, 'FontWeight', 'bold');
        ylabel('Mutual Impedance    [\Omega]', 'FontSize', 12, 'FontWeight', 'bold');
        grid on;
        set(gca, 'FontSize', 12);
        set(gca, 'FontWeight', 'bold');
    end

    return
