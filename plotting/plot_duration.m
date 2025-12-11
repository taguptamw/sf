function plot_duration(params)
    iota_f = params.iota_f;
    delta = params.delta;
    
    pivec = linspace(1/20,1,1000);
    dur = (1-pivec)./(1 + iota_f - (1-delta).*(1-pivec));

    co = colororder;

    figure; hold on;
    plot(1./pivec, dur, 'LineWidth', 2, 'Color', co(1,:));

    % Add FRM point
    x = 2/pivec(1);
    frmdur = 1/(iota_f + delta);

    plot(x, frmdur, 'o', 'LineWidth', 2, 'Color', co(1,:));
    set(gca,'YGrid','on');

    force_add_xtick(gca, x, '\infty');

    xlabel('Fixation Length (Years)');
    title('Contractual Duration');
end