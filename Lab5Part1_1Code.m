load("lab5_nist_vtec.mat");

plot(t_hr, vtec, '-k')
hold on

x1 = 14; x2 = 18;
yl = ylim;                   % current y-limits
plot([x1 x1], yl, '--r', 'LineWidth', 1.5)
plot([x2 x2], yl, '--r', 'LineWidth', 1.5)

h = patch([x1 x2 x2 x1], [yl(1) yl(1) yl(2) yl(2)], ...
          [1 0.9 0.9], 'EdgeColor', 'none', 'FaceAlpha', 0.3);
uistack(h, 'bottom')        

xlabel('Hours since midnight (UTC)')
ylabel('Vertical TEC')
grid on
hold off