x = linspace(0,10);
x = x(:);

y = x;

[theta, r2] = linreg(x, y);

yPredicted = theta(1) + theta(2) * x;

plot(x, y);

%hold on;
plot(x, yPredicted);
%hold off;