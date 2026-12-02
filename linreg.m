function [theta, r2] = linreg(x, y)
% Written by Table 25
%
% linreg, linear regression to find a best fit line for a dataset
% returns theta as a 1x2 vector with (a0, a1) and r^2 value (r2) for the dataset
% accepts input arguments as vectors x and y, the x and y values of the dataset


% cost function, choose theta starting value
n = length(x);

a1 = (n*sum(x.*y) - sum(x)*sum(y)) / (n*sum(x.^2) - sum(x)^2);

a0 = (sum(y) - a1*sum(x))/n;

theta = [a0, a1];

%find r^2 value
yp = a0 + a1 * x;

Sr = sum((yp - y).^2);

ymean = sum(y)/n;

Sp = sum((y - ymean).^2);

r2 = (Sp-Sr)/Sp;

