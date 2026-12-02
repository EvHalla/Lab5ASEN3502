% Test pts a: on the line 
x_a= 0:4; 
y_a= 2*x_a+1;

[theta,r2]= linreg(x_a,y_a);

yPredicted1 = theta(1) + theta(2) * x_a;

% Test pts on b: not on the line
x_b=[0,1,2,3];
y_b=[1,0,3,2];

[theta2,r2_2]= linreg(x_b,y_b); 

yPredicted2 = theta2(1) + theta2(2) * x_b;