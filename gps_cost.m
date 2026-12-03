function J = gps_cost(theta, sats, P, iono)

theta = theta(:);                      
p = theta(1:3).';                       
b = theta(4);                          

P = P(:);                               

rho = sqrt(sum((sats - p).^2, 2));      

I = iono(sats, p);
I = I(:);

P_model = rho + b + I;                 
r = P - P_model;                     
J = mean(r.^2);                         
end