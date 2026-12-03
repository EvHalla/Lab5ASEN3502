function I = iono_delay(el_deg, vtec)

f1 = 1575.42e6;              % L1 frequency, Hz
RE = 6371e3;                 % Earth radius, m
h  = 350e3;                  % ionospheric height, m

K = 40.3e16 / f1^2;          

F = 1 ./ sqrt(1 - (RE .* cosd(el_deg) ./ (RE + h)).^2);   

I = K .* F .* vtec;      
end
