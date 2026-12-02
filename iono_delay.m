function I = iono_delay(el_deg, vtec)

f1 = 1575.42e6;

K = (40.3e16)/(f1^2);

F = 1/sqrt(1-(6371cos(el_deg)/6721)^2)

I = K*F*vtec;