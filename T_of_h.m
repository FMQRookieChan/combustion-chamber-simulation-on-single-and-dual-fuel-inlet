function T = T_of_h(H, th)
%T_OF_H  Inverse of h_of_T (temperature from mixture sensible enthalpy).
H = min(max(H, th.Htab(1)), th.Htab(end));
T = interp1(th.Htab, th.Ttab, H, 'linear');
end
