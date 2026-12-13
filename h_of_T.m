function H = h_of_T(T, th)
%H_OF_T  Mixture sensible enthalpy [J/kg] from the thermo table.
T = min(max(T, th.Ttab(1)), th.Ttab(end));
H = interp1(th.Ttab, th.Htab, T, 'linear');
end
