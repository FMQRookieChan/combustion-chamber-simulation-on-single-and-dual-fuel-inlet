function [T, p] = isa_atm(h)
%ISA_ATM  ISA temperature [K] and pressure [Pa] up to 20 km.
if h <= 11000
    T = 288.15 - 0.0065*h;
    p = 101325*(T/288.15)^5.25588;
else
    T = 216.65;
    p = 22632.06*exp(-9.80665*(h-11000)/(287.05*T));
end
end
