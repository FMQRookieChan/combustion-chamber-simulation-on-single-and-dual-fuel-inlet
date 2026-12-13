function th = thermo()
%THERMO  Fuel, species and mixture-enthalpy data used by the combustor CFD
%        and by the engine cycle (so both use the same energy balance).
%
%   Fuel: Jet-A surrogate C12H23 (LHV 43.2 MJ/kg, stoichiometric AFR 14.67).
%   Global chemistry (Westbrook & Dryer 1981, two-step):
%       R1:  C12H23 + 11.75 O2 -> 12 CO + 11.5 H2O
%       R2:  CO + 0.5 O2 <-> CO2
%   Mixture sensible enthalpy uses an effective cp(T) whose last term mimics
%   dissociation; coefficients were fitted to equilibrium adiabatic flame
%   temperatures of kerosene/air (phi 0.4-1.0, T3 450-850 K) to within ~40 K.

th.Ru   = 8.314462;          % J/mol/K
th.LHV  = 43.2e6;            % J/kg fuel
th.hCO  = 10.10e6;           % heat of combustion of CO, J/kg CO
th.AFRst = 14.67;            % stoichiometric air/fuel mass ratio
th.YO2a = 0.2314;            % O2 mass fraction in dry air
th.YN2a = 0.7686;

% molar masses, kg/mol
th.W.F   = 0.16731;          % C12H23
th.W.O2  = 0.031999;
th.W.N2  = 0.028013;
th.W.CO  = 0.028010;
th.W.CO2 = 0.044010;
th.W.H2O = 0.018015;
th.W.NO  = 0.030006;
th.W.NO2 = 0.046006;

% mass stoichiometry per kg fuel / per kg CO
th.s1  = 11.75*th.W.O2/th.W.F;   % kg O2 consumed by R1 per kg fuel  (2.247)
th.c1  = 12   *th.W.CO/th.W.F;   % kg CO produced by R1 per kg fuel  (2.009)
th.w1  = 11.5 *th.W.H2O/th.W.F;  % kg H2O produced by R1 per kg fuel (1.238)
th.sCO = 0.5  *th.W.O2/th.W.CO;  % kg O2 per kg CO oxidised         (0.571)
th.gCO2 = th.W.CO2/th.W.CO;      % kg CO2 per kg CO oxidised        (1.571)

% effective mixture cp(T) and sensible-enthalpy table
a = 1050; b = 0.26; c = 1.0e-3; Td = 2200;
th.Ttab = (250:1:3600)';
cp = a + b*th.Ttab + c*max(th.Ttab - Td, 0).^2;
th.Htab = cumtrapz(th.Ttab, cp);

% Westbrook-Dryer rate constants (cgs mol/cm3/s form; converted in solver)
th.kin.A1  = 5.7e11;  th.kin.Ta1 = 30000/1.987;  th.kin.a1 = 0.25; th.kin.b1 = 1.5;
th.kin.A2f = 10^14.6; th.kin.Ta2 = 40000/1.987;
% R2 reverse rate from equilibrium (WD's original reverse constant gives far
% too much CO below ~2000 K). CO + 1/2 O2 <-> CO2, JANAF fit:
%   dG0 = -282400 + 86.8*T  [J/mol],  Kp = exp(-dG0/(Ru*T))  [atm^-1/2]
th.kin.dH2 = -282400; th.kin.dS2 = -86.8;
% Zeldovich thermal NO, rate-limiting step N2 + O -> NO + N (Turns 2000)
th.kin.kZ   = 1.8e8;   th.kin.TaZ = 38370;       % m3/mol/s
% equilibrium O-atom: [O] = KO * T^-0.5 * [O2]^0.5 * exp(-TaO/T), mol/m3
th.kin.KO   = 3.97e5;  th.kin.TaO = 31090;
end
