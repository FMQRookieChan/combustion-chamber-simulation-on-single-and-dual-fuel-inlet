function L = lto_summary(P, eng)
%LTO_SUMMARY  ICAO LTO totals: fuel per LTO [kg] and emissions mass /
%             rated thrust (Dp/Foo, g/kN) from the four LTO mode results.
t = [P.tmin]*60;  Wf = [P.Wf];  Foo = eng.F_TO/1e3;
L.fuel_LTO  = sum(Wf.*t);
L.DpFoo_NOx = sum([P.EI_NOx].*Wf.*t)/Foo;
L.DpFoo_CO  = sum([P.EI_CO ].*Wf.*t)/Foo;
L.DpFoo_HC  = sum([P.EI_HC ].*Wf.*t)/Foo;
L.NOx_g = L.DpFoo_NOx*Foo;  L.CO_g = L.DpFoo_CO*Foo;  L.HC_g = L.DpFoo_HC*Foo;
L.CO2_kg = 3.16*sum(Wf.*t.*[P.eta_c]);
end
