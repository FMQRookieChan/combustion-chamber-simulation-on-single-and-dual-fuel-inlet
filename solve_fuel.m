function pf = solve_fuel(st, Ftarget, comb, eng)
%SOLVE_FUEL  Fuel flow that gives the required net thrust.
f  = @(Wf) cycle_thrust(st, Wf, comb, eng).F - Ftarget;
lo = 1e-4*st.W_comb;  hi = 0.040*st.W_comb;
while f(hi) < 0 && hi < 0.068*st.W_comb, hi = 1.2*hi; end
Wf = fzero(f, [lo hi], optimset('TolX', 1e-7));
pf = cycle_thrust(st, Wf, comb, eng);
end
