function pf = cycle_thrust(st, Wf, comb, eng)
%CYCLE_THRUST  Combustor exit -> HPT -> LPT -> nozzles, given fuel flow Wf.
%   comb.eta_c : combustion efficiency (from the 2-D CFD)
%   comb.dP0   : combustor total-pressure loss, fraction of P3 (from CFD)
th = eng.th;
FAR = Wf/st.W_comb;
Q   = FAR/(1+FAR)*comb.eta_c*th.LHV;               % J per kg of gas
T4  = T_of_h(h_of_T(st.T3, th) + Q, th);
P4  = st.P3*(1 - comb.dP0);
W4  = st.W_comb + Wf;
T41 = (W4*eng.cph*T4 + st.W_bleed*eng.cpc*st.T3)/(W4*eng.cph + st.W_bleed*eng.cpc);
W41 = W4 + st.W_bleed;
kh  = eng.gh/(eng.gh-1);

% HPT drives HPC
dT  = st.W_core*eng.cpc*(st.T3 - st.T25)/eng.eta_m/(W41*eng.cph);
T45 = T41 - dT;  T45s = T41 - dT/eng.eta_hpt;
% LPT drives fan (bypass + core side) and booster
dT2 = (st.W_bp*eng.cpc*(st.T13 - st.T2) + st.W_core*eng.cpc*(st.T25 - st.T2)) ...
      /eng.eta_m/(W41*eng.cph);
T5  = T45 - dT2; T5s = T45 - dT2/eng.eta_lpt;
if T45s <= 0 || T5s <= 0 || T5 <= 0
    pf = struct('F',-1e9,'T4',T4,'P4',P4); return
end
P45 = P4*(T45s/T41)^kh;
P5  = P45*(T5s/T45)^kh;

[Fgc, Vc] = nozzle(W41,      P5,     T5,     st.p0, eng.cph, eng.gh, eng);
[Fgb, Vb] = nozzle(st.W_bp,  st.P13, st.T13, st.p0, eng.cpc, eng.gc, eng);
Wair = st.W_core + st.W_bp;
F = Fgc + Fgb - Wair*st.V0;

KE = 0.5*W41*Vc^2 + 0.5*st.W_bp*Vb^2 - 0.5*Wair*st.V0^2;
pf.F = F; pf.Wf = Wf; pf.FAR = FAR; pf.T4 = T4; pf.T41 = T41; pf.P4 = P4;
pf.T45 = T45; pf.P45 = P45; pf.T5 = T5; pf.P5 = P5;
pf.Vjet_core = Vc; pf.Vjet_bp = Vb; pf.Fg_core = Fgc; pf.Fg_bp = Fgb;
pf.TSFC = Wf/max(F,1)*1e6;                  % mg/(N s) = g/(kN s)
pf.TSFC_imp = pf.TSFC*3600/1e6*9.80665;     % lb/(lbf h)
pf.eta_th = KE/(Wf*th.LHV);
if st.V0 > 0
    pf.eta_p  = F*st.V0/KE;
    pf.eta_o  = F*st.V0/(Wf*th.LHV);
else
    pf.eta_p = NaN; pf.eta_o = NaN;
end
end

function [Fg, Veff] = nozzle(W, Pt, Tt, pa, cp, g, eng)
% convergent nozzle with choking and pressure thrust
R = cp*(g-1)/g;  k = (g-1)/g;
pcrit = ((g+1)/2)^(g/(g-1));
if Pt/pa >= pcrit
    Ts = Tt*2/(g+1); ps = Pt/pcrit;
    V  = eng.Cv_noz*sqrt(g*R*Ts);
    A  = W/(ps/(R*Ts)*V);
    Fg = W*V + A*(ps - pa);
elseif Pt >= pa
    V  = eng.Cv_noz*sqrt(2*cp*Tt*(1 - (pa/Pt)^k));
    Fg = W*V;
else                                        % sub-ambient: drag (keeps F monotonic)
    V  = -sqrt(2*cp*Tt*((pa/Pt)^k - 1));
    Fg = W*V;
end
Veff = Fg/max(W,1e-9);
end
