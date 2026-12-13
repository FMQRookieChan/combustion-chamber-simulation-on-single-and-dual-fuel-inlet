function [P, R] = combustor_point(cfg, flow, eng, op, opts)
%COMBUSTOR_POINT  One engine operating point with the 2-D combustor CFD
%                 coupled to the engine cycle.
%
%   1. Cycle gives combustor inlet T3, P3 and liner airflow.
%   2. Fuel flow is found that delivers the required thrust, using the
%      current combustor efficiency eta_c and total-pressure loss dP0.
%   3. The 2-D reacting-flow CFD is run with that fuel flow and the
%      combustor's fuel staging -> new eta_c, dP0, T4, emissions.
%   Steps 2-3 are repeated (opts.npass times) so that thrust, fuel flow and
%   combustor performance are consistent. A less efficient or lossier
%   combustor therefore needs more fuel for the same thrust.
%
%   Pressure loss = diffuser/dump loss + liner loss (cold-flow CFD, annulus
%   to liner exit, total pressure) + heat-addition (Rayleigh) loss.

if nargin < 5, opts = struct(); end
npass = getf(opts, 'npass', 2);
ropts = getf(opts, 'react', struct());

st    = cycle_inlet(op, eng);
circ  = 2*pi*cfg.r_mean;                 % CFD is per metre of circumference
stage = fuel_staging(cfg, op.tau_stage);
comb  = struct('eta_c', 0.995, 'dP0', 0.045);
R0 = [];
for pass = 1:npass
    pf  = solve_fuel(st, op.F, comb, eng);
    if cfg.casing, Wa = st.W_core/circ; else, Wa = st.W_comb/circ; end
    opc = struct('T3', st.T3, 'P3', st.P3, 'Wair', Wa, 'Wliner', st.W_comb/circ, ...
                 'Wfuel', pf.Wf/circ, 'stage', stage);
    R   = reacting_flow2d(cfg, flow, opc, ropts, R0);
    R0  = R;
    [dP0, L] = pressure_loss(cfg, flow, R, opc, st, pf.FAR);
    comb = struct('eta_c', R.eta_c, 'dP0', dP0);
end
pf = solve_fuel(st, op.F, comb, eng);    % final, consistent cycle

% ---- collect results
P.name   = op.name;   P.tau = op.tau;   P.tmin = op.tmin;
P.T3 = st.T3;  P.P3 = st.P3;  P.W_core = st.W_core;  P.W_comb = st.W_comb;
P.OPR = st.OPR;  P.BPR = st.BPR;  P.W_total = st.W_core + st.W_bp;
P.Wf  = pf.Wf;   P.FAR = pf.FAR;  P.phi = pf.FAR*eng.th.AFRst;
P.stage = stage;
P.phi_dome = dome_phi(cfg, flow, stage, pf.Wf, st.W_comb, eng.th.AFRst);
P.eta_c = R.eta_c;  P.dP0 = dP0;  P.loss = L;
P.T4  = pf.T4;  P.T4_cfd = R.T4;  P.PF = R.PF;  P.Tmax = R.Tmax;
P.P4  = pf.P4;                                   % combustor exit total pressure
P.p4s = pf.P4 - L.q4;                            % combustor exit static pressure
P.Vj  = R.Vj;   P.tres = R.tres;  P.Vhot = R.Vhot;
P.EI_NOx = R.EI_NOx;  P.EI_CO = R.EI_CO;  P.EI_HC = R.EI_HC;
P.NOx_gs = R.EI_NOx*pf.Wf;  P.CO_gs = R.EI_CO*pf.Wf;  P.HC_gs = R.EI_HC*pf.Wf;
P.CO2_gs = 3.16e3*pf.Wf*R.eta_c;                 % 3.16 kg CO2 per kg Jet-A burnt
P.F = pf.F;  P.TSFC = pf.TSFC;  P.TSFC_imp = pf.TSFC_imp;
P.eta_th = pf.eta_th;  P.eta_p = pf.eta_p;  P.eta_o = pf.eta_o;
P.Vjet_core = pf.Vjet_core;  P.Vjet_bp = pf.Vjet_bp;
P.Fg_core = pf.Fg_core;  P.Fg_bp = pf.Fg_bp;
P.P5 = pf.P5;  P.T5 = pf.T5;  P.T45 = pf.T45;  P.P45 = pf.P45;
P.iters = R.iters;
P.zone = zone_T(cfg, R, stage);
end

function [dP0, L] = pressure_loss(cfg, flow, R, opc, st, FAR)
qj     = R.rho3*R.Vj^2;                          % rho3 * Vj^2
L.diff = cfg.dP_diffuser*st.P3;                  % pre-diffuser + dump [Pa]
L.cold = flow.Kmix*qj;                           % cold-flow CFD loss (liner, or
                                                 % diffuser+dump+liner for casing)
G4     = opc.Wliner*(1 + FAR)/cfg.Hexit;         % exit mass flux [kg/m2/s]
L.hot  = max(G4^2*(1/R.rho4 - 1/R.rho3), 0);     % heat-addition loss
L.q4   = 0.5*G4^2/R.rho4;                        % exit dynamic pressure
if isfield(flow, 'K_diffuser')                   % full module: loss breakdown
    L.diffuser = flow.K_diffuser*qj;  L.orifice = flow.K_orifice*qj;  L.tube = flow.K_tube*qj;
end
dP0    = (L.diff + L.cold + L.hot)/st.P3;
L.dP0  = dP0;
L.liner_dPP = 0.5*qj/st.P3;                      % liner wall dP/P3 (orifice)
end

function s = dome_phi(cfg, flow, stage, Wf, Wcomb, AFRst)
% equivalence ratio of each fuel stage based on its own dome air
f = fieldnames(stage);
for q = 1:numel(f)
    a = 0;
    if cfg.casing                                % CFD air split
        a = sum(flow.hole_split(strcmp(cfg.hole_stage, f{q})));
    else
        for k = 1:numel(cfg.inlets)
            if strcmp(cfg.inlets(k).stage, f{q}), a = a + cfg.inlets(k).split; end
        end
    end
    s.(f{q}) = stage.(f{q})*Wf/(a*Wcomb)*AFRst;
end
end

function z = zone_T(cfg, R, stage)
% peak and primary-zone mean temperature of each fuel stage's zone
% (DAC: pilot zone above the dome splitter, main zone below it)
[X, Y] = ndgrid(cfg.xc, cfg.yc);
ins = cfg.inside & ~cfg.solid;
prim = ins & X < cfg.xd + cfg.td + 0.040;            % first 40 mm of the flame tube
f = fieldnames(stage);
for q = 1:numel(f)
    if isfield(cfg, 'y_split')
        if strcmp(f{q}, 'pilot'), m = Y > cfg.y_split; else, m = Y <= cfg.y_split; end
    else
        m = true(size(X));
    end
    a = ins & m;  b = prim & m;
    z.(f{q}).Tmax  = max(R.T(a));
    z.(f{q}).Tprim = sum(R.rho(b).*R.T(b))/sum(R.rho(b));   % density-weighted mean
end
end

function v = getf(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end
