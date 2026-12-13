function eng = engine_data()
%ENGINE_DATA  CFM56-5B4 class two-spool separate-flow turbofan (A320).
%   Published anchors: 27,000 lbf (120.1 kN) take-off thrust, bypass ratio
%   5.9 and take-off pressure ratio 27.7 (ICAO Engine Emissions Databank,
%   CFM56-5B4/P and -5B4/2P), fan diameter 1.735 m.
%   Component efficiencies, pressure-ratio split and T4 are typical values
%   for this engine class (assumptions, not OEM data). Both combustor
%   variants are installed in the SAME engine, so every difference in the
%   results comes from the combustor.

eng.name    = 'CFM56-5B4 class';
eng.F_TO    = 120.1e3;     % N, SLS take-off thrust (27,000 lbf)
eng.BPR     = 5.9;         % take-off bypass ratio (ICAO EEDB, -5B4/P)
eng.OPR     = 27.7;        % take-off overall pressure ratio (ICAO EEDB, -5B4/P)
eng.FPR     = 1.65;        % fan bypass pressure ratio
eng.PR_fc   = 1.55;        % fan hub (core side) pressure ratio
eng.PR_b    = 1.95;        % booster (LPC) pressure ratio
eng.T4_des  = 1500;        % K, combustor exit at SLS take-off (sizing only;
                           % calibrated to ICAO take-off fuel flow 1.13 kg/s)

eng.eta_fan = 0.90;  eng.eta_b = 0.89;  eng.eta_hpc = 0.87;
eng.eta_hpt = 0.90;  eng.eta_lpt = 0.92; eng.eta_m  = 0.99;
eng.Cv_noz  = 0.985;       % nozzle velocity coefficient
eng.ram_rec = 0.995;       % intake total-pressure recovery
eng.bleed   = 0.12;        % HPT cooling air, fraction of core flow (bypasses combustor)

eng.cpc = 1005; eng.gc = 1.40;   % cold gas
eng.cph = 1150; eng.gh = 1.333;  % hot gas (turbines, core nozzle)
eng.R   = 287.05;
eng.th  = thermo();
end
