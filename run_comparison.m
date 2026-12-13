%% RUN_COMPARISON  CFM56-5B: single (SAC) vs dual (DAC) fuel-inlet combustor
%
%  2-D CFD of an axial-radial slice of the combustor liner, coupled to a
%  CFM56-5B4 engine cycle, evaluated over the ICAO landing/take-off (LTO)
%  cycle and at cruise. Both combustors are installed in the same engine, so
%  every difference in the results comes from the combustor.
%
%     SAC  CFM56-5B4/P   one dome, one fuel inlet (single annular)
%     DAC  double annular combustor of US Patent 4,194,358 (GE): pilot dome
%          radially inner, main dome radially outer, curved converging
%          inner liner, staggered domes, slotted centerbody. Compared with
%          the certified CFM56-5B4/2P DAC emissions (ICAO databank).
%
%  Outputs (console, results/report.txt, results/*.csv, results/*.png):
%     emissions  : EI NOx / CO / HC per mode, LTO Dp/Foo vs CAEP limits,
%                  compared with the ICAO Engine Emissions Databank
%     fuel/eff.  : fuel flow, TSFC, combustion / thermal / overall efficiency
%     thrust     : net thrust, core and bypass gross thrust, jet velocities
%     pressure   : combustor total-pressure loss, exit total and static
%                  pressure (P4, p4), turbine and nozzle pressures
%
%  Run time: ~25 min in GNU Octave 7+ (less in MATLAB R2016b+) with the
%  default grid (dx = 1.25 mm). Set QUICK = true for a ~4x faster coarse run.
%
%  Files: combustor_config (geometry), coldflow_ns2d (Navier-Stokes),
%  reacting_flow2d (combustion/emissions), engine_data, cycle_*, solve_fuel,
%  combustor_point (CFD <-> cycle coupling), icao_reference, plot_results.

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
addpath(here);
outdir = fullfile(here, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

QUICK       = false;          % coarse grid, for a fast first look
RECALIBRATE = false;          % re-derive the three model constants (SAC only)
SENSITIVITY = true;           % also run the DAC with a spray main stage

dx = 1.25e-3;  if QUICK, dx = 2.5e-3; end
cal = model_calibration();    % Ceps, Cpdf, Cnox: fitted on the SAC only
opts.npass = 2;
opts.react = struct('verbose', false, 'Cpdf', cal.Cpdf, 'Cnox', cal.Cnox, 'Ceps', cal.Ceps);

eng  = size_engine(engine_data());
ops  = operating_points(eng);
ref  = icao_reference();
types = {'SAC', 'DAC'};
logf = fullfile(outdir, 'report.txt');
if exist(logf, 'file'), delete(logf); end
diary(logf);

fprintf('=====================================================================\n');
fprintf(' CFM56-5B combustor comparison: single (SAC) vs dual (DAC) fuel inlet\n');
fprintf('=====================================================================\n');
fprintf(' Engine: %s, %.1f kN take-off, sized airflow %.0f kg/s, OPR %.1f, BPR %.1f\n', ...
        eng.name, eng.F_TO/1e3, eng.W_TO, eng.OPR, eng.BPR);

%% 1. geometry and cold-flow Navier-Stokes (once per geometry)
for t = 1:2
    cfg = combustor_config(types{t}, dx);
    if RECALIBRATE && t == 1
        cal = calibrate_model(cfg, eng, ops, ref, opts);
        opts.react.Cpdf = cal.Cpdf;  opts.react.Cnox = cal.Cnox;  opts.react.Ceps = cal.Ceps;
    end
    fprintf('\n[%s] %s\n   liner %.0f x %.0f mm, grid %d x %d, cold-flow Navier-Stokes ...\n', ...
            types{t}, cfg.name, cfg.L*1e3, cfg.H*1e3, cfg.Nx, cfg.Ny);
    tic;
    flow = coldflow_ns2d(cfg, struct('verbose', false));
    fprintf('   done in %.0f s (%d steps, residual %.1e, max div %.1e), liner K = %.3f\n', ...
            toc, flow.steps, flow.res, flow.div, flow.Kmix);
    res.(types{t}).cfg  = cfg;
    res.(types{t}).flow = flow;
end

%% 2. operating points: CFD <-> cycle coupling
for t = 1:2
    T = types{t};  cfg = res.(T).cfg;  flow = res.(T).flow;
    fprintf('\n[%s] reacting-flow CFD at %d operating points\n', T, numel(ops));
    for k = 1:numel(ops)
        tic;
        [Pk, Rk] = combustor_point(cfg, flow, eng, ops(k), opts);
        P(k) = Pk;  Rs{k} = Rk;   %#ok<SAGROW>
        fprintf('   %-16s Wf %.3f kg/s  T4 %4.0f K  eta_c %.4f  NOx %5.1f  CO %5.1f  HC %4.2f g/kg  (%.0f s)\n', ...
                ops(k).name, Pk.Wf, Pk.T4, Pk.eta_c, Pk.EI_NOx, Pk.EI_CO, Pk.EI_HC, toc);
    end
    res.(T).P = P;  res.(T).R = Rs;
    res.(T).lto = lto_summary(P(1:4), eng);
    clear P Rs
end
res.eng = eng; res.ops = ops; res.ref = ref; res.cal = cal; res.dx = dx;

% thrust at EQUAL fuel flow: put the SAC fuel flow into the DAC-equipped
% engine (with the DAC's combustion efficiency and pressure loss)
for k = 1:numel(ops)
    st = cycle_inlet(ops(k), eng);
    cD = struct('eta_c', res.DAC.P(k).eta_c, 'dP0', res.DAC.P(k).dP0);
    pf = cycle_thrust(st, res.SAC.P(k).Wf, cD, eng);
    res.DAC.F_atSACfuel(k) = pf.F;
end
res.SAC.F_atSACfuel = [res.SAC.P.F];

%% 3. report
S = res.SAC.P;  D = res.DAC.P;  pc = @(d, s) 100*(d - s)./s;
fprintf('\n=====================================================================\n');
fprintf(' RESULTS PER OPERATING POINT (model)          SAC  ->  DAC   (change)\n');
fprintf('=====================================================================\n');
rows = { 'Fuel flow Wf [kg/s]',            'Wf',       '%8.4f';
         'Combustion efficiency [-]',      'eta_c',    '%8.5f';
         'Combustor dP0/P3 [%]',           'dP0',      '%8.3f';
         'Combustor exit total P4 [MPa]',  'P4',       '%8.4f';
         'Combustor exit static p4 [MPa]', 'p4s',      '%8.4f';
         'Combustor exit T4 [K]',          'T4',       '%8.1f';
         'Pattern factor [-]',             'PF',       '%8.3f';
         'Peak gas temperature [K]',       'Tmax',     '%8.0f';
         'Residence time [ms]',            'tres',     '%8.2f';
         'Net thrust [kN]',                'F',        '%8.2f';
         'TSFC [g/(kN s)]',                'TSFC',     '%8.3f';
         'Thermal efficiency [-]',         'eta_th',   '%8.4f';
         'EI NOx [g/kg]',                  'EI_NOx',   '%8.2f';
         'EI CO [g/kg]',                   'EI_CO',    '%8.2f';
         'EI HC [g/kg]',                   'EI_HC',    '%8.3f';
         'NOx rate [g/s]',                 'NOx_gs',   '%8.2f' };
scale = struct('dP0',100,'P4',1e-6,'p4s',1e-6,'tres',1e3,'F',1e-3);
for k = 1:numel(ops)
    fprintf('\n-- %s  (T3 %.0f K, P3 %.2f MPa, FAR %.4f; DAC staging pilot/main %.0f/%.0f %%)\n', ...
            ops(k).name, S(k).T3, S(k).P3/1e6, S(k).FAR, 100*D(k).stage.pilot, 100*D(k).stage.main);
    for r = 1:size(rows, 1)
        f = rows{r,2};  s = S(k).(f);  d = D(k).(f);
        if isfield(scale, f), s = s*scale.(f); d = d*scale.(f); end
        fprintf(['   %-32s ' rows{r,3} '  ' rows{r,3} '   (%+6.1f %%)\n'], rows{r,1}, s, d, pc(d, s));
    end
end

if res.SAC.cfg.casing
    fprintf('\n=====================================================================\n');
    fprintf(' AIR SPLIT (fraction of flame-tube air) AND TAKE-OFF PRESSURE LOSS\n');
    fprintf('=====================================================================\n');
    for t = 1:2
        c = res.(types{t}).cfg;  L = res.(types{t}).P(4).loss;  P3 = res.(types{t}).P(4).P3;
        fprintf(' %s\n', c.name);
        for k = 1:numel(c.hole_names)
            fprintf('   %-36s %5.1f %%\n', c.hole_names{k}, 100*c.hole_split(k));
        end
        fprintf('   %-36s %5.1f %%\n', 'Fuel-nozzle atomiser air', 100*(1 - sum(c.hole_split)));
        fprintf('   take-off dP0/P3: diffuser+dump+annulus %.2f %%, liner orifice %.2f %%, flame tube %.2f %%, heat release %.2f %% -> total %.2f %%\n', ...
                100*L.diffuser/P3, 100*L.orifice/P3, 100*L.tube/P3, 100*L.hot/P3, 100*L.dP0);
    end
end

Ls = res.SAC.lto;  Ld = res.DAC.lto;  rS = ref.SAC;  rD = ref.DAC;
fprintf('\n=====================================================================\n');
fprintf(' ICAO LTO CYCLE  (Dp/Foo in g/kN)         model SAC  model DAC  change | ICAO SAC  ICAO DAC  change\n');
fprintf('=====================================================================\n');
lt = {'NOx Dp/Foo', 'DpFoo_NOx'; 'CO  Dp/Foo', 'DpFoo_CO'; 'HC  Dp/Foo', 'DpFoo_HC'; 'Fuel per LTO [kg]', 'fuel_LTO'};
for r = 1:size(lt, 1)
    f = lt{r,2};
    fprintf('   %-24s %9.1f  %9.1f  %+6.1f%% | %8.1f  %8.1f  %+6.1f%%\n', lt{r,1}, ...
            Ls.(f), Ld.(f), pc(Ld.(f), Ls.(f)), rS.(f), rD.(f), pc(rD.(f), rS.(f)));
end
fprintf('   CAEP/6 NOx limit at PR %.1f: %.1f g/kN   CAEP/8: %.1f g/kN\n', ...
        ref.SAC.PR, ref.CAEP6, ref.CAEP8);
fprintf('   Margin to CAEP/8 (model): SAC %+.1f %%, DAC %+.1f %%\n', ...
        100*(1 - Ls.DpFoo_NOx/ref.CAEP8), 100*(1 - Ld.DpFoo_NOx/ref.CAEP8));

fprintf('\n THRUST AT EQUAL FUEL FLOW (SAC fuel flow fed to the DAC engine):\n');
for k = 1:numel(ops)
    fprintf('   %-16s SAC %7.2f kN   DAC %7.2f kN   (%+.3f %%)\n', ops(k).name, ...
            S(k).F/1e3, res.DAC.F_atSACfuel(k)/1e3, pc(res.DAC.F_atSACfuel(k), S(k).F));
end

c = 5;   % cruise
fprintf('\n CRUISE (FL350, M0.78, %.0f kN): fuel %.1f kg/h SAC vs %.1f kg/h DAC (%+.2f %%), NOx %.0f vs %.0f g/h (%+.0f %%)\n', ...
        S(c).F/1e3, S(c).Wf*3600, D(c).Wf*3600, pc(D(c).Wf, S(c).Wf), ...
        S(c).NOx_gs*3600, D(c).NOx_gs*3600, pc(D(c).NOx_gs, S(c).NOx_gs));
fprintf(' Model constants (fitted on SAC only): Ceps = %.3f, Cpdf = %.4g, Cnox = %.3f\n', cal.Ceps, cal.Cpdf, cal.Cnox);
diary off;

%% 3b. sensitivity: DAC main stage sprayed instead of premixed
if SENSITIVITY
    res.sens = run_sensitivity(res, eng, ops, opts, dx, logf);
end

%% 4. tables, data and figures
write_csv(fullfile(outdir, 'operating_points.csv'), res, types);
save(fullfile(outdir, 'results.mat'), 'res', '-v7');
plot_results(res, outdir);
fprintf('\nResults written to %s\n', outdir);
