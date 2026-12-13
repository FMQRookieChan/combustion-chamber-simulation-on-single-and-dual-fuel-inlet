function T = fuel_split_report(outdir)
%FUEL_SPLIT_REPORT  Tables, CSV and figure for the DAC fuel-split study
%   (run_fuel_split_study). Reads results/fuelsplit_*.mat and, for the SAC
%   reference, results/results.mat. Writes results/fuel_split_study.csv,
%   results/fuel_split_modes.csv and results/fig11_fuel_split.png.
if nargin < 1
    here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
    outdir = fullfile(here, 'results');
end
d = dir(fullfile(outdir, 'fuelsplit_*.mat'));
C = [];
for q = 1:numel(d)
    if strcmp(d(q).name, 'fuelsplit_low.mat'), continue; end
    s = load(fullfile(outdir, d(q).name));
    if isempty(C), C = s.c; else, C(end+1) = s.c; end %#ok<AGROW>
end
assert(~isempty(C), 'no fuelsplit_*.mat in %s - run run_fuel_split_study first', outdir);
[~, o] = sort([C.fp], 'descend');  C = C(o);
n = numel(C);  fp = [C.fp];
ib = find(abs(fp - 0.30) < 1e-6, 1);  if isempty(ib), ib = 1; end   % baseline case
sac = [];
if exist(fullfile(outdir, 'results.mat'), 'file')
    r = load(fullfile(outdir, 'results.mat'));  sac = r.res.SAC;  ref = r.res.ref;
end
eng = size_engine(engine_data());  ops = operating_points(eng);

% ---- take-off (k = 4), climb (3), cruise (5)
k = 4;
T.pilot_fuel_pct = 100*fp;   T.main_fuel_pct = 100*(1 - fp);
T.Wf_TO       = pv(C, k, 'Wf');
T.Wf_pilot_TO = fp.*T.Wf_TO;          T.Wf_main_TO = (1 - fp).*T.Wf_TO;
T.phi_pilot_TO = arrayfun(@(c) c.P(k).phi_dome.pilot, C);
T.phi_main_TO  = arrayfun(@(c) c.P(k).phi_dome.main,  C);
T.Tmax_pilot_TO = arrayfun(@(c) c.P(k).zone.pilot.Tmax, C);
T.Tmax_main_TO  = arrayfun(@(c) c.P(k).zone.main.Tmax,  C);
T.Tprim_pilot_TO = arrayfun(@(c) c.P(k).zone.pilot.Tprim, C);
T.Tprim_main_TO  = arrayfun(@(c) c.P(k).zone.main.Tprim,  C);
T.T3_TO  = pv(C, k, 'T3');     T.T4_TO = pv(C, k, 'T4');   T.T4cfd_TO = pv(C, k, 'T4_cfd');
T.Tmax_TO = pv(C, k, 'Tmax');  T.PF_TO = pv(C, k, 'PF');
T.P3_TO  = pv(C, k, 'P3')/1e6; T.P4_TO = pv(C, k, 'P4')/1e6;  T.p4s_TO = pv(C, k, 'p4s')/1e6;
T.dP_TO  = 100*pv(C, k, 'dP0');
T.eta_TO = pv(C, k, 'eta_c');
T.F_TO   = pv(C, k, 'F')/1e3;  T.TSFC_TO = pv(C, k, 'TSFC');
T.EINOx_TO = pv(C, k, 'EI_NOx');  T.EICO_TO = pv(C, k, 'EI_CO');  T.EIHC_TO = pv(C, k, 'EI_HC');
T.NOx_gs_TO = pv(C, k, 'NOx_gs'); T.CO_gs_TO = pv(C, k, 'CO_gs');  T.CO2_gs_TO = pv(C, k, 'CO2_gs');
% thrust when every case burns the BASELINE (30/70) fuel flow
Wref = C(ib).P(k).Wf;  st = cycle_inlet(ops(k), eng);
for q = 1:n
    comb = struct('eta_c', C(q).P(k).eta_c, 'dP0', C(q).P(k).dP0);
    pf = cycle_thrust(st, Wref, comb, eng);  T.F_eqfuel_TO(q) = pf.F/1e3;
end
T.dF_eqfuel_pct = 100*(T.F_eqfuel_TO/T.F_eqfuel_TO(ib) - 1);
T.dWf_pct = 100*(T.Wf_TO/T.Wf_TO(ib) - 1);
% climb, cruise, LTO
T.Wf_CL = pv(C, 3, 'Wf');  T.EINOx_CL = pv(C, 3, 'EI_NOx');  T.T4_CL = pv(C, 3, 'T4');
T.Wf_CR = pv(C, 5, 'Wf');  T.TSFC_CR = pv(C, 5, 'TSFC');  T.EINOx_CR = pv(C, 5, 'EI_NOx');
T.EICO_CR = pv(C, 5, 'EI_CO');  T.NOx_CR_kgh = pv(C, 5, 'NOx_gs')*3.6;
T.LTO_NOx = arrayfun(@(c) c.lto.DpFoo_NOx, C);  T.LTO_CO = arrayfun(@(c) c.lto.DpFoo_CO, C);
T.LTO_HC  = arrayfun(@(c) c.lto.DpFoo_HC, C);   T.fuel_LTO = arrayfun(@(c) c.lto.fuel_LTO, C);

% ---- print
lab = arrayfun(@(q) sprintf('%.0f:%.0f', 100*fp(q), 100*(1 - fp(q))), 1:n, 'UniformOutput', false);
fprintf('\n DAC FUEL SPLIT STUDY - upper (pilot) : lower (main) inlet fuel, staged modes\n');
fprintf(' %-34s', 'pilot : main fuel [%]');  fprintf('%10s', lab{:});  fprintf('\n');
rows = {'-- TAKE-OFF (100 %) --', [], '';
        'fuel flow total [kg/s]',  T.Wf_TO,  '%10.4f';
        '  upper (pilot) inlet [kg/s]', T.Wf_pilot_TO, '%10.4f';
        '  lower (main) inlet [kg/s]',  T.Wf_main_TO,  '%10.4f';
        'phi pilot dome',          T.phi_pilot_TO, '%10.2f';
        'phi main dome',           T.phi_main_TO,  '%10.2f';
        'peak T pilot zone [K]',   T.Tmax_pilot_TO, '%10.0f';
        'peak T main zone [K]',    T.Tmax_main_TO,  '%10.0f';
        'mean T pilot primary [K]',T.Tprim_pilot_TO,'%10.0f';
        'mean T main primary [K]', T.Tprim_main_TO, '%10.0f';
        'T4 exit [K]',             T.T4_TO,  '%10.1f';
        'pattern factor',          T.PF_TO,  '%10.3f';
        'P3 [MPa]',                T.P3_TO,  '%10.4f';
        'P4 total [MPa]',          T.P4_TO,  '%10.4f';
        'dP0/P3 [%]',              T.dP_TO,  '%10.3f';
        'eta_c',                   T.eta_TO, '%10.5f';
        'net thrust (rated) [kN]', T.F_TO,   '%10.2f';
        'thrust at baseline fuel [kN]', T.F_eqfuel_TO, '%10.3f';
        '  change vs 30:70 [%]',   T.dF_eqfuel_pct, '%10.3f';
        'fuel change for rated F [%]', T.dWf_pct, '%10.3f';
        'TSFC [g/(kN s)]',         T.TSFC_TO, '%10.3f';
        'EI NOx [g/kg]',           T.EINOx_TO, '%10.2f';
        'EI CO [g/kg]',            T.EICO_TO,  '%10.3f';
        'EI HC [g/kg]',            T.EIHC_TO,  '%10.3f';
        'NOx [g/s]',               T.NOx_gs_TO, '%10.2f';
        'CO2 [kg/s]',              T.CO2_gs_TO/1e3, '%10.4f';
        '-- CLIMB (85 %) --', [], '';
        'fuel flow [kg/s]',        T.Wf_CL,   '%10.4f';
        'T4 [K]',                  T.T4_CL,   '%10.1f';
        'EI NOx [g/kg]',           T.EINOx_CL,'%10.2f';
        '-- CRUISE FL350 --', [], '';
        'fuel flow [kg/s]',        T.Wf_CR,   '%10.4f';
        'TSFC [g/(kN s)]',         T.TSFC_CR, '%10.3f';
        'EI NOx [g/kg]',           T.EINOx_CR,'%10.2f';
        'EI CO [g/kg]',            T.EICO_CR, '%10.3f';
        'NOx [kg/h]',              T.NOx_CR_kgh, '%10.2f';
        '-- ICAO LTO CYCLE --', [], '';
        'NOx Dp/Foo [g/kN]',       T.LTO_NOx, '%10.1f';
        'CO Dp/Foo [g/kN]',        T.LTO_CO,  '%10.1f';
        'HC Dp/Foo [g/kN]',        T.LTO_HC,  '%10.2f';
        'fuel per LTO [kg]',       T.fuel_LTO,'%10.1f'};
for r = 1:size(rows, 1)
    fprintf(' %-34s', rows{r,1});
    if ~isempty(rows{r,2}), fprintf(rows{r,3}, rows{r,2}); end
    fprintf('\n');
end
if ~isempty(sac)
    fprintf(' SAC: TO Wf %.4f kg/s, T4 %.1f K, P4 %.4f MPa, dP0 %.3f %%, EI NOx %.2f, EI CO %.3f, LTO NOx %.1f g/kN\n', ...
        sac.P(4).Wf, sac.P(4).T4, sac.P(4).P4/1e6, 100*sac.P(4).dP0, sac.P(4).EI_NOx, sac.P(4).EI_CO, sac.lto.DpFoo_NOx);
end

% ---- baseline per-mode fuel split (all five operating points)
Pb = C(ib).P;
M.mode = {Pb.name};
for j = 1:numel(Pb)
    M.pilot_pct(j) = 100*Pb(j).stage.pilot;  M.main_pct(j) = 100*Pb(j).stage.main;
    M.Wf(j) = Pb(j).Wf;  M.Wf_pilot(j) = Pb(j).stage.pilot*Pb(j).Wf;  M.Wf_main(j) = Pb(j).stage.main*Pb(j).Wf;
    M.phi_pilot(j) = Pb(j).phi_dome.pilot;  M.phi_main(j) = Pb(j).phi_dome.main;
    M.T4(j) = Pb(j).T4;  M.P4(j) = Pb(j).P4/1e6;  M.F(j) = Pb(j).F/1e3;
    M.EI_NOx(j) = Pb(j).EI_NOx;  M.EI_CO(j) = Pb(j).EI_CO;  M.EI_HC(j) = Pb(j).EI_HC;
end
fprintf('\n BASELINE DAC (30:70 in staged modes) - fuel per inlet in every mode\n');
fprintf(' %-16s %7s %7s %9s %9s %9s %6s %6s %7s %7s %7s %7s %7s\n', 'mode', 'pilot%', 'main%', 'Wf', 'Wf_pilot', 'Wf_main', ...
        'phi_p', 'phi_m', 'T4', 'P4', 'F', 'EINOx', 'EICO');
for j = 1:numel(Pb)
    fprintf(' %-16s %7.0f %7.0f %9.4f %9.4f %9.4f %6.2f %6.2f %7.0f %7.3f %7.1f %7.2f %7.2f\n', M.mode{j}, M.pilot_pct(j), ...
        M.main_pct(j), M.Wf(j), M.Wf_pilot(j), M.Wf_main(j), M.phi_pilot(j), M.phi_main(j), M.T4(j), M.P4(j), ...
        M.F(j), M.EI_NOx(j), M.EI_CO(j));
end

% ---- CSV
wcsv(fullfile(outdir, 'fuel_split_study.csv'), T, n);
fid = fopen(fullfile(outdir, 'fuel_split_modes.csv'), 'w');
fprintf(fid, 'mode,pilot_pct,main_pct,Wf_kg_s,Wf_pilot_kg_s,Wf_main_kg_s,phi_pilot,phi_main,T4_K,P4_MPa,F_kN,EI_NOx,EI_CO,EI_HC\n');
for j = 1:numel(Pb)
    fprintf(fid, '%s,%.1f,%.1f,%.5f,%.5f,%.5f,%.4f,%.4f,%.2f,%.5f,%.3f,%.4f,%.4f,%.4f\n', M.mode{j}, M.pilot_pct(j), ...
        M.main_pct(j), M.Wf(j), M.Wf_pilot(j), M.Wf_main(j), M.phi_pilot(j), M.phi_main(j), M.T4(j), M.P4(j), ...
        M.F(j), M.EI_NOx(j), M.EI_CO(j), M.EI_HC(j));
end
fclose(fid);

% ---- figure
cP = [235 104 52]/255;  cM = [120 70 200]/255;  cS = [42 120 214]/255;  ink = [0.32 0.32 0.31];
x = 100*fp;  xl = [min(x) - 6, max(x) + 6];
fig = figure('Position', [50 50 1300 700], 'Color', 'w');
% (1) fuel per inlet
subplot(2, 3, 1); hold on; box off; grid on;
b = bar(x, [T.Wf_pilot_TO' T.Wf_main_TO'], 0.6, 'stacked');
set(b(1), 'FaceColor', cP, 'EdgeColor', 'none');  set(b(2), 'FaceColor', cM, 'EdgeColor', 'none');
legend(b, {'upper (pilot)', 'lower (main)'}, 'Location', 'north');  legend boxoff;
xlim(xl); ylim([0 1.45]);  title('take-off fuel per inlet [kg/s]', 'FontWeight', 'normal');
% (2) zone temperatures
subplot(2, 3, 2); hold on; box off; grid on;
plot(x, T.Tmax_pilot_TO, '-o', 'Color', cP, 'LineWidth', 2, 'MarkerFaceColor', cP);
plot(x, T.Tmax_main_TO,  '-s', 'Color', cM, 'LineWidth', 2, 'MarkerFaceColor', cM);
plot(x, T.T4_TO, '-d', 'Color', ink, 'LineWidth', 1.5, 'MarkerFaceColor', ink);
legend({'peak T, pilot zone', 'peak T, main zone', 'T4 exit'}, 'Location', 'northwest');  legend boxoff;
xlim(xl);  title('take-off temperature [K]', 'FontWeight', 'normal');
% (3) pressure
subplot(2, 3, 3); hold on; box off; grid on;
plot(x, T.P4_TO, '-o', 'Color', cP, 'LineWidth', 2, 'MarkerFaceColor', cP);
if ~isempty(sac), plot(xl, [1 1]*sac.P(4).P4/1e6, '--', 'Color', cS, 'LineWidth', 1.2); end
xlim(xl);  title(sprintf('take-off P4 [MPa] (dP0/P3 %.2f-%.2f %%)', min(T.dP_TO), max(T.dP_TO)), 'FontWeight', 'normal');
% (4) thrust at equal fuel and fuel at equal thrust
subplot(2, 3, 4); hold on; box off; grid on;
plot(x, T.dF_eqfuel_pct, '-o', 'Color', cP, 'LineWidth', 2, 'MarkerFaceColor', cP);
plot(x, T.dWf_pct, '-s', 'Color', cM, 'LineWidth', 2, 'MarkerFaceColor', cM);
legend({'thrust at equal fuel', 'fuel at equal thrust'}, 'Location', 'southwest');  legend boxoff;
xlim(xl);  title('take-off change vs 30:70 [%]', 'FontWeight', 'normal');
xlabel('pilot share of fuel [%]  (main = 100 - pilot)');
% (5) NOx
subplot(2, 3, 5); hold on; box off; grid on;
plot(x, T.EINOx_TO, '-o', 'Color', cP, 'LineWidth', 2, 'MarkerFaceColor', cP);
plot(x, T.LTO_NOx, '-s', 'Color', cM, 'LineWidth', 2, 'MarkerFaceColor', cM);
if ~isempty(sac)
    plot(xl, [1 1]*sac.P(4).EI_NOx, '--', 'Color', cS, 'LineWidth', 1.2);
    plot(xl, [1 1]*ref.CAEP8, '-', 'Color', ink);
    text(xl(2) - 1, ref.CAEP8, 'CAEP/8', 'Color', ink, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
end
legend({'take-off EI NOx [g/kg]', 'LTO NOx D_p/F_{00} [g/kN]'}, 'Location', 'northwest');  legend boxoff;
xlim(xl);  title('NOx', 'FontWeight', 'normal');
% (6) CO, HC
subplot(2, 3, 6); hold on; box off; grid on;
plot(x, T.EICO_TO, '-o', 'Color', cP, 'LineWidth', 2, 'MarkerFaceColor', cP);
plot(x, T.EIHC_TO, '-s', 'Color', cM, 'LineWidth', 2, 'MarkerFaceColor', cM);
plot(x, 100*(1 - T.eta_TO), '-d', 'Color', ink, 'LineWidth', 1.5, 'MarkerFaceColor', ink);
legend({'EI CO [g/kg]', 'EI HC [g/kg]', '1 - \eta_c [%]'}, 'Location', 'northwest');  legend boxoff;
xlim(xl);  title('take-off CO, HC, inefficiency', 'FontWeight', 'normal');
for q = 1:6, subplot(2, 3, q); set(gca, 'FontSize', 8, 'XTick', fliplr(x)); end
annotation('textbox', [0.1 0.0 0.8 0.03], 'String', ...
   'DAC baseline geometry (pilot:main dome air 16:44 %); idle and approach always pilot only; dashed = SAC', ...
   'EdgeColor', 'none', 'Color', ink, 'HorizontalAlignment', 'center', 'FontSize', 8);
set(fig, 'PaperPositionMode', 'auto');
if exist('OCTAVE_VERSION', 'builtin'), dev = '-dpngcairo'; else, dev = '-dpng'; end
print(fig, fullfile(outdir, 'fig11_fuel_split.png'), dev, '-r150');
T.modes = M;
end

function v = pv(C, k, fld)
v = zeros(1, numel(C));
for q = 1:numel(C), v(q) = C(q).P(k).(fld); end
end

function wcsv(file, T, n)
fid = fopen(file, 'w');
fn = fieldnames(T);
fprintf(fid, '%s,', fn{1:end-1});  fprintf(fid, '%s\n', fn{end});
for q = 1:n
    for j = 1:numel(fn)
        v = T.(fn{j});  fprintf(fid, '%.6g', v(q));
        if j < numel(fn), fprintf(fid, ','); else, fprintf(fid, '\n'); end
    end
end
fclose(fid);
end
