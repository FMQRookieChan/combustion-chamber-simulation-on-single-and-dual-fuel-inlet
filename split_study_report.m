function T = split_study_report(outdir)
%SPLIT_STUDY_REPORT  Table, CSV and figure for the DAC upper/lower inlet
%   air-split study (run_split_study). Reads results/split_*.mat and, for the
%   SAC reference lines, results/results.mat.
if nargin < 1
    here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
    outdir = fullfile(here, 'results');
end
d = dir(fullfile(outdir, 'split_*.mat'));
assert(~isempty(d), 'no split_*.mat in %s - run run_split_study first', outdir);
for q = 1:numel(d)
    s = load(fullfile(outdir, d(q).name));  C(q) = s.c; %#ok<AGROW>
end
[~, o] = sort([C.frac]);  C = C(o);
n = numel(C);
sac = [];
if exist(fullfile(outdir, 'results.mat'), 'file')
    r = load(fullfile(outdir, 'results.mat'));  sac = r.res.SAC;  ref = r.res.ref;
end

% ---- table
f   = [C.frac];  rat = [C.ratio];
g = @(k, fld) arrayfun(@(c) c.P(k).(fld), C);
T.pilot_pct   = 100*0.60*f;            T.main_pct = 100*0.60*(1 - f);
T.ratio       = rat;
T.phi_pilot_TO = arrayfun(@(c) c.P(4).phi_dome.pilot, C);
T.phi_main_TO  = arrayfun(@(c) c.P(4).phi_dome.main,  C);
T.phi_pilot_idle = arrayfun(@(c) c.P(1).phi_dome.pilot, C);
T.LTO_NOx  = arrayfun(@(c) c.lto.DpFoo_NOx, C);
T.LTO_CO   = arrayfun(@(c) c.lto.DpFoo_CO, C);
T.EINOx_TO = g(4, 'EI_NOx');   T.EINOx_cl = g(3, 'EI_NOx');
T.EICO_idle = g(1, 'EI_CO');   T.EIHC_idle = g(1, 'EI_HC');
T.EICO_app  = g(2, 'EI_CO');
T.eta_idle = g(1, 'eta_c');    T.eta_app = g(2, 'eta_c');  T.eta_TO = g(4, 'eta_c');
T.dP_TO    = 100*g(4, 'dP0');  T.P4_TO = g(4, 'P4')/1e6;
T.Wf_TO    = g(4, 'Wf');       T.TSFC_cr = g(5, 'TSFC');
T.fuel_LTO = arrayfun(@(c) c.lto.fuel_LTO, C);
T.PF_TO    = g(4, 'PF');       T.Tmax_TO = g(4, 'Tmax');   T.Tmax_idle = g(1, 'Tmax');
T.NOx_cruise = g(5, 'NOx_gs')*3600/1000;                   % kg/h

fprintf('\n DAC UPPER (pilot) / LOWER (main) DOME AIR SPLIT STUDY  (total dome air 60 %% of liner air)\n');
lab = arrayfun(@(k) sprintf('%.0f:%.0f', T.pilot_pct(k), T.main_pct(k)), 1:n, 'UniformOutput', false);
fprintf(' %-26s', 'pilot : main dome air [%]');  fprintf('%11s', lab{:});  fprintf('\n');
rows = { 'upper/lower ratio',          T.ratio,         '%11.2f';
         'pilot phi, idle',            T.phi_pilot_idle,'%11.2f';
         'pilot / main phi, take-off', [],              '';
         'LTO NOx Dp/Foo [g/kN]',      T.LTO_NOx,       '%11.1f';
         'LTO CO Dp/Foo [g/kN]',       T.LTO_CO,        '%11.1f';
         'EI NOx take-off [g/kg]',     T.EINOx_TO,      '%11.2f';
         'EI NOx climb [g/kg]',        T.EINOx_cl,      '%11.2f';
         'EI CO idle [g/kg]',          T.EICO_idle,     '%11.2f';
         'EI CO approach [g/kg]',      T.EICO_app,      '%11.2f';
         'eta_c idle',                 T.eta_idle,      '%11.5f';
         'eta_c take-off',             T.eta_TO,        '%11.5f';
         'dP0/P3 take-off [%]',        T.dP_TO,         '%11.3f';
         'P4 take-off [MPa]',          T.P4_TO,         '%11.4f';
         'fuel flow take-off [kg/s]',  T.Wf_TO,         '%11.4f';
         'fuel per LTO [kg]',          T.fuel_LTO,      '%11.1f';
         'cruise TSFC [g/(kN s)]',     T.TSFC_cr,       '%11.3f';
         'cruise NOx [kg/h]',          T.NOx_cruise,    '%11.2f';
         'pattern factor take-off',    T.PF_TO,         '%11.3f';
         'peak T take-off [K]',        T.Tmax_TO,       '%11.0f';
         'peak T idle [K]',            T.Tmax_idle,     '%11.0f' };
for r = 1:size(rows, 1)
    fprintf(' %-26s', rows{r,1});
    if isempty(rows{r,2})
        for k = 1:n, fprintf('%11s', sprintf('%.2f/%.2f', T.phi_pilot_TO(k), T.phi_main_TO(k))); end
    else
        fprintf(rows{r,3}, rows{r,2});
    end
    fprintf('\n');
end
if ~isempty(sac)
    fprintf(' SAC reference: LTO NOx %.1f g/kN, TO EI NOx %.2f, idle EI CO %.2f, TO dP0/P3 %.3f %%, TO fuel %.4f kg/s\n', ...
            sac.lto.DpFoo_NOx, sac.P(4).EI_NOx, sac.P(1).EI_CO, 100*sac.P(4).dP0, sac.P(4).Wf);
end

% ---- CSV
fid = fopen(fullfile(outdir, 'split_study.csv'), 'w');
fn = fieldnames(T);
fprintf(fid, '%s,', fn{1:end-1});  fprintf(fid, '%s\n', fn{end});
for k = 1:n
    for j = 1:numel(fn)
        v = T.(fn{j});  fprintf(fid, '%.6g', v(k));
        if j < numel(fn), fprintf(fid, ','); else, fprintf(fid, '\n'); end
    end
end
fclose(fid);

% ---- figure
cD = [235 104 52]/255;  cS = [42 120 214]/255;  ink = [0.32 0.32 0.31];
x = 100*f;  xb = 100*16/60;
fig = figure('Position', [50 50 1250 660], 'Color', 'w');
P = { T.LTO_NOx,  'LTO NOx D_p/F_{00} [g/kN]',   'LTO_NOx';
      T.EINOx_TO, 'take-off EI NOx [g/kg]',      'EINOx_TO';
      T.EICO_idle,'idle EI CO [g/kg]',           'EICO_idle';
      100*(1 - T.eta_idle), 'idle combustion inefficiency 1-\eta_c [%]', 'ineff_idle';
      T.dP_TO,    'take-off \DeltaP_0/P_3 [%]',  'dP_TO';
      T.PF_TO,    'take-off pattern factor',     'PF_TO' };
sacv = [];
if ~isempty(sac)
    sacv = [sac.lto.DpFoo_NOx, sac.P(4).EI_NOx, sac.P(1).EI_CO, 100*(1 - sac.P(1).eta_c), 100*sac.P(4).dP0, sac.P(4).PF];
end
for q = 1:6
    subplot(2, 3, q); hold on; box off; grid on; set(gca, 'GridAlpha', 0.15);
    y = P{q,1};
    yy = y;  if ~isempty(sacv), yy = [y sacv(q)]; end
    yl = [min(yy) max(yy)];  pad = 0.12*max(diff(yl), 1e-6);
    plot([xb xb], [yl(1)-pad yl(2)+pad], ':', 'Color', ink);
    if ~isempty(sacv)
        plot([10 85], [1 1]*sacv(q), '--', 'Color', cS, 'LineWidth', 1.2);
        text(84, sacv(q), 'SAC', 'Color', cS, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
    end
    if q == 1 && ~isempty(sac)
        plot([10 85], [1 1]*ref.CAEP8, '-', 'Color', ink);
        text(11, ref.CAEP8, 'CAEP/8', 'Color', ink, 'VerticalAlignment', 'bottom');
    end
    plot(x, y, '-o', 'Color', cD, 'LineWidth', 2, 'MarkerFaceColor', cD, 'MarkerSize', 6);
    xlim([10 85]);  ylim([yl(1)-pad yl(2)+pad]);
    set(gca, 'XTick', x, 'XTickLabel', lab);
    title(P{q,2}, 'FontWeight', 'normal');
    set(gca, 'FontSize', 8);
    if q == 5, xlabel('upper (pilot) : lower (main) dome air  [% of flame-tube air]', 'FontSize', 9); end
end
annotation('textbox', [0.1 0.0 0.8 0.03], 'String', ...
   'DAC, total dome air 60 %, fuel staging unchanged; dotted line = baseline 16:44; dashed = SAC', ...
   'EdgeColor', 'none', 'Color', ink, 'HorizontalAlignment', 'center', 'FontSize', 8);
set(fig, 'PaperPositionMode', 'auto');
if exist('OCTAVE_VERSION', 'builtin'), dev = '-dpngcairo'; else, dev = '-dpng'; end
print(fig, fullfile(outdir, 'fig10_split_study.png'), dev, '-r150');
end
