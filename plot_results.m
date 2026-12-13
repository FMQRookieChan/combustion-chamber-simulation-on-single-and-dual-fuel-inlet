function plot_results(res, outdir)
%PLOT_RESULTS  Figures for the SAC vs DAC comparison (saved as PNG).
%   Works in MATLAB and GNU Octave. Call after run_comparison, or:
%       load results/results.mat; plot_results(res, 'results')

if nargin < 2, outdir = '.'; end
cS = [42 120 214]/255;   cD = [235 104 52]/255;          % SAC blue, DAC orange
tint = @(c) c + 0.55*(1 - c);                            % ICAO = lighter tint
ink = [0.32 0.32 0.31];
ops = res.ops;  ref = res.ref;  eng = res.eng;
S = res.SAC.P;  D = res.DAC.P;
modes = {'Idle','Approach','Climb','Take-off'};
set(0, 'defaultAxesFontSize', 9, 'defaultTextFontSize', 9);

%% 1. geometry, inlets and cold-flow streamlines
f = figure('Position', [50 50 1100 640], 'Color', 'w');
for t = 1:2
    T = pick(t);  cfg = res.(T).cfg;  fl = res.(T).flow;
    subplot(2, 1, t);
    sp = sqrt(fl.uc.^2 + fl.vc.^2)*res.(T).R{4}.Vj;        % m/s at take-off
    showfield(cfg, sp, [0 200], ramp_blue(64));
    cb = colorbar; ylabel(cb, 'mean velocity at take-off [m/s]');
    xe = linspace(0, cfg.L, cfg.Nx+1)*1e3;  ye = linspace(0, cfg.H, cfg.Ny+1)*1e3;
    contour(xe, ye, fl.psi', 28, 'LineColor', [1 1 1]*0.15, 'LineWidth', 0.6);
    draw_inlets(cfg);
    xlim([-6 cfg.L*1e3+2]); ylim([-6 cfg.H*1e3+6]);
    title(sprintf('%s: cold-flow streamlines, take-off velocity', cfg.name), 'FontWeight', 'normal');
    xlabel('axial distance from dome x [mm]'); ylabel('radial y [mm]');
end
save_fig(f, outdir, 'fig1_geometry_flow');

%% 2. temperature fields
f = figure('Position', [50 50 1250 620], 'Color', 'w');
show = [1 2 4];
for t = 1:2
    T = pick(t);  cfg = res.(T).cfg;
    for c = 1:3
        k = show(c);  R = res.(T).R{k};
        subplot(2, 3, (t-1)*3 + c);
        showfield(cfg, R.T, [400 2500], ramp_heat(128));
        ph = R.phi;  ph(cfg.solid) = 0;
        contour(cfg.xc*1e3, cfg.yc*1e3, ph', [1 1], 'w--', 'LineWidth', 0.8);
        draw_inlets(cfg, true);
        title(sprintf('%s %s: T_{max} %.0f K, PF %.2f', T, strtok(ops(k).name), ...
              R.Tmax, R.PF), 'FontWeight', 'normal');
        if c == 1, ylabel('y [mm]'); end
        if t == 2, xlabel('x [mm]'); end
    end
end
cb = colorbar; set(cb, 'Position', [0.93 0.15 0.012 0.7]); ylabel(cb, 'T [K]');
annotation('textbox', [0.1 0.0 0.8 0.04], 'String', ...
   'dashed: stoichiometric contour.  DAC: outer pilot dome only at idle/approach; inner main dome takes 70 % of the fuel at climb/take-off', ...
   'EdgeColor', 'none', 'Color', ink, 'HorizontalAlignment', 'center', 'FontSize', 8);
save_fig(f, outdir, 'fig2_temperature_fields');

%% 3. pollutant fields: NO at take-off, CO at approach
f = figure('Position', [50 50 1150 560], 'Color', 'w');
for t = 1:2
    T = pick(t);  cfg = res.(T).cfg;
    R = res.(T).R{4};
    subplot(2, 2, t);
    showfield(cfg, 1e6*R.Yno, [0 max(1e6*res.SAC.R{4}.Yno(:))], ramp_heat(128));
    cb = colorbar; ylabel(cb, 'NO [ppm mass]'); draw_inlets(cfg, true);
    title(sprintf('%s take-off: NO, EI_{NOx} %.1f g/kg', T, res.(T).P(4).EI_NOx), 'FontWeight', 'normal');
    R = res.(T).R{2};
    subplot(2, 2, 2 + t);
    showfield(cfg, 1e3*R.Yco, [0 10], ramp_blue(128));
    cb = colorbar; ylabel(cb, 'CO [g/kg gas]'); draw_inlets(cfg, true);
    title(sprintf('%s approach: CO, EI_{CO} %.1f g/kg', T, res.(T).P(2).EI_CO), 'FontWeight', 'normal');
    xlabel('x [mm]');
end
save_fig(f, outdir, 'fig3_pollutant_fields');

%% 4. emission indices per LTO mode, model vs ICAO databank
f = figure('Position', [50 50 1250 420], 'Color', 'w');
sp = {'EI_NOx','EI_CO','EI_HC'};  lab = {'EI NOx [g/kg fuel]','EI CO [g/kg fuel]','EI HC [g/kg fuel]'};
for q = 1:3
    subplot(1, 3, q);
    Y = [[S(1:4).(sp{q})]', ref.SAC.(sp{q})', [D(1:4).(sp{q})]', ref.DAC.(sp{q})'];
    gbar(Y, {cS, tint(cS), cD, tint(cD)});
    set(gca, 'XTick', 1:4, 'XTickLabel', modes); ylabel(lab{q}); box off; grid on;
    set(gca, 'GridAlpha', 0.15);
    if q == 1
        legend({'SAC model','SAC ICAO (-5B4/P)','DAC model','DAC ICAO (-5B4/2P)'}, ...
               'Location', 'northwest', 'Box', 'off');
    end
    title(strrep(lab{q}, ' [g/kg fuel]', ''), 'FontWeight', 'normal');
end
save_fig(f, outdir, 'fig4_emission_indices');

%% 5. LTO Dp/Foo vs CAEP limits
f = figure('Position', [50 50 1150 400], 'Color', 'w');
fl = {'DpFoo_NOx','DpFoo_CO','DpFoo_HC'};  ttl = {'NOx','CO','HC'};
for q = 1:3
    subplot(1, 3, q);
    Y = [res.SAC.lto.(fl{q}), ref.SAC.(fl{q}); res.DAC.lto.(fl{q}), ref.DAC.(fl{q})];
    gbar(Y, {[cS; cD], [tint(cS); tint(cD)]}, true);
    set(gca, 'XTick', 1:2, 'XTickLabel', {'SAC','DAC'}); box off; grid on; set(gca, 'GridAlpha', 0.15);
    ylabel('Dp/Foo [g/kN]'); hold on;
    for g = 1:2
        text(g - 0.15, Y(g,1), sprintf('%.1f', Y(g,1)), 'HorizontalAlignment', 'center', ...
             'VerticalAlignment', 'bottom', 'Color', ink);
        text(g + 0.15, Y(g,2), sprintf('%.1f', Y(g,2)), 'HorizontalAlignment', 'center', ...
             'VerticalAlignment', 'bottom', 'Color', ink);
    end
    if q == 1
        L6 = ref.CAEP6;  L8 = ref.CAEP8;
        plot([0.5 2.5], [L6 L6], '-', 'Color', ink, 'LineWidth', 1);
        plot([0.5 2.5], [L8 L8], '--', 'Color', ink, 'LineWidth', 1);
        text(2.5, L6, sprintf(' CAEP/6 %.1f', L6), 'Color', ink, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
        text(2.5, L8, sprintf(' CAEP/8 %.1f', L8), 'Color', ink, 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
        ylim([0 1.15*L6]);
    end
    d1 = 100*(Y(2,1)/Y(1,1) - 1);  d2 = 100*(Y(2,2)/Y(1,2) - 1);
    title(sprintf('LTO %s: DAC %+.0f %% (model), %+.0f %% (ICAO)', ttl{q}, d1, d2), 'FontWeight', 'normal');
    ylim([0 1.2*max([Y(:); ylim()'])]);
    if q == 2, legend({'model','ICAO databank'}, 'Location', 'northwest', 'Box', 'off'); end
end
save_fig(f, outdir, 'fig5_LTO_DpFoo');

%% 6. performance: fuel, efficiency, pressure, thrust
f = figure('Position', [50 50 1250 680], 'Color', 'w');
lbl = [modes, {'Cruise'}];  n = numel(S);
panels = { 'Wf',     1,    'fuel flow W_f [kg/s]';
           'TSFC',   1,    'TSFC [g/(kN s)]';
           'eta_c',  -100, 'combustion inefficiency 1-\eta_c [%]';
           'dP0',    100,  'combustor total-pressure loss \DeltaP_0/P_3 [%]';
           'P4',     1e-6, 'combustor exit total pressure P_4 [MPa]';
           'eta_th', 100,  'core thermal efficiency [%]' };
for q = 1:size(panels, 1)
    subplot(2, 3, q);
    fq = panels{q,1};  sc = panels{q,2};
    a = [S.(fq)];  b = [D.(fq)];
    if sc < 0, a = (1 - a)*abs(sc); b = (1 - b)*abs(sc); else, a = a*sc; b = b*sc; end
    if strcmp(fq, 'eta_c')
        set(gca, 'YScale', 'log'); ylim([1e-3 10]);
        a = max(a, 1.1e-3); b = max(b, 1.1e-3);
    end
    gbar([a' b'], {cS, cD});
    set(gca, 'XTick', 1:n, 'XTickLabel', lbl); box off; grid on; set(gca, 'GridAlpha', 0.15);
    title(panels{q,3}, 'FontWeight', 'normal');
    if q == 1, legend({'SAC','DAC'}, 'Location', 'northwest', 'Box', 'off'); end
end
save_fig(f, outdir, 'fig6_performance');

%% 7. thrust: breakdown at required thrust, and thrust at equal fuel flow
f = figure('Position', [50 50 1150 400], 'Color', 'w');
subplot(1, 2, 1);
Y = [[S.Fg_core]' [S.Fg_bp]' [D.Fg_core]' [D.Fg_bp]']/1e3;
gbar(Y, {cS, tint(cS), cD, tint(cD)});
set(gca, 'XTick', 1:n, 'XTickLabel', lbl); box off; grid on; set(gca, 'GridAlpha', 0.15);
ylabel('gross thrust [kN]');
legend({'SAC core','SAC bypass','DAC core','DAC bypass'}, 'Location', 'northwest', 'Box', 'off');
title('gross thrust split at the required net thrust', 'FontWeight', 'normal');
subplot(1, 2, 2);
dF = 100*(res.DAC.F_atSACfuel./[S.F] - 1);
gbar(dF', {cD});
set(gca, 'XTick', 1:n, 'XTickLabel', lbl); box off; grid on; set(gca, 'GridAlpha', 0.15);
ylabel('DAC thrust change [%]');
for k = 1:n
    text(k, dF(k), sprintf('%+.2f %%', dF(k)), 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', ifelse(dF(k) >= 0, 'bottom', 'top'), 'Color', ink);
end
title('DAC net thrust at the SAC fuel flow (same engine)', 'FontWeight', 'normal');
save_fig(f, outdir, 'fig7_thrust');

%% 8. combustor exit temperature profiles (pattern factor)
f = figure('Position', [50 50 1000 380], 'Color', 'w');
for c = 1:2
    k = [2 4];  k = k(c);
    subplot(1, 2, c); hold on;
    for t = 1:2
        T = pick(t);  cfg = res.(T).cfg;  R = res.(T).R{k};
        col = ifelse(t == 1, cS, cD);
        j0 = find(cfg.exitRows & ~cfg.solid(end,:), 1);  y0 = (j0 - 1)*cfg.dyg;
        plot(R.Tprofile, (cfg.yc - y0)/cfg.Hexit, '-', 'Color', col, 'LineWidth', 2);
    end
    plot([1 1]*S(k).T4, [0 1], ':', 'Color', ink);
    xlabel('combustor exit temperature [K]'); ylabel('exit annulus height (0 inner, 1 outer)');
    ylim([0 1]);
    legend({sprintf('SAC  PF %.2f', S(k).PF), sprintf('DAC  PF %.2f', D(k).PF), 'mean T_4'}, ...
           'Location', 'best', 'Box', 'off');
    title(sprintf('exit profile, %s', ops(k).name), 'FontWeight', 'normal'); box off; grid on;
    set(gca, 'GridAlpha', 0.15);
end
save_fig(f, outdir, 'fig8_exit_profiles');

%% 9. summary: DAC relative to SAC
f = figure('Position', [50 50 900 470], 'Color', 'w');
c = 5;
names = {'LTO NOx (Dp/Foo)','LTO CO (Dp/Foo)','LTO HC (Dp/Foo)','Take-off EI NOx', ...
         'Cruise NOx (g/h)','Fuel burnt per LTO','Cruise TSFC','Take-off \DeltaP_0/P_3', ...
         'Take-off exit P_4','Take-off pattern factor'};
m = [pct(res.DAC.lto.DpFoo_NOx, res.SAC.lto.DpFoo_NOx), pct(res.DAC.lto.DpFoo_CO, res.SAC.lto.DpFoo_CO), ...
     pct(res.DAC.lto.DpFoo_HC, res.SAC.lto.DpFoo_HC), pct(D(4).EI_NOx, S(4).EI_NOx), ...
     pct(D(c).NOx_gs, S(c).NOx_gs), pct(res.DAC.lto.fuel_LTO, res.SAC.lto.fuel_LTO), ...
     pct(D(c).TSFC, S(c).TSFC), pct(D(4).dP0, S(4).dP0), pct(D(4).P4, S(4).P4), pct(D(4).PF, S(4).PF)];
r = [pct(ref.DAC.DpFoo_NOx, ref.SAC.DpFoo_NOx), pct(ref.DAC.DpFoo_CO, ref.SAC.DpFoo_CO), ...
     pct(ref.DAC.DpFoo_HC, ref.SAC.DpFoo_HC), pct(ref.DAC.EI_NOx(4), ref.SAC.EI_NOx(4)), ...
     NaN, pct(ref.DAC.fuel_LTO, ref.SAC.fuel_LTO), NaN, NaN, NaN, NaN];
y = numel(m):-1:1;
hold on;
plot([0 0], [0.4 numel(m)+0.6], '-', 'Color', ink);
for i = 1:numel(m)
    v = max(min(m(i), 150), -150);
    patch([0 v v 0], y(i) + [-0.17 -0.17 0.17 0.17], cD, 'EdgeColor', 'none');
    text(v, y(i), sprintf('  %+.1f %%  ', m(i)), 'Color', ink, 'HorizontalAlignment', ifelse(v >= 0, 'left', 'right'));
    if ~isnan(r(i))
        plot(max(min(r(i), 150), -150), y(i), 'kd', 'MarkerFaceColor', tint(cD), 'MarkerSize', 7);
    end
end
set(gca, 'YTick', fliplr(y), 'YTickLabel', fliplr(names), 'YLim', [0.4 numel(m)+0.6]);
xlabel('DAC relative to SAC [%]   (bars: model, diamonds: ICAO databank)');
title('Dual (DAC) vs single (SAC) fuel-inlet combustor, same CFM56-5B4 engine', 'FontWeight', 'normal');
grid on; set(gca, 'GridAlpha', 0.15); box off;
xl = [min([m r -10]), max([m r 10])];  xl = max(min(xl, 150), -150);
xlim(xl + [-0.35 0.35]*diff(xl));
save_fig(f, outdir, 'fig9_summary');
end

%% ---------------------------------------------------------------- helpers
function T = pick(t)
if t == 1, T = 'SAC'; else, T = 'DAC'; end
end

function p = pct(a, b)
p = 100*(a - b)/b;
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
end

function gbar(Y, cols, pergroup)
% grouped bars with explicit colours (MATLAB/Octave portable)
if nargin < 3, pergroup = false; end
[ng, ns] = size(Y);
w = 0.8/ns;
hold on;
for s = 1:ns
    for g = 1:ng
        if pergroup, c = cols{s}(g,:); else, c = cols{s}; end
        x0 = g - 0.4 + (s-1)*w + 0.06*w;
        v = Y(g,s);
        if strcmp(get(gca, 'YScale'), 'log'), b0 = 1e-3; else, b0 = 0; end
        h = patch([x0 x0+0.88*w x0+0.88*w x0], [b0 b0 v v], c, 'EdgeColor', 'none');
        if g == 1, set(h, 'HandleVisibility', 'on'); else, set(h, 'HandleVisibility', 'off'); end
    end
end
xlim([0.4 ng+0.6]);
end

function draw_inlets(cfg, light)
% liner walls (cfg.walls polylines) and air/fuel slots
if nargin < 2, light = false; end
wc = [0.2 0.2 0.2]; if light, wc = [0.85 0.85 0.85]; end
for w = 1:numel(cfg.walls)
    p = cfg.walls{w}*1e3;
    plot(p(1,:), p(2,:), '-', 'Color', wc, 'LineWidth', 2);
end
dx = cfg.dxg*1e3; dy = cfg.dyg*1e3; o = 1.2;
if isfield(cfg, 'casing') && cfg.casing          % openings of the full module
    F = {cfg.fW, cfg.fS, cfg.fN};
    for t = 1:3
        f = F{t};  f = f(f(:,end) >= 100 & f(:,3) > 0, :);
        for r = 1:size(f,1)
            i = f(r,1); j = f(r,2);
            if cfg.hole_stage{f(r,end)-100}, c = [0.20 0.65 0.95]; else, c = [0.10 0.70 0.45]; end
            switch t
                case 1, plot([i-1 i-1]*dx, [j-1 j]*dy, '-', 'Color', c, 'LineWidth', 3);
                case 2, plot([i-1 i]*dx, [j-1 j-1]*dy, '-', 'Color', c, 'LineWidth', 3);
                case 3, plot([i-1 i]*dx, [j j]*dy, '-', 'Color', c, 'LineWidth', 3);
            end
        end
    end
end
for k = 1:numel(cfg.inlets)
    s = cfg.inlets(k);
    [i, j] = ind2sub([cfg.Nx cfg.Ny], s.cells);
    if ~isempty(strfind(s.name, 'Film')), c = [0.55 0.55 0.55];
    elseif s.fueled, c = [0.85 0.15 0.15];
    elseif ~isempty(s.stage), c = [0.20 0.65 0.95];
    else, c = [0.10 0.70 0.45]; end
    switch s.wall
        case 'W', x = (min(i)-1)*dx - o; plot([x x], [min(j)-1 max(j)]*dy, '-', 'Color', c, 'LineWidth', 4);
        case 'S', y = (min(j)-1)*dy - o; plot([min(i)-1 max(i)]*dx, [y y], '-', 'Color', c, 'LineWidth', 4);
        case 'N', y = max(j)*dy + o;     plot([min(i)-1 max(i)]*dx, [y y], '-', 'Color', c, 'LineWidth', 4);
    end
    if ~light && s.wall == 'W' && ~isempty(strfind(s.name, 'spray'))
        text((min(i)-1)*dx + 2, mean(j - 0.5)*dy, ['\leftarrow ' strrep(s.name, ' spray core', ' fuel')], ...
             'HorizontalAlignment', 'left', 'Color', [0.70 0.10 0.10], 'FontSize', 8);
    end
end
end

function showfield(cfg, F, clim, cmap)
% field image with wall cells in grey (works in MATLAB and Octave)
n = size(cmap, 1);  lo = clim(1) - (clim(2) - clim(1))/(n - 1);
F = min(max(F, clim(1)), clim(2));  F(cfg.solid) = lo;
imagesc(cfg.xc*1e3, cfg.yc*1e3, F'); axis xy equal tight; hold on;
colormap(gca, [0.80 0.80 0.80; cmap]);  caxis([lo clim(2)]);
end

function c = ramp_heat(n)
% perceptually ordered dark-to-light heat ramp (inferno-like)
a = [0 0 4; 40 11 84; 101 21 110; 159 42 99; 212 72 66; 245 125 21; 250 193 39; 252 255 164]/255;
c = interp1(linspace(0, 1, size(a,1)), a, linspace(0, 1, n));
end

function c = ramp_blue(n)
% single-hue sequential ramp, light to dark blue
a = [247 251 255; 198 219 239; 107 174 214; 33 113 181; 8 48 107]/255;
c = interp1(linspace(0, 1, size(a,1)), a, linspace(0, 1, n));
end

function save_fig(f, outdir, name)
set(f, 'PaperPositionMode', 'auto');
if exist('OCTAVE_VERSION', 'builtin'), dev = '-dpngcairo'; else, dev = '-dpng'; end
print(f, fullfile(outdir, [name '.png']), dev, '-r150');
end
