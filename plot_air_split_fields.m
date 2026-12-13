function plot_air_split_fields(outdir)
%PLOT_AIR_SPLIT_FIELDS  Flow diagrams of the DAC at take-off (max power) for
%   the upper (pilot) / lower (main) dome AIR splits computed by
%   run_air_split_fields.
%   fig14_air_split_flow.png : rows = air split; columns = air flow (speed
%       and streamlines, with the air entering each dome), fuel-air ratio,
%       temperature
if nargin < 1
    here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
    outdir = fullfile(here, 'results');
end
d = dir(fullfile(outdir, 'airfield_*.mat'));
assert(~isempty(d), 'run run_air_split_fields first');
for q = 1:numel(d)
    s = load(fullfile(outdir, d(q).name));
    if q == 1, A = s.F; else, A(q) = s.F; end %#ok<AGROW>
end
[~, o] = sort([A.frac]);  A = A(o);  n = numel(A);
ink = [0.25 0.25 0.25];  cP = [235 104 52]/255;  cM = [120 70 200]/255;
f = figure('Position', [20 20 1400 245*n + 90], 'Color', 'w');
h = 0.87/n;
cols = {'air flow: speed [m/s] and streamlines', 'local equivalence ratio \phi', 'temperature [K]'};
for q = 1:n
    a = A(q);  P = a.P;
    cfg = combustor_config('DAC', 1.25e-3, struct('pilot_frac', a.frac));
    noz = nozzles(cfg);
    ap = sum(a.hole_split(strcmp(a.hole_stage, 'pilot')));
    am = sum(a.hole_split(strcmp(a.hole_stage, 'main')));
    Wl = P.W_comb;
    for c = 1:3
        axes('Position', [0.04 + (c-1)*0.325, 0.955 - q*h + 0.010, 0.29, h - 0.035]);
        switch c
            case 1
                sp = sqrt(a.uc.^2 + a.vc.^2)*a.Vj;
                showfield(cfg, sp, [0 160], ramp_blue(128));
                xe = linspace(0, cfg.L, cfg.Nx+1)*1e3;  ye = linspace(0, cfg.H, cfg.Ny+1)*1e3;
                contour(xe, ye, a.psi', 26, 'LineColor', [1 1 1]*0.2, 'LineWidth', 0.4);
                air_arrows(noz, ap, am, Wl, cP, cM);
                t = sprintf('upper:lower air %.0f:%.0f  (%.1f / %.1f kg/s)', 100*ap, 100*am, ap*Wl, am*Wl);
            case 2
                showfield(cfg, a.phi, [0 2], ramp_blue(128));
                ph = a.phi;  ph(cfg.solid) = 0;
                contour(cfg.xc*1e3, cfg.yc*1e3, ph', [1 1], '--', 'LineColor', [0.9 0.2 0.1], 'LineWidth', 1);
                t = sprintf('\\phi_{pilot} %.2f, \\phi_{main} %.2f;  EI NOx %.1f, CO %.2f g/kg', ...
                            P.phi_dome.pilot, P.phi_dome.main, P.EI_NOx, P.EI_CO);
            case 3
                showfield(cfg, a.T, [700 2900], ramp_heat(128));
                t = sprintf('T_{max} %.0f K, PF %.2f, P4 %.3f MPa, \\DeltaP_0 %.2f %%', ...
                            P.Tmax, P.PF, P.P4/1e6, 100*P.dP0);
        end
        xlim([0 cfg.L*1e3]);  ylim([0 cfg.H*1e3]);
        set(gca, 'FontSize', 7, 'TickLength', [0 0]);
        if q < n, set(gca, 'XTickLabel', []); else, xlabel('x [mm]'); end
        if c > 1, set(gca, 'YTickLabel', []); else, ylabel('y [mm]'); end
        title(t, 'FontWeight', 'normal', 'FontSize', 8);
        if q == 1
            text(cfg.L*500, cfg.H*1e3*1.45, cols{c}, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9);
        end
        if q == n
            ax = gca;  p = get(ax, 'Position');
            cb = colorbar('southoutside');  set(cb, 'FontSize', 7);
            set(ax, 'Position', p);  set(cb, 'Position', [p(1) 0.03 p(3) 0.008]);
        end
    end
end
caption(sprintf(['DAC at take-off (fuel %.3f kg/s, pilot:main fuel 30:70); one upper:lower dome air split per row ', ...
    '(%% of flame-tube air %.1f kg/s); red dashed = stoichiometric'], A(1).P.Wf, A(1).P.W_comb), ink);
set(f, 'PaperPositionMode', 'auto');
if exist('OCTAVE_VERSION', 'builtin'), dev = '-dpngcairo'; else, dev = '-dpng'; end
print(f, fullfile(outdir, 'fig14_air_split_flow.png'), dev, '-r130');
end

function noz = nozzles(cfg)
for k = 1:numel(cfg.inlets)
    s = cfg.inlets(k);
    if s.fueled && ~isempty(strfind(s.name, 'fuel nozzle'))
        [i, j] = ind2sub([cfg.Nx cfg.Ny], s.cells);
        noz.(s.stage) = [(min(i) - 1)*cfg.dxg*1e3, mean(j - 0.5)*cfg.dyg*1e3];
    end
end
end

function air_arrows(noz, ap, am, Wl, cP, cM)
xy = {noz.pilot, noz.main};  a = [ap am];  c = {cP, cM};
for k = 1:2
    p = xy{k};  x1 = p(1) - 6;  x0 = x1 - 30;
    plot([x0 x1], [p(2) p(2)], '-', 'Color', c{k}, 'LineWidth', 0.8 + 10*a(k));
    plot(x1, p(2), '>', 'Color', c{k}, 'MarkerFaceColor', c{k}, 'MarkerSize', 4);
    text(x0 - 1, p(2), sprintf('%.1f kg/s', a(k)*Wl), 'Color', c{k}, ...
         'HorizontalAlignment', 'right', 'FontSize', 7, 'FontWeight', 'bold');
end
end

function caption(str, ink)
axes('Position', [0 0 1 0.02], 'Visible', 'off');
text(0.5, 0.5, str, 'Units', 'normalized', 'HorizontalAlignment', 'center', 'Color', ink, 'FontSize', 8);
end

function showfield(cfg, F, clim, cmap)
n = size(cmap, 1);  lo = clim(1) - (clim(2) - clim(1))/(n - 1);
F = min(max(F, clim(1)), clim(2));  F(cfg.solid) = lo;
imagesc(cfg.xc*1e3, cfg.yc*1e3, F'); axis xy equal tight; hold on;
colormap(gca, [0.80 0.80 0.80; cmap]);  caxis([lo clim(2)]);
end

function c = ramp_heat(n)
a = [0 0 4; 40 11 84; 101 21 110; 159 42 99; 212 72 66; 245 125 21; 250 193 39; 252 255 164]/255;
c = interp1(linspace(0, 1, size(a,1)), a, linspace(0, 1, n));
end

function c = ramp_blue(n)
a = [247 251 255; 198 219 239; 107 174 214; 33 113 181; 8 48 107]/255;
c = interp1(linspace(0, 1, size(a,1)), a, linspace(0, 1, n));
end
