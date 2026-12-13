function plot_fuel_split_fields(outdir)
%PLOT_FUEL_SPLIT_FIELDS  Diagrams of the DAC at take-off (max power) for the
%   pilot/main fuel splits computed by run_fuel_split_fields.
%   fig12_fuel_split_fields.png : rows = fuel split, columns = local
%       equivalence ratio (where the fuel goes), temperature, NO
%   fig13_fuel_flow_diagram.png : baseline 30:70 module with streamlines,
%       the fuel and air entering each inlet, and the fuel-air field
if nargin < 1
    here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
    outdir = fullfile(here, 'results');
end
d = dir(fullfile(outdir, 'fuelfield_*.mat'));
assert(~isempty(d), 'run run_fuel_split_fields first');
for q = 1:numel(d)
    s = load(fullfile(outdir, d(q).name));
    if q == 1, A = s.F; else, A(q) = s.F; end %#ok<AGROW>
end
[~, o] = sort([A.fp], 'descend');  A = A(o);  n = numel(A);
cfg = combustor_config('DAC', 1.25e-3);
noz = nozzles(cfg);
ink = [0.25 0.25 0.25];  cP = [235 104 52]/255;  cM = [120 70 200]/255;
xl = [cfg.xd*1e3 - 8, cfg.L*1e3];  yl = [8 cfg.H*1e3 - 4];
noMax = max(arrayfun(@(a) max(1e6*a.NO(~cfg.solid)), A));

%% fig12: fields for every split
f = figure('Position', [20 20 1350 260*n + 90], 'Color', 'w');
cols = {'local equivalence ratio \phi (fuel distribution)', 'temperature [K]', 'NO [ppm mass]'};
h = 0.86/n;
for q = 1:n
    a = A(q);  P = a.P;
    Wp = P.stage.pilot*P.Wf;  Wm = P.stage.main*P.Wf;
    for c = 1:3
        axes('Position', [0.05 + (c-1)*0.315, 0.97 - q*h + 0.012, 0.27, h - 0.035]);
        switch c
            case 1
                showfield(cfg, a.phi, [0 2], ramp_blue(128));
                ph = a.phi;  ph(cfg.solid) = 0;
                contour(cfg.xc*1e3, cfg.yc*1e3, ph', [1 1], '--', 'LineColor', [0.9 0.2 0.1], 'LineWidth', 1);
                fuel_arrows(noz, Wp, Wm, P.Wf, cP, cM);
                t = sprintf('%.0f:%.0f   upper %.3f / lower %.3f kg/s', 100*a.fp, 100*(1-a.fp), Wp, Wm);
            case 2
                showfield(cfg, a.T, [700 2600], ramp_heat(128));
                t = sprintf('T_{max} %.0f K, T4 %.0f K, PF %.2f, P4 %.3f MPa', P.Tmax, P.T4, P.PF, P.P4/1e6);
            case 3
                showfield(cfg, 1e6*a.NO, [0 noMax], ramp_heat(128));
                t = sprintf('EI NOx %.1f, CO %.2f g/kg;  F %.1f kN', P.EI_NOx, P.EI_CO, P.F/1e3);
        end
        xlim(xl); ylim(yl);  set(gca, 'FontSize', 7, 'TickLength', [0 0]);
        if q < n, set(gca, 'XTickLabel', []); else, xlabel('x [mm]'); end
        if c > 1, set(gca, 'YTickLabel', []); else, ylabel('y [mm]'); end
        title(t, 'FontWeight', 'normal', 'FontSize', 8);
        if q == 1
            text(mean(xl), yl(2) + 0.45*diff(yl), cols{c}, 'HorizontalAlignment', 'center', ...
                 'FontWeight', 'bold', 'FontSize', 9);
        end
        if q == n
            ax = gca;  p = get(ax, 'Position');
            cb = colorbar('southoutside');  set(cb, 'FontSize', 7);
            set(ax, 'Position', p);  set(cb, 'Position', [p(1) 0.035 p(3) 0.008]);
        end
    end
end
caption('DAC at take-off (100 % thrust); one fuel split per row; upper dome = pilot, lower dome = main; red dashed = stoichiometric; arrows = fuel per inlet', ink);
save_fig(f, outdir, 'fig12_fuel_split_fields');

%% fig13: fuel- and air-flow diagram, baseline 30:70
ib = find(abs([A.fp] - 0.30) < 1e-6, 1);  if isempty(ib), ib = ceil(n/2); end
a = A(ib);  P = a.P;
flow = coldflow_ns2d(cfg, struct('verbose', false));
f = figure('Position', [20 20 1350 720], 'Color', 'w');
axes('Position', [0.06 0.10 0.80 0.80]);
showfield(cfg, a.phi, [0 2], ramp_blue(128));
xe = linspace(0, cfg.L, cfg.Nx+1)*1e3;  ye = linspace(0, cfg.H, cfg.Ny+1)*1e3;
contour(xe, ye, flow.psi', 30, 'LineColor', [1 1 1]*0.35, 'LineWidth', 0.5);
ph = a.phi;  ph(cfg.solid) = 0;
contour(cfg.xc*1e3, cfg.yc*1e3, ph', [1 1], '--', 'LineColor', [0.9 0.2 0.1], 'LineWidth', 1.2);
Wp = P.stage.pilot*P.Wf;  Wm = P.stage.main*P.Wf;
fuel_arrows(noz, Wp, Wm, P.Wf, cP, cM, true);
% air split labels (fraction of flame-tube air, CFD)
hs = flow.hole_split;  st = cfg.hole_stage;
ap = sum(hs(strcmp(st, 'pilot')));  am = sum(hs(strcmp(st, 'main')));
Wl = P.W_comb;
text(noz.pilot(1) - 40, noz.pilot(2) + 14, sprintf('pilot dome air %.0f %%  (%.1f kg/s)', 100*ap, ap*Wl), ...
     'Color', ink, 'FontSize', 9, 'HorizontalAlignment', 'right');
text(noz.main(1) - 40, noz.main(2) - 14, sprintf('main dome air %.0f %%  (%.1f kg/s)', 100*am, am*Wl), ...
     'Color', ink, 'FontSize', 9, 'HorizontalAlignment', 'right');
tl = {'compressor air', sprintf('%.1f kg/s, %.0f K', P.W_core, P.T3), sprintf('P3 %.3f MPa', P.P3/1e6)};
for r = 1:3, text(3, 68 - 4.5*r, tl{r}, 'Color', ink, 'FontSize', 9); end
tl = {'to turbine', sprintf('%.1f kg/s', P.W_comb + P.Wf), sprintf('T4 %.0f K', P.T4), sprintf('P4 %.3f MPa', P.P4/1e6)};
for r = 1:4, text(cfg.L*1e3 - 3, 72 - 4.5*r, tl{r}, 'Color', ink, 'FontSize', 9, 'HorizontalAlignment', 'right'); end
xlim([0 cfg.L*1e3]);  ylim([0 cfg.H*1e3]);
xlabel('axial distance x [mm]');  ylabel('radial y [mm]');
cb = colorbar;  set(cb, 'Position', [0.89 0.15 0.012 0.7]);  ylabel(cb, 'local equivalence ratio \phi');
title(sprintf(['DAC take-off fuel and air flow, pilot:main fuel 30:70 - total fuel %.3f kg/s ', ...
     '(upper %.3f, lower %.3f), \\phi_{pilot} %.2f, \\phi_{main} %.2f'], P.Wf, Wp, Wm, ...
     P.phi_dome.pilot, P.phi_dome.main), 'FontWeight', 'normal');
caption('grey lines: cold-flow streamlines; red dashed: stoichiometric contour; colour: fuel-air ratio carried by the flow from each nozzle', ink);
save_fig(f, outdir, 'fig13_fuel_flow_diagram');
end

function caption(str, ink)
axes('Position', [0 0 1 0.025], 'Visible', 'off');
text(0.5, 0.5, str, 'Units', 'normalized', 'HorizontalAlignment', 'center', 'Color', ink, 'FontSize', 8);
end

function noz = nozzles(cfg)
% axial/radial position [mm] of the pilot and main fuel nozzles
for k = 1:numel(cfg.inlets)
    s = cfg.inlets(k);
    if s.fueled && ~isempty(strfind(s.name, 'fuel nozzle'))
        [i, j] = ind2sub([cfg.Nx cfg.Ny], s.cells);
        noz.(s.stage) = [(min(i) - 1)*cfg.dxg*1e3, mean(j - 0.5)*cfg.dyg*1e3];
    end
end
end

function fuel_arrows(noz, Wp, Wm, Wf, cP, cM, big)
if nargin < 7, big = false; end
L = 22 + 8*big;  fs = 7 + 2*big;
lw = @(w) 0.8 + 5*w/Wf;
xy = {noz.pilot, noz.main};  W = [Wp Wm];  c = {cP, cM};  nm = {'upper', 'lower'};
for k = 1:2
    p = xy{k};
    plot([p(1) - L, p(1)], [p(2) p(2)], '-', 'Color', c{k}, 'LineWidth', lw(W(k)));
    plot(p(1), p(2), '>', 'Color', c{k}, 'MarkerFaceColor', c{k}, 'MarkerSize', 4 + 2*big);
    text(p(1) - L - 1, p(2), sprintf('%s %.0f %%', nm{k}, 100*W(k)/Wf), 'Color', c{k}, ...
         'HorizontalAlignment', 'right', 'FontSize', fs, 'FontWeight', 'bold');
end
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

function save_fig(f, outdir, name)
set(f, 'PaperPositionMode', 'auto');
if exist('OCTAVE_VERSION', 'builtin'), dev = '-dpngcairo'; else, dev = '-dpng'; end
print(f, fullfile(outdir, [name '.png']), dev, '-r130');
end
