function cfg = combustor_config(type, dx, geo)
%COMBUSTOR_CONFIG  2-D axial-radial slice of the combustor liner.
%
%   FULL COMBUSTOR MODULE (used by run_comparison; see casing_geometry.m):
%   cfg = combustor_config('SAC')      diffuser + casing + single annular
%                                      flame tube (CEAS-2007-135 Figs. 15-16)
%   cfg = combustor_config('DAC')      same casing, double annular flame tube:
%                                      outer pilot dome, inner main dome
%   cfg = combustor_config('DAC', dx, struct('pilot_frac', f)) DAC with the
%                                      pilot (upper) share f of the dome air
%                                      (default 16/60 = 0.267; see run_split_study)
%   cfg = combustor_config('DAC-SPRAY') same, main-stage fuel sprayed from the
%                                      nozzle tip instead of premixed (sensitivity)
%   FLAME-TUBE-ONLY SLOT MODELS (earlier versions, kept for reference):
%   cfg = combustor_config('SAC-LINER')   single annular liner, prescribed slots
%   cfg = combustor_config('DAC-PATENT')  US Patent 4,194,358 (Stenger, GE,
%                                      1980): pilot INNER, main OUTER
%   cfg = combustor_config('DAC-CFM')  outer pilot / inner main liner
%
%   x = axial, y = radial (0 = innermost point of the liner, H = outer
%   liner). Cells inside cfg.solid are walls / outside the liner, so curved
%   liners, staggered domes and a centerbody can be represented.
%
%   Air enters through 2-D slots on any fluid-cell face that borders a wall:
%     'W'  faces looking upstream (dome faces, centerbody lip), axial flow,
%          optionally swirled by +/-theta (the swirl-cup jets)
%     'S'  faces on the inner liner (flow radially outward)
%     'N'  faces on the outer liner (flow radially inward)
%   A swirl cup (carburettor) in a 2-D slice is two angled swirler jets
%   around a small axial core that carries the fuel spray; this creates the
%   central recirculation zone that holds the flame.
%   All slots are fed from the same annulus, so they see the same liner
%   pressure drop and jet velocity Vj; each slot's share of the air is set by
%   its effective open area, Aeff_k = split_k * Aeff_total. Swirl-cup air
%   leaves over the physical cup width (lower velocity than Vj); liner holes
%   leave at Vj unless a physical width (span) is given (film louvres).
%
%   ---- DAC geometry from US 4,194,358 (FIG. 1), scaled ----
%   Proportions measured from FIG. 1 in a frame aligned with the straight
%   outer liner 14, in units of the dome height H (outer liner to inner
%   dome corner):
%     liner length, pilot dome face to exit (along outer liner)  0.81 H
%     main (outer) dome face 26 staggered downstream by           0.24 H
%     centerbody 35 at radius                                      0.57 H,
%       lip extends to                                             0.28 H
%     inner liner 16: straight to 0.21 H, curves outward by 0.38 H
%       up to 0.75 H, then straight to the exit
%     exit (turbine-nozzle) height                                0.61 H
%     main carburettor 28 centred at 0.80 H, pilot carburettor 31 at 0.27 H
%   H is set so the exit height equals the SAC exit height (80 mm): both
%   combustors feed the same HPT nozzle. This gives H = 131 mm, L = 106 mm.
%   Patent features kept: main stage outer, straight and short (low NOx
%   residence time), its axis parallel to the outer liner; pilot stage
%   inner, longer, its axis intersecting the curved inner liner (long idle
%   residence time, low CO/HC); centerbody slots 40 blowing air rearward
%   along the common boundary; liner air only through cooling apertures 24
%   (no dilution row); the main stage takes most of the air ("considerably
%   lower airflow capacity" for the pilot carburettor 31).
%   The carburettors are identical apart from airflow (patent), so both
%   inject fuel at the cup centre. Not specified by the patent and assumed
%   here: the air split and the number and position of cooling louvres.

if nargin < 2, dx = 1.25e-3; end
cfg.type       = upper(type);
cfg.dx         = dx;
cfg.r_mean     = 0.30;      % mean liner radius [m] -> per-circumference flow
cfg.Aeff_total = 19e-3;     % total effective liner open width [m per m circumference]
                            % (sets liner dP/P3 ~3.4 % at take-off, typical value)
cfg.dP_diffuser = 0.015;    % pre-diffuser + dump loss, fraction of P3 (same hardware)
cfg.swirl_deg  = 45;        % swirl-cone half angle seen in the 2-D slice
solidfun = @(x, y) false(size(x));
walls = {};
cfg.casing = false;
if any(strcmp(cfg.type, {'SAC', 'DAC', 'DAC-SPRAY'}))
    if nargin >= 3 && ~isempty(geo), cfg.geo = geo; end   % geometry options
    cfg = casing_geometry(cfg);
    return
end

in = {};
switch cfg.type
    case 'SAC-LINER'
        cfg.name = 'CFM56-5B SAC (single annular, single fuel inlet)';
        cfg.L = 0.210;  cfg.H = 0.080;
        in = [in, cup('Dome', 0.040, 0.025, 0.28, 'dome', 'core')];
        in{end+1} = mk('Film inner',     'W', 0,     0.09);
        in{end+1} = mk('Film outer',     'W', -1,    0.09);
        in{end+1} = mk('Primary inner',  'S', 0.045, 0.12);
        in{end+1} = mk('Primary outer',  'N', 0.045, 0.12);
        in{end+1} = mk('Dilution inner', 'S', 0.120, 0.15);
        in{end+1} = mk('Dilution outer', 'N', 0.120, 0.15);
        cfg.stages = {'dome'};
        walls = {[0 cfg.L; 0 0], [0 cfg.L; cfg.H cfg.H], [0 0; 0 cfg.H]};

    case 'DAC-PATENT'
        cfg.name = 'Double annular combustor, US 4,194,358 (inner pilot, outer main)';
        H = 0.080/0.61;                       % 0.131 m
        cfg.H = H;  cfg.L = 0.81*H;           % 0.106 m
        xm  = 0.24*H;                         % main dome face (staggered)
        ycb = 0.57*H;  tcb = 0.06*H;          % centerbody radius, thickness
        xcb = 0.28*H;                         % centerbody lip end
        x1 = 0.21*H;  x2 = 0.75*H;  dyl = 0.38*H;   % inner liner curve
        tt  = @(x) min(max((x - x1)/(x2 - x1), 0), 1);
        yin = @(x) dyl*tt(x).^2.*(3 - 2*tt(x));      % smooth S-shaped rise
        yb  = ycb - tcb/2;                    % bottom of centerbody / main block
        solidfun = @(x, y) (y < yin(x)) | ...                       % inner liner
                           (x < xm & y > yb) | ...                  % upstream of main dome
                           (x < xcb & y > yb & y < yb + tcb);       % centerbody lip
        % carburettors 28 (main, outer dome, axis along the outer liner) and
        % 31 (pilot, inner dome): "identical ... except for considerably
        % lower airflow capacity" -> same central fuel nozzle for both
        in = [in, cup('Main dome (outer)',  0.80*H, 0.32*H, 0.44, 'main',  'core')];
        in = [in, cup('Pilot dome (inner)', 0.27*H, 0.30*H, 0.22, 'pilot', 'core')];
        in{end+1} = mk('Centerbody slots',   'W', ycb,  0.06, '', 0, tcb);
        in{end+1} = mk('Film outer',         'W', -1,   0.07);
        in{end+1} = mk('Film inner',         'W', 0,    0.07);
        in{end+1} = mk('Inner louvre 1',     'S', 0.40*H, 0.05, '', 0, 0.05*H);
        in{end+1} = mk('Inner louvre 2',     'S', 0.62*H, 0.05, '', 0, 0.05*H);
        in{end+1} = mk('Outer louvre',       'N', 0.55*H, 0.04, '', 0, 0.05*H);
        cfg.stages = {'pilot','main'};
        xl = linspace(0, cfg.L, 200);
        walls = {[0 cfg.L; H H], [xl; yin(xl)], [0 0; 0 yb], [xm xm; yb + tcb H], ...
                 [0 xcb xcb xm; yb yb yb+tcb yb+tcb]};

    case 'DAC-CFM'
        cfg.name = 'CFM56-5B DAC stand-in (outer pilot, inner main)';
        cfg.L = 0.140;  cfg.H = 0.110;
        in = [in, cup('Main dome (inner)',  0.031, 0.032, 0.44, 'main',  'all')];
        in = [in, cup('Pilot dome (outer)', 0.085, 0.020, 0.16, 'pilot', 'core')];
        in{end+1} = mk('Film inner',     'W', 0,     0.08);
        in{end+1} = mk('Film outer',     'W', -1,    0.08);
        in{end+1} = mk('Dilution inner', 'S', 0.080, 0.12);
        in{end+1} = mk('Dilution outer', 'N', 0.080, 0.12);
        cfg.stages = {'pilot','main'};
        walls = {[0 cfg.L; 0 0], [0 cfg.L; cfg.H cfg.H], [0 0; 0 cfg.H]};
    otherwise
        error('Unknown combustor type %s (SAC, DAC, SAC-LINER, DAC-PATENT, DAC-CFM)', type);
end
cfg.inlets = [in{:}];
cfg.walls  = walls;
assert(abs(sum([cfg.inlets.split]) - 1) < 1e-9, 'air splits must sum to 1');

% ---- grid and walls
cfg.Nx = round(cfg.L/dx);  cfg.Ny = round(cfg.H/dx);
cfg.dxg = cfg.L/cfg.Nx;    cfg.dyg = cfg.H/cfg.Ny;
xc = ((1:cfg.Nx) - 0.5)*cfg.dxg;  yc = ((1:cfg.Ny) - 0.5)*cfg.dyg;
cfg.xc = xc; cfg.yc = yc;
[XC, YC] = ndgrid(xc, yc);
cfg.solid = solidfun(XC, YC);
fl = ~cfg.solid;
assert(all(fl(end,:) | cfg.solid(end,:)) && any(fl(end,:)), 'no open exit');
cfg.Hexit = sum(fl(end,:))*cfg.dyg;           % exit (turbine nozzle) height

% first/last fluid cell of every row (for 'W') and column (for 'S','N')
iW = zeros(1, cfg.Ny);  jS = zeros(1, cfg.Nx);  jN = zeros(1, cfg.Nx);
for j = 1:cfg.Ny, k = find(fl(:,j), 1, 'first'); if ~isempty(k), iW(j) = k; end, end
for i = 1:cfg.Nx
    k = find(fl(i,:), 1, 'first'); if ~isempty(k), jS(i) = k; end
    k = find(fl(i,:), 1, 'last');  if ~isempty(k), jN(i) = k; end
end

% ---- map slots onto wall faces. Velocities are nondimensional (scale Vj)
% and chosen so that each slot carries exactly its design air split.
% Face lists:  fW = [i j Un Vt k],  fS = [i j Un k],  fN = [i j Un k]
% (i,j) = fluid cell that receives the air, Un = inflow velocity normal to
% the face, Vt = tangential (swirl) velocity, k = slot number.
fW = zeros(0,5); fS = zeros(0,4); fN = zeros(0,4);
used = false(cfg.Nx, cfg.Ny, 3);
for k = 1:numel(cfg.inlets)
    s = cfg.inlets(k);
    if s.wall == 'W', h = cfg.dyg; c = yc; ok = iW > 0; else, h = cfg.dxg; c = xc; ok = jS > 0; end
    cand = find(ok);
    if s.span > 0, nc = max(1, round(s.span/h));             % physical width
    else,          nc = max(1, round(s.split*cfg.Aeff_total/h)); end   % effective width
    if s.pos == 0,    idx = cand(1:nc);                       % against inner wall
    elseif s.pos < 0, idx = cand(end-nc+1:end);               % against outer wall
    else
        [~, i0] = min(abs(c(cand) - s.pos));
        idx = cand(min(max(i0 - floor((nc-1)/2) + (0:nc-1), 1), numel(cand)));
        idx = unique(idx);
    end
    U = s.split*cfg.Aeff_total/(numel(idx)*h);                % normal velocity
    switch s.wall
        case 'W'
            ii = iW(idx);  jj = idx;  w = 1;
            fW = [fW; ii(:) jj(:) U*ones(numel(idx),1) U*tand(s.angle)*ones(numel(idx),1) k*ones(numel(idx),1)];
        case 'S'
            ii = idx;  jj = jS(idx);  w = 2;
            fS = [fS; ii(:) jj(:) U*ones(numel(idx),1) k*ones(numel(idx),1)];
        case 'N'
            ii = idx;  jj = jN(idx);  w = 3;
            fN = [fN; ii(:) jj(:) U*ones(numel(idx),1) k*ones(numel(idx),1)];
    end
    lin = sub2ind([cfg.Nx cfg.Ny], ii(:), jj(:));
    lin3 = lin + (w-1)*cfg.Nx*cfg.Ny;
    assert(~any(used(lin3)), 'overlapping slots: %s', s.name);
    used(lin3) = true;
    cfg.inlets(k).cells = lin(:)';
    cfg.inlets(k).width = s.split*cfg.Aeff_total;
    cfg.inlets(k).U = U;
    if s.fueled, cfg.inlets(k).fuelcells = lin(:)'; end
end
cfg.fW = fW;  cfg.fS = fS;  cfg.fN = fN;
cfg.fE = zeros(0,2);  cfg.exitRows = fl(end,:);  cfg.inside = fl;
cfg.Qin = sum(fW(:,3))*cfg.dyg + sum(fS(:,3))*cfg.dxg + sum(fN(:,3))*cfg.dxg;
end

function c = cup(name, yc, width, split, stage, fuelmode)
% swirl cup: [inner swirler jet][lip][core spray][lip][outer swirler jet]
% core (atomising) air = 10 % of the cup air; jets share the rest.
% fuelmode 'core': all stage fuel in the spray core; 'all': spread over cup.
th = 45;                       % cone half angle (see cfg.swirl_deg)
wj = 0.30*width; wc = 0.16*width;
yj = 0.5*width - 0.5*wj;       % jet centre offset from cup axis
allf = strcmp(fuelmode, 'all');
c = { mk([name ' swirler (in)'],  'W', yc - yj, 0.45*split, stage, -th, wj, allf), ...
      mk([name ' spray core'],    'W', yc,      0.10*split, stage,   0, wc, true), ...
      mk([name ' swirler (out)'], 'W', yc + yj, 0.45*split, stage,  th, wj, allf) };
end

function s = mk(name, wall, pos, split, stage, angle, span, fueled)
if nargin < 5, stage = ''; end
if nargin < 6, angle = 0;  end
if nargin < 7, span = 0;   end
if nargin < 8, fueled = false; end
s = struct('name',name,'wall',wall,'pos',pos,'split',split,'stage',stage, ...
           'angle',angle,'span',span,'fueled',fueled, ...
           'cells',[],'fuelcells',[],'width',0,'U',0);
end
