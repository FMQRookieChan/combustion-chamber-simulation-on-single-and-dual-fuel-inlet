function cfg = casing_geometry(cfg)
%CASING_GEOMETRY  Full combustor module in an axial-radial plane: diffuser,
%   dump/plenum, outer and inner annulus, flame tube with dome, swirlers and
%   fuel nozzle(s), liner holes, converging exit to the HPT nozzle, and
%   annulus bleeds. The layout follows the aero-engine combustor computed in
%   von der Bank et al., CEAS-2007-135 (INTELLECT D.M.), Figs. 15-16:
%   diffuser from the compressor at the left, dump into the plenum, flame
%   tube with a swirler injector in the dome, primary and dilution jets fed
%   from the outer and inner annuli, converging exit to the turbine, inner
%   air bleed. For the DAC the flame tube carries two stacked domes - pilot
%   OUTER, main INNER - separated by a splitter, as in the CFM56 DAC
%   sections, and the flame tube is shorter.
%
%   Called by combustor_config for types 'SAC' and 'DAC'.
%
%   Air flow through each opening (swirler, film slot, primary/dilution hole)
%   is set from the design air split, as in a 1-D flow-network model of the
%   liner (CEAS-2007-135 Fig. 3). Each opening REMOVES its air from the
%   annulus/plenum side of the wall (suction faces) and INJECTS it into the
%   flame tube on the other side (injection faces, swirlers at +/-45 deg),
%   so mass is conserved and the CFD resolves the diffuser, dump, annulus
%   and flame-tube flow around the openings. The total-pressure loss is
%     (compressor exit -> annulus, CFD) + (orifice drop 0.5*Vj^2, liner jet
%     velocity Vj from the effective open area) + (flame tube -> turbine
%     inlet, CFD).
%   A pressure-driven split was tried first (holes cut through the walls);
%   in 2-D with a constant eddy viscosity the small holes are dominated by
%   viscous losses and the split could not be controlled.
%
%   Dimensions are per unit circumference (2-D), representative of a
%   CFM56-5B combustor module scaled to the cycle airflow: compressor-exit
%   channel 20 mm (about 135 m/s, Mach 0.24 at take-off), pre-diffuser
%   area ratio 1.8,
%   turbine-nozzle (exit) height 56 mm, total liner effective open width
%   20 mm (liner jet velocity ~120 m/s, liner dP/P3 ~3 % at take-off).
%   The fuel-nozzle stem crossing the outer annulus (Fig. 15) is a discrete
%   3-D object and is not represented in the 2-D plane.

dx = cfg.dx;
cfg.casing = true;
cfg.dP_diffuser = 0;             % diffuser and dump are inside the CFD now
cfg.L = 0.270;  cfg.H = 0.125;   % domain [m]
h_in = 0.020;  h_out = 0.036;  x_de = 0.055;  yd = 0.060;   % pre-diffuser (AR 1.8)
cfg.Aeff_total = h_in;           % velocity scale = compressor-exit velocity
Wt = 0.020;                      % total liner effective open width [m]
tw = 0.002;                      % liner wall thickness
td = 0.006;                      % dome thickness
bleed = 0.12;                    % HPT cooling air (engine_data.bleed)

switch cfg.type
    case 'SAC'
        cfg.name = 'Single annular combustor (one dome, one fuel nozzle)';
        xd = 0.080;
        outer = [xd 0.270; 0.100 0.108];
        inner = [xd 0.150 0.270; 0.020 0.026 0.050];
        % swirl cup: axis y, nozzle-body height hb, swirler passage height wp
        % (premix = false: fuel sprayed from the nozzle tip; the SAC dome runs
        %  rich, "rich burning" in the CFM56 SAC/DAC comparison)
        cups  = struct('name', {'Dome'}, 'y', {0.060}, 'hb', {0.006}, 'wp', {0.008}, ...
                       'split', {0.28}, 'stage', {'dome'}, 'fuel', {0.03}, 'premix', {false});
        % name, wall, x, design split (fraction of the liner air)
        holes = { 'Film outer',      'outer', xd+td+0.004, 0.09
                  'Film inner',      'inner', xd+td+0.004, 0.09
                  'Primary outer',   'outer', 0.125,       0.12
                  'Primary inner',   'inner', 0.125,       0.12
                  'Dilution outer',  'outer', 0.195,       0.15
                  'Dilution inner',  'inner', 0.195,       0.15 };
        cb = [];
        cfg.stages = {'dome'};
    case {'DAC', 'DAC-SPRAY'}
        cfg.name = 'Double annular combustor (outer pilot dome, inner main dome)';
        xd = 0.115;                                  % shorter flame tube
        outer = [xd 0.270; 0.114 0.108];
        inner = [xd 0.180 0.270; 0.012 0.022 0.050];
        cups  = struct('name', {'Pilot dome (outer)', 'Main dome (inner)'}, ...
                       'y', {0.094, 0.043}, 'hb', {0.005, 0.007}, 'wp', {0.006, 0.009}, ...
                       'split', {0.16, 0.44}, 'stage', {'pilot', 'main'}, ...
                       'fuel', {0.015, 0.015}, 'premix', {false, true});
        % pilot: spray nozzle (stable diffusion flame); main: fuel mixed with
        % the main swirler air before burning ("lean burning" DAC)
        if isfield(cfg, 'geo') && isfield(cfg.geo, 'pilot_frac')
            % air split study: total dome air (60 % of liner air) shared
            % between the upper (pilot) and lower (main) inlet
            Sd = cups(1).split + cups(2).split;  f = cfg.geo.pilot_frac;
            cups(1).split = Sd*f;  cups(2).split = Sd*(1 - f);
            cfg.name = sprintf('DAC, pilot:main dome air %.0f:%.0f', 100*Sd*f, 100*Sd*(1-f));
        end
        if strcmp(cfg.type, 'DAC-SPRAY')     % sensitivity: main also a spray
            cups(2).premix = false;
            cfg.name = 'Double annular combustor, spray main stage (sensitivity)';
        end
        holes = { 'Film outer',      'outer', xd+td+0.004, 0.08
                  'Film inner',      'inner', xd+td+0.004, 0.08
                  'Dilution outer',  'outer', 0.185,       0.12
                  'Dilution inner',  'inner', 0.185,       0.12 };
        cb = [xd+td, xd+td+0.030, 0.074];            % splitter between domes
        cfg.stages = {'pilot', 'main'};
        cfg.y_split = cb(3);                         % pilot zone above, main zone below
end
nozzle_air = sum([cups.fuel]);   % atomiser air (fraction of compressor flow)

% ---- grid
cfg.Nx = round(cfg.L/dx);  cfg.Ny = round(cfg.H/dx);
cfg.dxg = cfg.L/cfg.Nx;    cfg.dyg = cfg.H/cfg.Ny;
xc = ((1:cfg.Nx) - 0.5)*cfg.dxg;  yc = ((1:cfg.Ny) - 0.5)*cfg.dyg;
cfg.xc = xc; cfg.yc = yc;
[X, Y] = ndgrid(xc, yc);
yo = @(x) interp1(outer(1,:), outer(2,:), x, 'linear', 'extrap');
yi = @(x) interp1(inner(1,:), inner(2,:), x, 'linear', 'extrap');

% ---- walls
yt = @(x) yd + 0.5*(h_in + (h_out - h_in)*x/x_de);   % diffuser walls
yb = @(x) yd - 0.5*(h_in + (h_out - h_in)*x/x_de);
casing = (X < x_de & (Y > yt(X) | Y < yb(X))) | ...           % diffuser block
         (Y < 0.030*(X - 0.120)/0.150 & X > 0.120);           % inner casing
rw = max(tw/2, 0.75*dx);                       % at least one cell per column
wO = near_line(X, Y, outer, rw);
wI = near_line(X, Y, inner, rw);
dome = X >= xd & X <= xd + td & Y >= yi(xd) - tw/2 & Y <= yo(xd) + tw/2;
solid = casing | wO | wI | dome;
for c = 1:numel(cups)                               % fuel-nozzle bodies
    solid = solid | (X >= xd - 0.004 & X <= xd + td + 0.003 & abs(Y - cups(c).y) <= cups(c).hb/2);
end
if ~isempty(cb)                                     % splitter between domes
    solid = solid | (X >= cb(1) - 0.001 & X <= cb(2) & abs(Y - cb(3)) <= 0.001);
end
fl = ~solid;
cfg.solid = solid;
cfg.inside = fl & X > xd + td & Y < yo(X) - tw/2 & Y > yi(X) + tw/2;
ex = cfg.inside(end, :);  bl = fl(end, :) & ~ex;

% ---- flows (nondimensional, velocity / compressor-exit velocity)
Qd    = h_in;                                    % compressor-exit flow
Qliner = (1 - bleed)*Qd;                         % flame-tube exit flow
Qholes = Qliner - nozzle_air*Qd;                 % air through the openings
cfg.Uj_eff = Qholes/Wt;                          % liner jet velocity / U_in
fW = zeros(0,5); fS = zeros(0,4); fN = zeros(0,4); fEi = zeros(0,4);
inj = zeros(0,3); suc = zeros(0,3);              % [i j q] for the loss model
names = {};  stage = {};  dsplit = [];
h = cfg.dyg;
% external inflow: compressor exit, atomiser air with the fuel at each nozzle
in = {};
in{end+1} = mk('Compressor exit', 'W', yd, 1.0, '', h_in, false, 0);
for c = 1:numel(cups)
    u = cups(c);
    in{end+1} = mk([u.name ' fuel nozzle'], 'W', u.y, u.fuel, u.stage, 0.002, true, xd + td + 0.003); %#ok<AGROW>
end
cfg.inlets = [in{:}];
for k = 1:numel(cfg.inlets)
    s = cfg.inlets(k);
    jj = rows_at(yc, s.pos, s.span, h);
    ii = arrayfun(@(j) find(fl(:, j)' & xc > s.xf, 1, 'first'), jj);
    U = s.split*Qd/(numel(jj)*h);
    fW = [fW; ii(:) jj(:) U*ones(numel(jj),1) zeros(numel(jj),1) k*ones(numel(jj),1)]; %#ok<AGROW>
    lin = sub2ind([cfg.Nx cfg.Ny], ii(:), jj(:))';
    cfg.inlets(k).cells = lin;  cfg.inlets(k).U = U;
    if s.fueled, cfg.inlets(k).fuelcells = lin; end
end
cfg.Qin = sum(fW(:,3))*h;
% swirlers: suction on the upstream dome face, injection at +/-45 deg on
% the downstream face, over the passage height wp on each side of the nozzle
id = 100;
for c = 1:numel(cups)
    u = cups(c);
    for sgn = [-1 1]
        id = id + 1;
        names{end+1} = sprintf('%s swirler (%s)', u.name, ifelse(sgn > 0, 'out', 'in')); %#ok<AGROW>
        stage{end+1} = u.stage;  dsplit(end+1) = u.split/2;                         %#ok<AGROW>
        q  = u.split/2*Qholes;
        jj = rows_at(yc, u.y + sgn*(u.hb/2 + u.wp/2), u.wp, h);
        ii = arrayfun(@(j) find(fl(:, j)' & xc > xd, 1, 'first'), jj);      % downstream
        ie = arrayfun(@(j) find(fl(:, j)' & xc < xd, 1, 'last'), jj);       % upstream
        U = q/(numel(jj)*h);
        fW  = [fW;  ii(:) jj(:) U*ones(numel(jj),1) sgn*U*tand(45)*ones(numel(jj),1) id*ones(numel(jj),1)]; %#ok<AGROW>
        fEi = [fEi; ie(:) jj(:) U*ones(numel(jj),1) id*ones(numel(jj),1)];                                %#ok<AGROW>
        inj = [inj; ii(:) jj(:) U*h*ones(numel(jj),1)];  suc = [suc; ie(:) jj(:) U*h*ones(numel(jj),1)];   %#ok<AGROW>
        if u.premix                          % stage fuel also carried by the swirler air
            kn = c + 1;                      % this cup's fuel-nozzle inlet
            cfg.inlets(kn).fuelcells = [cfg.inlets(kn).fuelcells, sub2ind([cfg.Nx cfg.Ny], ii(:), jj(:))'];
        end
    end
end
% liner holes: n = round(effective width / dx) faces, jet velocity Vj
for k = 1:size(holes, 1)
    id = id + 1;
    names{end+1} = holes{k,1};  stage{end+1} = '';  dsplit(end+1) = holes{k,4}; %#ok<AGROW>
    q  = holes{k,4}*Qholes;
    n  = max(1, round(holes{k,4}*Wt/cfg.dxg));
    [~, i0] = min(abs(xc - holes{k,3}));  ii = i0 - floor((n-1)/2) + (0:n-1);
    U = q/(n*cfg.dxg);
    if strcmp(holes{k,2}, 'outer'), wall = wO; else, wall = wI; end
    for i = ii
        jw = find(wall(i,:) & ~casing(i,:));
        jlo = min(jw) - 1;  jhi = max(jw) + 1;
        if strcmp(holes{k,2}, 'outer')       % flame tube below, annulus above
            fN = [fN; i jlo U id];  fS = [fS; i jhi -U id];                   %#ok<AGROW>
            inj = [inj; i jlo U*cfg.dxg];  suc = [suc; i jhi U*cfg.dxg];      %#ok<AGROW>
        else                                 % flame tube above, annulus below
            fS = [fS; i jhi U id];  fN = [fN; i jlo -U id];                   %#ok<AGROW>
            inj = [inj; i jhi U*cfg.dxg];  suc = [suc; i jlo U*cfg.dxg];      %#ok<AGROW>
        end
        assert(fl(i,jlo) && fl(i,jhi), 'hole %s not on a single wall', holes{k,1});
    end
end
cfg.fW = fW;  cfg.fS = fS;  cfg.fN = fN;  cfg.fEi = fEi;
cfg.inj = inj;  cfg.suc = suc;
cfg.hole_names = names;  cfg.hole_stage = stage;  cfg.hole_design = dsplit;
cfg.hole_split = dsplit*Qholes/Qliner;           % fraction of flame-tube flow
% exit rows (flame tube) and bleed rows (annuli) on the east boundary:
% bleed = HPT cooling air, so the flame-tube flow equals the cycle's W_comb
cfg.exitRows = ex;
cfg.fE = [find(bl)' ((cfg.Qin - Qliner)/(nnz(bl)*h))*ones(nnz(bl),1)];
cfg.Qbleed = sum(cfg.fE(:,2))*h;
cfg.Qliner = Qliner;
cfg.Hexit = nnz(ex)*h;
cfg.bleed_frac = bleed;
cfg.xd = xd;  cfg.td = td;
cfg.walls = {};
end

function jj = rows_at(yc, y, span, h)
nc = max(1, round(span/h));
[~, j0] = min(abs(yc - y));
jj = j0 - floor((nc-1)/2) + (0:nc-1);
end

function m = near_line(X, Y, P, r)
% cells whose centre lies within r of the polyline P (2 x n)
m = false(size(X));
for k = 1:size(P,2)-1
    a = P(:,k); b = P(:,k+1); d = b - a; L2 = sum(d.^2);
    t = ((X - a(1))*d(1) + (Y - a(2))*d(2))/L2;  t = min(max(t, 0), 1);
    m = m | ((X - a(1) - t*d(1)).^2 + (Y - a(2) - t*d(2)).^2 <= r^2);
end
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
end

function s = mk(name, wall, pos, split, stage, span, fueled, xf)
s = struct('name',name,'wall',wall,'pos',pos,'split',split,'stage',stage, ...
           'angle',0,'span',span,'fueled',fueled,'xf',xf, ...
           'cells',[],'fuelcells',[],'width',0,'U',0);
end
