function flow = coldflow_ns2d(cfg, opts)
%COLDFLOW_NS2D  2-D incompressible Navier-Stokes solution of the liner flow.
%
%   Staggered (MAC) grid, explicit momentum with donor-cell/central blended
%   convection (Griebel et al., "Numerical Simulation in Fluid Dynamics"),
%   Chorin projection with a sparse Cholesky-factorised pressure Poisson
%   equation. Turbulence: constant eddy viscosity nu_t = Cnu*Vj*Hexit
%   (Hexit = exit annulus height, identical for both combustors)
%   (Re_t = 1/Cnu), i.e. Reynolds-number-independent turbulent flow, so the
%   nondimensional solution (velocity scale Vj = liner jet velocity) is
%   valid at every power setting and is solved once per geometry.
%
%   Outputs (nondimensional, velocity / Vj):
%     flow.ue  (Nx+1)xNy   x-velocity on vertical faces
%     flow.vn  Nx x(Ny+1)  y-velocity on horizontal faces
%     flow.uc, flow.vc     cell-centred velocity
%     flow.S               strain-rate magnitude |S| (1/s per unit Vj)
%     flow.p               kinematic pressure (per unit Vj^2)
%     flow.Kstatic         static drop from annulus to liner exit, in rho*Vj^2
%     flow.nu              eddy viscosity / Vj  [m]
%     flow.div             max discrete divergence (check)
%   Walls inside the domain (cfg.solid: curved liner, staggered dome,
%   centerbody) are handled by face classification (open / normal / ghost),
%   so the same solver runs any 2-D liner shape on the Cartesian grid.

if nargin < 2, opts = struct(); end
Cnu    = getf(opts, 'Cnu', 0.003);
nmax   = getf(opts, 'nmax', 20000);
tol    = getf(opts, 'tol', 2e-3);
verbose= getf(opts, 'verbose', true);

Nx = cfg.Nx; Ny = cfg.Ny; dx = cfg.dxg; dy = cfg.dyg;
nu = Cnu*cfg.Hexit;                  % (Vj = 1); length scale = exit annulus
                                     % height, the same for every combustor

U = zeros(Nx+2, Ny+2);  V = zeros(Nx+2, Ny+2);   % Griebel layout with ghosts
% eddy viscosity field: flame-tube value everywhere, reduced in the narrow
% diffuser/annulus passages of the full-module (casing) geometry, whose
% turbulence length scale is a few mm rather than the exit height
nuC = nu*ones(Nx+2, Ny+2);
if isfield(cfg, 'casing') && cfg.casing
    sc = getf(opts, 'nu_passages', 0.2)*ones(Nx, Ny);  sc(cfg.inside) = 1;
    nuC(2:Nx+1, 2:Ny+1) = nu*sc;
end
nuU = 0.5*(nuC(ii0(Nx),:) + nuC(ii0(Nx)+1,:));  nuU = nuU(2:Nx, 2:Ny+1);
nuV = 0.5*(nuC(:,1:Ny+1) + nuC(:,2:Ny+2));      nuV = nuV(2:Nx+1, 2:Ny);
B = bc_setup(cfg);                   % face types, inlet values, Poisson matrix
[R, flag, Pm] = chol(B.Lap);
if flag ~= 0, error('Poisson matrix not SPD'); end
psolve = @(b) Pm*(R\(R'\(Pm'*b)));

ii = 2:Nx; jj = 2:Ny+1;          % interior u nodes
iv = 2:Nx+1; jv = 2:Ny;          % interior v nodes
t = 0; n = 0; res = inf;
navg = 0; Usum = 0*U; Vsum = 0*V; Psum = zeros(Nx,Ny);
P = zeros(Nx+2, Ny+2);
avg_start = round(0.7*nmax);
while n < nmax
    n = n + 1;
    [U, V] = apply_bc(U, V, B, cfg);
    umax = max(abs(U(:))) + 1e-12; vmax = max(abs(V(:))) + 1e-12;
    dt = 0.35*min([0.5/(nu*(1/dx^2 + 1/dy^2)), dx/umax, dy/vmax]);
    gam = min(1, max(0.3, 1.2*max(umax*dt/dx, vmax*dt/dy)));

    % --- tentative velocities F, G (only open faces are updated)
    F = U; G = V;
    Uc = U(ii,jj); Ue = U(ii+1,jj); Uw = U(ii-1,jj); Un = U(ii,jj+1); Us = U(ii,jj-1);
    lap = (Ue - 2*Uc + Uw)/dx^2 + (Un - 2*Uc + Us)/dy^2;
    du2dx = ((Uc+Ue).^2 - (Uw+Uc).^2)/(4*dx) + ...
            gam*(abs(Uc+Ue).*(Uc-Ue) - abs(Uw+Uc).*(Uw-Uc))/(4*dx);
    Vn_ = V(ii,jj) + V(ii+1,jj);  Vs_ = V(ii,jj-1) + V(ii+1,jj-1);
    duvdy = (Vn_.*(Uc+Un) - Vs_.*(Us+Uc))/(4*dy) + ...
            gam*(abs(Vn_).*(Uc-Un) - abs(Vs_).*(Us-Uc))/(4*dy);
    F(ii,jj) = Uc + dt*(nuU.*lap - du2dx - duvdy);

    Vc = V(iv,jv); Ve = V(iv+1,jv); Vw = V(iv-1,jv); Vn = V(iv,jv+1); Vs = V(iv,jv-1);
    lap = (Ve - 2*Vc + Vw)/dx^2 + (Vn - 2*Vc + Vs)/dy^2;
    dv2dy = ((Vc+Vn).^2 - (Vs+Vc).^2)/(4*dy) + ...
            gam*(abs(Vc+Vn).*(Vc-Vn) - abs(Vs+Vc).*(Vs-Vc))/(4*dy);
    Ue_ = U(iv,jv) + U(iv,jv+1);  Uw_ = U(iv-1,jv) + U(iv-1,jv+1);
    duvdx = (Ue_.*(Vc+Ve) - Uw_.*(Vw+Vc))/(4*dx) + ...
            gam*(abs(Ue_).*(Vc-Ve) - abs(Uw_).*(Vw-Vc))/(4*dx);
    G(iv,jv) = Vc + dt*(nuV.*lap - duvdx - dv2dy);
    F(~B.openU) = U(~B.openU);  G(~B.openV) = V(~B.openV);

    % --- pressure Poisson (fluid cells; walls are Neumann)
    rhs = ((F(2:Nx+1,2:Ny+1) - F(1:Nx,2:Ny+1))/dx + ...
           (G(2:Nx+1,2:Ny+1) - G(2:Nx+1,1:Ny))/dy)/dt;
    rhs(cfg.solid) = 0;
    p = psolve(-rhs(:));
    P(2:Nx+1,2:Ny+1) = reshape(p, Nx, Ny);

    % --- projection on open faces
    Uold = U;
    Ut = F;  Ut(ii,jj) = F(ii,jj) - dt/dx*(P(ii+1,jj) - P(ii,jj));
    Vt = G;  Vt(iv,jv) = G(iv,jv) - dt/dy*(P(iv,jv+1) - P(iv,jv));
    U(B.openU) = Ut(B.openU);  V(B.openV) = Vt(B.openV);
    t = t + dt;

    if mod(n, 200) == 0
        res = max(max(abs(U - Uold)))/dt*cfg.H;   % ~ relative change per flow time
        if verbose && mod(n, 2000) == 0
            fprintf('   NS step %6d  t*=%6.2f  residual %.2e\n', n, t/cfg.L, res);
        end
        if res < tol && n > 3000, break; end
    end
    if n >= avg_start
        navg = navg + 1; Usum = Usum + U; Vsum = Vsum + V;
        Psum = Psum + P(2:Nx+1,2:Ny+1);
    end
end
if navg > 0 && res >= tol          % unsteady: use the time average
    U = Usum/navg; V = Vsum/navg; Pc = Psum/navg;
    if verbose, fprintf('   NS not steady (res %.1e): time-averaged over %d steps\n', res, navg); end
else
    Pc = P(2:Nx+1,2:Ny+1);
end
[U, V] = apply_bc(U, V, B, cfg);
% final exact projection: makes the field discretely divergence-free
% (needed for conservative scalar transport in the reacting-flow solver)
div = (U(2:Nx+1,2:Ny+1) - U(1:Nx,2:Ny+1))/dx + (V(2:Nx+1,2:Ny+1) - V(2:Nx+1,1:Ny))/dy;
div(cfg.solid) = 0;
phi = zeros(Nx+2, Ny+2);  phi(2:Nx+1,2:Ny+1) = reshape(psolve(-div(:)), Nx, Ny);
Ut = U;  Ut(ii,jj) = U(ii,jj) - (phi(ii+1,jj) - phi(ii,jj))/dx;
Vt = V;  Vt(iv,jv) = V(iv,jv) - (phi(iv,jv+1) - phi(iv,jv))/dy;
U(B.openU) = Ut(B.openU);  V(B.openV) = Vt(B.openV);

ue = U(1:Nx+1, 2:Ny+1);  ue(B.ghostU(1:Nx+1, 2:Ny+1)) = 0;
vn = V(2:Nx+1, 1:Ny+1);  vn(B.ghostV(2:Nx+1, 1:Ny+1)) = 0;
flow.ue = ue;  flow.vn = vn;
flow.uc = 0.5*(ue(1:Nx,:) + ue(2:Nx+1,:));  flow.uc(cfg.solid) = 0;
flow.vc = 0.5*(vn(:,1:Ny) + vn(:,2:Ny+1));  flow.vc(cfg.solid) = 0;
ex = cfg.exitRows & ~cfg.solid(end,:);
flow.p  = Pc - Pc(end, find(ex, 1) + round(nnz(ex)/2) - 1);
flow.p(cfg.solid) = NaN;
flow.nu = nu; flow.Cnu = Cnu; flow.steps = n; flow.res = res;
div = (ue(2:end,:) - ue(1:end-1,:))/dx + (vn(:,2:end) - vn(:,1:end-1))/dy;
div(cfg.solid) = 0;
flow.div = max(abs(div(:)));

% strain-rate magnitude |S| = sqrt(2 Sij Sij)
[dudy, dudx] = grad2(flow.uc, dx, dy);
[dvdy, dvdx] = grad2(flow.vc, dx, dy);
flow.S = sqrt(2*dudx.^2 + 2*dvdy.^2 + (dudy + dvdx).^2);

% static pressure drop from the liner annulus to the liner exit:
%   orifice drop (annulus -> jet vena contracta) = Vj^2/2 by definition of Vj,
%   plus the static-pressure change inside the liner from the CFD
%   (inflow-weighted entry static pressure minus exit static pressure).
f = [cfg.fW(:,[1 2 3 5]); cfg.fS(:,[1 2 3 4]); cfg.fN(:,[1 2 3 4])];
h = [dy*ones(size(cfg.fW,1),1); dx*ones(size(cfg.fS,1)+size(cfg.fN,1),1)];
qo  = max(flow.ue(end,:),0).*ex;                 % flame-tube exit only
pe  = flow.p(end,:);  pe(isnan(pe)) = 0;
pout = sum(pe.*qo)/sum(qo);
uo2  = sum((flow.ue(end,:).^2 + flow.vc(end,:).^2).*qo)/sum(qo);
if isfield(cfg, 'casing') && cfg.casing
    % total-pressure loss compressor exit -> turbine inlet, in rho3*U_in^2:
    %   (P0 compressor exit - static at the opening inlets)   [CFD]
    % + 0.5*Vj^2 orifice drop at the liner jet velocity        [effective area]
    % + (static at the opening exits - P0 turbine inlet)       [CFD]
    k1 = f(:,4) == 1;
    lin = sub2ind([Nx Ny], f(k1,1), f(k1,2));
    w   = f(k1,3).*h(k1);
    p0in = sum((flow.p(lin) + 0.5*(f(k1,3).^2 + flow.vc(lin).^2)).*w)/sum(w);
    ps = flow.p(sub2ind([Nx Ny], cfg.suc(:,1), cfg.suc(:,2)));
    pj = flow.p(sub2ind([Nx Ny], cfg.inj(:,1), cfg.inj(:,2)));
    ps = sum(ps.*cfg.suc(:,3))/sum(cfg.suc(:,3));
    pj = sum(pj.*cfg.inj(:,3))/sum(cfg.inj(:,3));
    flow.K_diffuser = p0in - ps;                  % diffuser, dump, annulus
    flow.K_orifice  = 0.5*cfg.Uj_eff^2;           % liner openings
    flow.K_tube     = pj - (pout + 0.5*uo2);      % flame tube -> turbine inlet
    flow.Kliner  = flow.K_orifice + flow.K_tube;
    flow.Kmix    = flow.K_diffuser + flow.Kliner;
    flow.Kstatic = flow.Kmix + 0.5*uo2 - 0.5*mean(f(k1,3).^2);
    flow.hole_split = cfg.hole_split;
    flow.Qliner = sum(qo)*dy;
else
    pin = flow.p(sub2ind([Nx Ny], f(:,1), f(:,2)))';
    w   = (f(:,3).*h)';
    pin  = sum(pin.*w)/sum(w);
    flow.Kliner  = pin - pout;               % in-liner static drop / (rho Vj^2)
    flow.Kstatic = 0.5 + flow.Kliner;        % annulus -> exit static drop
    flow.Kmix    = flow.Kstatic - 0.5*uo2;   % annulus -> exit total-pressure loss
end
% stream function for plotting
flow.psi = [zeros(Nx+1,1), cumsum(flow.ue,2)*dy];
sp = true(Nx+2, Ny+2);  sp(2:Nx+1, 2:Ny+1) = cfg.solid;   % hide wall interiors
wallnode = sp(1:Nx+1,1:Ny+1) & sp(2:Nx+2,1:Ny+1) & sp(1:Nx+1,2:Ny+2) & sp(2:Nx+2,2:Ny+2);
flow.psi(wallnode) = NaN;
end

function B = bc_setup(cfg)
% Face classification on the ghost-layout arrays. Cells outside the domain
% (ghost ring) and cfg.solid cells are walls. For every face:
%   open  : both neighbours fluid        -> solved
%   normal: one fluid, one wall          -> prescribed normal velocity
%                                           (0, or the slot inflow)
%   ghost : both wall                    -> mirror of the adjacent open face
%                                           (no-slip; swirl at dome slots)
Nx = cfg.Nx; Ny = cfg.Ny; dx = cfg.dxg; dy = cfg.dyg;
Fl = false(Nx+2, Ny+2);  Fl(2:Nx+1, 2:Ny+1) = ~cfg.solid;
B.openU = false(Nx+2, Ny+2); B.normU = B.openU; B.ghostU = B.openU;
A1 = Fl(1:Nx+1,:); A2 = Fl(2:Nx+2,:);
B.openU(1:Nx+1,:)  = A1 & A2;
B.normU(1:Nx+1,:)  = xor(A1, A2);
B.ghostU(1:Nx+1,:) = ~A1 & ~A2;
B.normU(Nx+1,:) = false;                         % east boundary = outflow
B.outU = false(Nx+2, Ny+2);  B.outU(Nx+1, 2:Ny+1) = cfg.exitRows & ~cfg.solid(Nx,:);
B.bleedU = zeros(1, Ny+2);                       % prescribed bleed outflow
for r = 1:size(cfg.fE,1), B.bleedU(cfg.fE(r,1)+1) = cfg.fE(r,2); end
B.Qout = cfg.Qin - sum(cfg.fE(:,2))*dy;
B.openV = false(Nx+2, Ny+2); B.normV = B.openV; B.ghostV = B.openV;
C1 = Fl(:,1:Ny+1); C2 = Fl(:,2:Ny+2);
B.openV(:,1:Ny+1)  = C1 & C2;
B.normV(:,1:Ny+1)  = xor(C1, C2);
B.ghostV(:,1:Ny+1) = ~C1 & ~C2;
B.ghostV(Nx+2,:) = false;                        % outflow ghost column
% prescribed inflow on normal faces, swirl on ghost faces of dome slots
B.Ub = zeros(Nx+2, Ny+2);  B.Vb = B.Ub;  B.Vt = B.Ub;
for r = 1:size(cfg.fW,1)                         % west face of cell (i,j)
    i = cfg.fW(r,1); j = cfg.fW(r,2);
    B.Ub(i, j+1) = cfg.fW(r,3);
    B.Vt(i, j)   = B.Vt(i, j)   + 0.5*cfg.fW(r,4);
    B.Vt(i, j+1) = B.Vt(i, j+1) + 0.5*cfg.fW(r,4);
end
for r = 1:size(cfg.fS,1)                         % south face of cell (i,j)
    B.Vb(cfg.fS(r,1)+1, cfg.fS(r,2)) = cfg.fS(r,3);
end
for r = 1:size(cfg.fN,1)                         % north face of cell (i,j)
    B.Vb(cfg.fN(r,1)+1, cfg.fN(r,2)+1) = -cfg.fN(r,3);
end
if isfield(cfg, 'fEi')                           % east face of cell (i,j):
    for r = 1:size(cfg.fEi,1)                    % prescribed outflow (suction)
        B.Ub(cfg.fEi(r,1)+1, cfg.fEi(r,2)+1) = cfg.fEi(r,3);
    end
end
% ghost-face neighbours (index lists, vectorised in apply_bc)
[a, b] = find(B.ghostU);
up = b < Ny+2; up(up) = B.openU(sub2ind(size(Fl), a(up), b(up)+1));
dn = b > 1;    dn(dn) = B.openU(sub2ind(size(Fl), a(dn), b(dn)-1));
g  = sub2ind(size(Fl), a, b);
B.gU  = g(up | dn);
B.gUn1 = sub2ind(size(Fl), a(up|dn), b(up|dn) + up(up|dn) - dn(up|dn).*~up(up|dn));
B.gUw  = 1 + (up(up|dn) & dn(up|dn));            % both sides open: average
B.gUn2 = sub2ind(size(Fl), a(up|dn), max(b(up|dn) - 1, 1));
[a, b] = find(B.ghostV);
rt = a < Nx+2; rt(rt) = B.openV(sub2ind(size(Fl), a(rt)+1, b(rt)));
lf = a > 1;    lf(lf) = B.openV(sub2ind(size(Fl), a(lf)-1, b(lf)));
k  = rt | lf;
B.gV  = sub2ind(size(Fl), a(k), b(k));
B.gVn = sub2ind(size(Fl), a(k) + rt(k) - lf(k).*~rt(k), b(k));
% Poisson matrix: -Laplacian over open faces, wall cells decoupled
N = Nx*Ny; id = reshape(1:N, Nx, Ny); fl = ~cfg.solid;
oe = fl(1:Nx-1,:) & fl(2:Nx,:);  on = fl(:,1:Ny-1) & fl(:,2:Ny);
p1 = id(1:Nx-1,:); p2 = id(2:Nx,:); q1 = id(:,1:Ny-1); q2 = id(:,2:Ny);
I = [p1(oe); p2(oe); q1(on); q2(on)];  J = [p2(oe); p1(oe); q2(on); q1(on)];
S = [-ones(2*nnz(oe),1)/dx^2; -ones(2*nnz(on),1)/dy^2];
Lap = sparse(I, J, S, N, N);
d = -full(sum(Lap, 2));  d(~fl(:)) = 1;
Lap = Lap + spdiags(d, 0, N, N);
ex = cfg.exitRows & fl(end,:);
jp = find(ex, 1);  ip = id(Nx, jp + round(nnz(ex)/2) - 1);
Lap(ip, ip) = Lap(ip, ip) + 1/dx^2;              % pin the pressure level
% regions connected only through prescribed openings (casing model: plenum
% and annuli vs flame tube) need their own pressure level
lab = regions(fl);
for r = setdiff(unique(lab(lab > 0))', lab(ip))
    k = find(lab(:) == r, 1);
    Lap(k, k) = Lap(k, k) + 1/dx^2;
end
B.Lap = Lap;
B.Qin = cfg.Qin;
end

function i = ii0(Nx)
i = 1:Nx+1;
end

function lab = regions(fl)
% 4-connected regions of fluid cells (simple label propagation)
[nx, ny] = size(fl);
lab = zeros(nx, ny);  lab(fl) = find(fl);
while true
    old = lab;
    for d = 1:4
        switch d
            case 1, nb = [lab(2:end,:); zeros(1,ny)];
            case 2, nb = [zeros(1,ny); lab(1:end-1,:)];
            case 3, nb = [lab(:,2:end), zeros(nx,1)];
            case 4, nb = [zeros(nx,1), lab(:,1:end-1)];
        end
        lab(fl) = max(lab(fl), nb(fl));
    end
    if isequal(lab, old), break; end
end
end

function [U, V] = apply_bc(U, V, B, cfg)
Nx = cfg.Nx; dy = cfg.dyg;
U(B.normU) = B.Ub(B.normU);                      % walls and slot inflow
V(B.normV) = B.Vb(B.normV);
uo = max(U(Nx, :), 0).*B.outU(Nx+1, :);        % exit: zero gradient,
Qo = sum(uo)*dy;                                 % rescaled for mass balance
if Qo <= 1e-12, uo = B.outU(Nx+1,:)*B.Qout/(sum(B.outU(Nx+1,:))*dy); else, uo = uo*B.Qout/Qo; end
U(Nx+1, :) = uo + B.bleedU;                      % + prescribed annulus bleed
% no-slip mirrors (tangential velocity zero at walls)
U(B.gU) = -U(B.gUn1);
two = B.gUw == 2;  U(B.gU(two)) = -0.5*(U(B.gUn1(two)) + U(B.gUn2(two)));
V(B.gV) = 2*B.Vt(B.gV) - V(B.gVn);               % swirl at dome slots
V(Nx+2, :) = V(Nx+1, :);                         % outflow
end

function [fy, fx] = grad2(f, dx, dy)
fx = zeros(size(f)); fy = fx;
fx(2:end-1,:) = (f(3:end,:) - f(1:end-2,:))/(2*dx);
fx(1,:) = (f(2,:) - f(1,:))/dx;  fx(end,:) = (f(end,:) - f(end-1,:))/dx;
fy(:,2:end-1) = (f(:,3:end) - f(:,1:end-2))/(2*dy);
fy(:,1) = (f(:,2) - f(:,1))/dy;  fy(:,end) = (f(:,end) - f(:,end-1))/dy;
end

function v = getf(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end
