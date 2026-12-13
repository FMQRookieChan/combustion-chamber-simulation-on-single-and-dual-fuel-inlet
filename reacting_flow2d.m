function R = reacting_flow2d(cfg, flow, op, opts, R0)
%REACTING_FLOW2D  2-D steady reacting flow in the combustor liner.
%
%   Finite-volume transport of
%       Z    mixture fraction (fuel element mass fraction, conserved)
%       Yf   unburnt fuel  (C12H23)
%       Yco  carbon monoxide
%       Yno  nitric oxide
%   on the liner mass-flux field G = rho3*u_cold (divergence free) from the
%   Navier-Stokes solution. Using the mass flux (not the velocity) keeps mass
%   conserved and makes local residence time scale with the hot-gas density
%   rho(T), i.e. the cold-flow pattern is reused with heat-release dilatation.
%
%   Chemistry: Westbrook-Dryer two-step kerosene mechanism.
%     R1 fuel -> CO + H2O : Magnussen eddy-dissipation with product term
%        (mixing-controlled spray diffusion flame, anchored by hot products;
%        eps/k = 0.3|S|). opts.fuelchem = 'fr-edm' instead uses
%        min(Arrhenius, EDM). Adding a mean-temperature Arrhenius burnout
%        path (max or sum with the EDM) was tried and rejected: with mean-T
%        kinetics the steady problem becomes bistable and stays at whatever
%        state it starts from.
%     R2 CO + 1/2 O2 <-> CO2 : finite-rate WD forward rate relaxing to JANAF
%        equilibrium. This kinetic step sets low-power CO (quenching by
%        film/dilution air), which is the main low-power inefficiency.
%     NO : Zeldovich thermal NO, equilibrium O atoms, integrated over a
%        presumed beta-PDF of mixture fraction (variance equation solved).
%   Temperature follows from Z, Yf, Yco by energy conservation (adiabatic
%   liner, unity Lewis number): h(T) = h(T3) + (Z-Yf)*LHV - Yco*hCO.
%   Steady state is reached by implicit pseudo-transient iteration with
%   local time steps and Patankar-linearised (positive) sources.
%
%   op fields: T3 [K], P3 [Pa], Wair [kg/s per m circumference into liner],
%              Wfuel [kg/s per m], stage (struct of stage fuel fractions)

if nargin < 4 || isempty(opts), opts = struct(); end
if nargin < 5, R0 = []; end
nit   = getf(opts, 'nit', 1500);
CFL   = getf(opts, 'CFL', 4);
Cpdf  = getf(opts, 'Cpdf', 0.05);   % weight of PDF CO-oxidation (calibrated, SAC idle)
Cnox  = getf(opts, 'Cnox', 1.0);    % NOx multiplier (calibrated, SAC take-off)
Ceps  = getf(opts, 'Ceps', 0.3);    % floor of eps/k in units of Vj/Hexit
Sct   = getf(opts, 'Sct', 0.85);
Aedm  = getf(opts, 'Aedm', 4.0);
Bedm  = getf(opts, 'Bedm', 0.5);
fuelchem = getf(opts, 'fuelchem', 'edm');
verbose = getf(opts, 'verbose', true);

th = thermo(); W = th.W; K = th.kin;
Nx = cfg.Nx; Ny = cfg.Ny; dx = cfg.dxg; dy = cfg.dyg; N = Nx*Ny; Vol = dx*dy;
id = @(i,j) i + (j-1)*Nx;

Wair = 1/(th.YO2a/W.O2 + th.YN2a/W.N2);             % air molar mass
rho3 = op.P3*Wair/(th.Ru*op.T3);                     % air density at liner entry
Vj   = op.Wair/(rho3*cfg.Aeff_total);                % liner jet velocity [m/s]
mE   = rho3*Vj*flow.ue*dy;                           % kg/s per m depth
mN   = rho3*Vj*flow.vn*dx;
Gam  = rho3*flow.nu*Vj/Sct;                          % turbulent diffusivity rho*D_t
DE   = Gam*dy/dx; DN = Gam*dx/dy;
sol  = cfg.solid(:);  fl = ~sol;                     % wall cells (curved liner etc.)

% ---------- constant transport matrix M (upwind convection + diffusion)
I = []; J = []; S = [];
diagM = zeros(N,1);
% diffusion only across faces between two fluid cells; a slot face between
% a wall cell and a fluid cell carries pure convective inflow of air (the
% wall cell's scalar is held at zero)
[ii, jj] = ndgrid(1:Nx-1, 1:Ny);  P = id(ii,jj); E = id(ii+1,jj); m = mE(2:Nx,:);
D = DE*(fl(P(:)) & fl(E(:)));
diagM = diagM + accumarray(P(:), D + max(m(:),0), [N 1]) + accumarray(E(:), D + max(-m(:),0), [N 1]);
I = [I; P(:); E(:)]; J = [J; E(:); P(:)]; S = [S; -(D + max(-m(:),0)); -(D + max(m(:),0))];
[ii, jj] = ndgrid(1:Nx, 1:Ny-1);  P = id(ii,jj); Nn = id(ii,jj+1); m = mN(:,2:Ny);
D = DN*(fl(P(:)) & fl(Nn(:)));
diagM = diagM + accumarray(P(:), D + max(m(:),0), [N 1]) + accumarray(Nn(:), D + max(-m(:),0), [N 1]);
I = [I; P(:); Nn(:)]; J = [J; Nn(:); P(:)]; S = [S; -(D + max(-m(:),0)); -(D + max(m(:),0))];
% outlet (zero gradient)
Pe = id(Nx*ones(1,Ny), 1:Ny); diagM(Pe) = diagM(Pe) + mE(Nx+1,:)';
M = sparse(I, J, S, N, N) + spdiags(diagM, 0, N, N);
% wall cells: identity rows (all scalars stay zero there)
M = spdiags(double(fl), 0, N, N)*M + spdiags(double(sol), 0, N, N);
diagM(sol) = 1;

% ---------- inflow faces: b = Bin * phi_face
% (slot faces from combustor_config: receiving cell and mass flux)
fc = [id(cfg.fW(:,1), cfg.fW(:,2)); id(cfg.fS(:,1), cfg.fS(:,2)); ...
      id(cfg.fN(:,1), cfg.fN(:,2))]';
fm = rho3*Vj*[cfg.fW(:,3)*dy; cfg.fS(:,3)*dx; cfg.fN(:,3)*dx]';
nf = numel(fc);
Bin = sparse(fc, 1:nf, fm, N, nf);
% fuel per face: fuel of each stage is spread over its fuel cells in
% proportion to their inflow mass
Zface = zeros(1, nf);
isW = [true(1,size(cfg.fW,1)), false(1,size(cfg.fS,1)+size(cfg.fN,1))];
stg = fieldnames(op.stage);
for q = 1:numel(stg)
    fs = op.Wfuel*op.stage.(stg{q});
    if fs <= 0, continue; end
    cells = [];
    for k = 1:numel(cfg.inlets)
        if strcmp(cfg.inlets(k).stage, stg{q}), cells = [cells, cfg.inlets(k).fuelcells]; end
    end
    sel = ismember(fc, cells) & isW & fm > 0;
    Zface(sel) = fs/sum(fm(sel));
end
Zface = min(Zface, 1);

% ---------- mixture fraction (conserved scalar): one direct solve
Z = M \ (Bin*Zface');
Z = min(max(Z, 0), 1);

h3 = h_of_T(op.T3, th);
dM = diagM/CFL;                        % pseudo-transient coefficient

% ---------- initial state
if ~isempty(R0) && numel(R0.Yf) == N
    Yf = min(R0.Yf(:), Z); Yco = R0.Yco(:);
else                                   % fully burnt (ignited) initial field
    Yb  = min(Z, th.YO2a*(1-Z)/th.s1);
    O2r = th.YO2a*(1-Z) - th.s1*Yb;
    Xco = min(th.c1*Yb, O2r/th.sCO);
    Yf  = Z - Yb;  Yco = th.c1*Yb - Xco;
end

epsk = max(0.3*flow.S(:)*Vj, Ceps*Vj/cfg.Hexit);  % turbulence frequency eps/k

% ---------- mixture-fraction variance (needed by the PDF-averaged CO rate)
C0 = composition(Z, Yf, Yco, th, h3, op.P3);
Zv = zvariance(Z, M, Gam, C0.rho, epsk, Nx, Ny, dx, dy, Vol, sol);
% PDF-averaged CO-oxidation rate constant of the burnt mixture. In a spray
% flame CO is oxidised mainly in the hot, near-stoichiometric pockets; the
% mean temperature of a lean, mixed-out dome (idle) is far too low to
% represent that. k_pdf(Z,Zv) = integral k_b(z) P(z) dz, applied to the
% burnt fraction of the cell. Cpdf < 1 because burning parcels are not all
% at the adiabatic burnt state and the cooled liner walls quench CO (heat
% loss is not modelled); Cpdf is calibrated ONCE on the SAC idle CO.
[zt, kt] = co_table(op, th, h3);
kpdf = beta_pdf_mean(Z, Zv, zt, kt);
hist = zeros(nit, 4);
ex = cfg.exitRows(:) & ~cfg.solid(Nx,:)';          % flame-tube exit rows
outc = id(Nx*ones(1,Ny), 1:Ny)'; wo = max(mE(Nx+1,:)', 0).*ex; wo = wo/sum(wo);
for it = 1:nit
    C = composition(Z, Yf, Yco, th, h3, op.P3);
    % --- fuel oxidation R1
    Yp  = C.YH2O + Yco + C.YCO2;                     % combustion products
    wE  = Aedm*C.rho.*epsk.*min(min(Yf, C.YO2/th.s1), Bedm*Yp/(1+th.s1));
    if strcmpi(fuelchem, 'fr-edm')
        CF  = C.rho.*Yf/W.F;  CO2 = C.rho.*C.YO2/W.O2;
        wA  = W.F*1e6*K.A1*exp(-K.Ta1./C.T).*(1e-6*CF).^K.a1.*(1e-6*CO2).^K.b1;
        wE  = min(wA, wE);
    end
    kF  = min(wE./max(Yf, 1e-14), 1e7);
    Yf_old = Yf;
    A = M + spdiags(dM + kF*Vol, 0, N, N);
    Yf = A \ (Bin*Zface' + dM.*Yf);
    Yf = min(max(Yf, 0), Z);
    % --- CO oxidation / CO2 dissociation R2
    C   = composition(Z, Yf, Yco, th, h3, op.P3);
    CH2O = C.rho.*C.YH2O/W.H2O; CO2 = C.rho.*C.YO2/W.O2; CCO2 = C.rho.*C.YCO2/W.CO2;
    kCO = K.A2f*exp(-K.Ta2./C.T).*C.rho.*(1e-6*CH2O).^0.5.*(1e-6*CO2).^0.25;
    cprog = max(Z - Yf, 0)./max(Z, 1e-12);       % burnt fraction
    kCO = max(kCO, Cpdf*kpdf.*cprog);
    % net R2 = kCO*(Yco - Yco_eq): reverse part written as a source kCO*Yco_eq
    Kp  = exp(-(K.dH2 - C.T*K.dS2)./(th.Ru*C.T));
    Kc  = Kp.*sqrt(th.Ru*C.T/101325);              % (m3/mol)^0.5
    Ycoeq = W.CO./C.rho.*CCO2./(Kc.*sqrt(max(CO2,1e-10)));
    Ycoeq = min(Ycoeq, th.c1*max(Z - Yf, 0));
    sCO = kCO.*Ycoeq;
    prodCO = th.c1*kF.*Yf;                        % CO from fuel actually burnt
    Yco_old = Yco;
    A = M + spdiags(dM + kCO*Vol, 0, N, N);
    Yco = A \ (dM.*Yco + (prodCO + sCO)*Vol);
    Yco = max(Yco, 0);
    eta_out = 1 - (wo'*Yf(outc)*th.LHV + wo'*Yco(outc)*th.hCO)/(wo'*Z(outc)*th.LHV);
    hist(it,:) = [max(abs(Yf - Yf_old))/max(Z), max(abs(Yco - Yco_old))/max(Z), max(C.T), eta_out];
    if verbose && mod(it, 100) == 0
        fprintf('     react it %4d  dYf %.2e  dYco %.2e  Tmax %.0f K  eta_c %.5f\n', it, hist(it,1:3), eta_out);
    end
    % converged when field changes are small and outlet efficiency is flat
    if it > 100 && hist(it,1) < 2e-6 && hist(it,2) < 2e-6 && ...
            abs(hist(it,4) - hist(it-50,4)) < 2e-6
        hist = hist(1:it,:); break;
    end
end

% ---------- mixture-fraction variance Z''^2 (steady, linear):
%   div(G Zv) - div(Gam grad Zv) = 2 Gam |grad Z|^2 - 2 rho (eps/k) Zv
C  = composition(Z, Yf, Yco, th, h3, op.P3);
Zv = zvariance(Z, M, Gam, C.rho, epsk, Nx, Ny, dx, dy, Vol, sol);

% ---------- thermal NO with presumed beta-PDF of Z (steady, linear in Yno)
%   mean rate = c * integral( wNO_burnt(Z) P(Z; Zmean, Zv) dZ ),
%   c = local burnt fraction (Z-Yf)/Z. Captures the near-stoichiometric hot
%   pockets that a mean-temperature evaluation misses.
[zt, wt] = nox_table(op, th, h3);
wNO = beta_pdf_mean(Z, Zv, zt, wt);
cprog = max(Z - Yf, 0)./max(Z, 1e-12);
wNO = Cnox*wNO.*cprog.*fl;
Yno = M \ (wNO*Vol);
Yno = max(Yno, 0);
R.Zv = reshape(Zv, Nx, Ny);
% mean-temperature NO, for reference only (not used in the results)
CO2 = C.rho.*C.YO2/W.O2; CN2 = C.rho.*C.YN2/W.N2;
Oeq = K.KO*C.T.^-0.5.*sqrt(CO2).*exp(-K.TaO./C.T);
wNOm = W.NO*2*K.kZ*exp(-K.TaZ./C.T).*Oeq.*CN2.*fl;
Ynom = M \ (wNOm*Vol);

% ---------- outputs
R.Z = reshape(Z,Nx,Ny); R.Yf = reshape(Yf,Nx,Ny); R.Yco = reshape(Yco,Nx,Ny);
R.Yno = reshape(Yno,Nx,Ny); R.T = reshape(C.T,Nx,Ny); R.YO2 = reshape(C.YO2,Nx,Ny);
R.rho = reshape(C.rho,Nx,Ny); R.wNO = reshape(wNO,Nx,Ny);
R.phi = R.Z./(1-R.Z)*th.AFRst;
R.Vj = Vj; R.rho3 = rho3; R.hist = hist; R.iters = size(hist,1);

mo  = mE(Nx+1,:)'.*ex;  w = max(mo,0)/sum(max(mo,0));
fa  = @(f) sum(w.*f(Nx,:)');
R.Zout = fa(R.Z); R.Yfout = fa(R.Yf); R.Ycoout = fa(R.Yco); R.Ynoout = fa(R.Yno);
Hout = fa(reshape(h_of_T(C.T,th),Nx,Ny));
R.T4 = T_of_h(Hout, th);
R.Tprofile = R.T(Nx,:);  R.Tprofile(~ex) = NaN;
R.PF  = (max(R.Tprofile(ex)) - R.T4)/(R.T4 - op.T3);   % pattern factor
R.eta_c = 1 - (R.Yfout*th.LHV + R.Ycoout*th.hCO)/(R.Zout*th.LHV);
R.EI_NOx = 1000*R.Ynoout*(W.NO2/W.NO)/R.Zout;              % g NO2 / kg fuel
R.EI_NOx_meanT = 1000*fa(reshape(max(Ynom,0),Nx,Ny))*(W.NO2/W.NO)/R.Zout;
R.EI_CO  = 1000*R.Ycoout/R.Zout;
R.EI_HC  = 1000*R.Yfout/R.Zout;
ins = cfg.inside(:) & fl;                                  % flame-tube interior
R.tres   = sum(R.rho(ins))*Vol/sum(max(mo,0));            % flame-tube residence time [s]
R.Tmax   = max(R.T(fl));
R.Vhot   = sum(R.T(ins) > 1900)/nnz(ins);                  % fraction of flame tube > 1900 K
R.solid  = cfg.solid;
R.rho4   = sum(w.*R.rho(Nx,:)');
R.fuel_balance = R.Zout*sum(max(mo,0))/max(op.Wfuel,1e-12); % should be ~1
end

function C = composition(Z, Yf, Yco, th, h3, P)
W = th.W;
Yb  = max(Z - Yf, 0);
Xco = max(th.c1*Yb - Yco, 0);
C.YO2  = max(th.YO2a*(1-Z) - th.s1*Yb - th.sCO*Xco, 0);
C.YH2O = th.w1*Yb;
C.YCO2 = th.gCO2*Xco;
C.YN2  = th.YN2a*(1-Z);
Q   = Yb*th.LHV - Yco*th.hCO;
C.T = T_of_h(h3 + Q, th);
invW = Yf/W.F + C.YO2/W.O2 + C.YN2/W.N2 + Yco/W.CO + C.YCO2/W.CO2 + C.YH2O/W.H2O;
C.rho = P./(th.Ru*C.T.*invW);
end

function [zt, wt] = nox_table(op, th, h3)
% thermal-NO rate of the fully burnt mixture (CO in equilibrium with CO2 via
% the burnt-state element balance) as a function of mixture fraction
W = th.W; K = th.kin;
zt = [linspace(0, 0.30, 600), linspace(0.3005, 1, 60)]';
Yb  = min(zt, th.YO2a*(1-zt)/th.s1);
O2r = th.YO2a*(1-zt) - th.s1*Yb;
Xco = min(th.c1*Yb, O2r/th.sCO);
Yco = th.c1*Yb - Xco;
C = composition(zt, zt - Yb, Yco, th, h3, op.P3);
CO2 = C.rho.*C.YO2/W.O2; CN2 = C.rho.*C.YN2/W.N2;
Oeq = K.KO*C.T.^-0.5.*sqrt(CO2).*exp(-K.TaO./C.T);
wt  = W.NO*2*K.kZ*exp(-K.TaZ./C.T).*Oeq.*CN2;
end

function Zv = zvariance(Z, M, Gam, rho, epsk, Nx, Ny, dx, dy, Vol, sol)
% steady variance equation (linear, solved directly); gradients are taken
% with wall cells filled from their fluid neighbours (no spurious production)
N  = numel(Z);
[gy, gx] = grad2(fill_walls(reshape(Z, Nx, Ny), reshape(sol, Nx, Ny)), dx, dy);
prodZv = 2*Gam*(gx(:).^2 + gy(:).^2).*~sol;
A  = M + spdiags(2*rho.*epsk*Vol, 0, N, N);
Zv = A \ (prodZv*Vol);
Zv = min(max(Zv, 0), 0.9*Z.*(1-Z));
end

function [zt, kt] = co_table(op, th, h3)
% WD forward CO-oxidation rate constant [1/s] of the fully burnt mixture
% (fuel -> CO -> CO2 as far as the oxygen allows) versus mixture fraction
W = th.W; K = th.kin;
zt = [linspace(0, 0.30, 600), linspace(0.3005, 1, 60)]';
Yb  = min(zt, th.YO2a*(1-zt)/th.s1);
O2r = th.YO2a*(1-zt) - th.s1*Yb;
Xco = min(th.c1*Yb, O2r/th.sCO);
Yco = th.c1*Yb - Xco;
C = composition(zt, zt - Yb, Yco, th, h3, op.P3);
CH2O = C.rho.*C.YH2O/W.H2O; CO2 = C.rho.*C.YO2/W.O2;
kt = K.A2f*exp(-K.Ta2./C.T).*C.rho.*(1e-6*CH2O).^0.5.*(1e-6*CO2).^0.25;
end

function f = fill_walls(f, sol)
% copy fluid values into adjacent wall cells (a few sweeps)
f(sol) = NaN;
for pass = 1:4
    g = f;  m = isnan(f);
    if ~any(m(:)), break; end
    nb = cat(3, f([1 1:end-1],:), f([2:end end],:), f(:,[1 1:end-1]), f(:,[2:end end]));
    ok = ~isnan(nb);  nb(~ok) = 0;
    cnt = sum(ok, 3);  av = sum(nb, 3)./max(cnt, 1);
    g(m & cnt > 0) = av(m & cnt > 0);
    f = g;
end
f(isnan(f)) = 0;
end

function m = beta_pdf_mean(Zm, Zv, zt, wt)
% mean of wt(z) under a beta PDF with mean Zm and variance Zv (vectorised)
m = interp1(zt, wt, Zm, 'linear', 0);          % delta-PDF fallback
s = Zv > 1e-8 & Zm > 1e-6 & Zm < 1 - 1e-6;
if ~any(s), return; end
mu = Zm(s); v = Zv(s);
g  = mu.*(1-mu)./v - 1;
a  = max(mu.*g, 1e-3); b = max((1-mu).*g, 1e-3);
z  = zt(2:end-1)'; dz = gradient(zt)'; dz = dz(2:end-1);
lp = (a-1)*log(z) + (b-1)*log(1-z);            % unnormalised log-pdf
lp = bsxfun(@minus, lp, max(lp, [], 2));
p  = exp(lp);
p  = bsxfun(@times, p, dz);
p  = bsxfun(@rdivide, p, sum(p, 2));
m(s) = p*wt(2:end-1);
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
