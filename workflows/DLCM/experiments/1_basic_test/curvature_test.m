%CURVATURE_TEST Testing elliptic projection on known curvature
%   Applying the elliptic projection method on a simple geometry to verify
%   that the estimated curvature approximates the true value

% E. Blom 2026-11-11

%% (1) geometry and surface tension
if ~exist('Nvoxels', 'var')
  Nvoxels = 101;
end
mesh_type = 2;  % cartesian mesh
% Simulate to Tend and save states at Tres intervals
if ~exist('Tend', 'var')
  Tend = 1; % 
end
Tres = 100;
% surface tension coefficients
ntypes = 1; % number of cell types
sigma = zeros(ntypes+1, ntypes+1);    % sigma_ij: type i-1 <-> type j-1
sigma(2:ntypes+1,1) = 1;              % 1,2  with void = 0
sigma = sigma+sigma';                 % should be symmetric, zero diagonal

if ~exist('elliptic_smoothing_coeff', 'var')
  elliptic_smoothing_coeff = 0.1;     % default value, single-cell sensitive
end

[P,E,T,gradquotient] = basic_mesh(mesh_type,Nvoxels);
[V,R] = mesh2dual(P,E,T,'voronoi'); % dual mesh - only needed for vis.

% get boundary dofs, extdof
hmax = 2/(Nvoxels-1);
extdof = find(P(1,:).^2 + P(2,:).^2 > (0.866 - ...
hmax)^2 & P(1,:).^2 + P(2,:).^2 <= 0.866^2);

%% (2) State transitions per cell

% Rates is a function that returns a 1-by-nmig cell array, where n is the
% number of migration 'potentials': migration rates are proportional to the
% potential gradients. Inputs to are U = cell number, Q = scalar field, QI
% is Ncells-by-Ncapacity-by-ninternal local cell data array,
% P = dof2position map, T = time.
% No movement, just geometry calculations:
Rates = @(U,Q,QI,P,t){0*Q(:,1)};

% Drate is a function that returns a 1-by-Ncapacity cell array that
% specifies how migration rates are scaled. Uf is the cell number in the
% voxel to move from, Ut in voxel to move to.
Drate = @(Uf,Ut,Q,QI,P,t){(0.1.*(Uf==1).*(Ut<=1)+1.*(Uf==2).*(1*(Ut==1) + 1*(Ut==0)))};
%% (3) Form population

% initial small population of radius R0
R0 = 0.2;
ii1 = find((P(1,:)).^2 + (P(2,:)).^2 < R0^2); % cell type 1
% U is Ntype-by-Ncells sparse vector, representing the cell population
U = zeros(1,Nvoxels^2);
U(1,:) = fsparse(ii1(:),1,1,[Nvoxels^2 1]);

%% (4) outer URDME struct
nquants = 1; % number of field states pressure and nutrient
Dexpr = cell(1,nquants+ntypes);
Dexpr(:) = {1};
umod = pde2urdme(P,T,Dexpr);
% 'UL' means cell of phenotype L.
% Define all reaction events first, and after that quantities:
warning('off', 'rparse:ghost_species')  % No reactions
umod = rparse(umod, ...
              {'Q1 > 0*((U1 > 1)) > Q1+Q1'}, ...
              {'U1' 'Q1'}, ...
              {}, ...
              'curvature_test_outer');
umod.u0 = [full(U); zeros(1,Nvoxels^2)];
umod.sd = ones(1,Nvoxels^2);
umod.sd(extdof) = 0;                            % sd encodes boundary dofs
umod.tspan = linspace(0,Tend,Tres);             % time steps
% load essential objects +  curvature operators
umod = dlcm2urdme(umod, P, gradquotient, T, sigma, hmax, 'Rates', Rates, ...
  'Drate', Drate, 'ell_smoothing', elliptic_smoothing_coeff);
warning('on', 'rparse:ghost_species')

%% (5) solve
umod = urdme(umod,'solver','dlcm', 'solve', 1, 'seed', 123);

return;

%% (6) check curvature estimate

% We can check the solution consistency by means of a kind of backwards
% error: which circle radius does the solution correspond to.
% With no pressure sources and a circular boundary with surface tension
% (sigma = 1) gives int_Omega P*dx = pi*r^2*C = pi*r^2/r, where r is the
% radius of the circle. Variations in the curvature over the boundary should
% cancel out over the population domain. Due to idofs, the pressure is set
% on one voxel (length hmax) further out. With this we can integrate the
% FEM pressure and get an estimate of the effective radius that the solution
% uses.

[~,M] = assema(P,T,1,1,0);
quant = 1;        % which quantity to plot
Q = reshape(umod.U(ntypes + quant,:), ...
size(umod.U,2),size(umod.U,3));

% From above: int(P*dx)/pi = r
% r_est should be close to R0 = 0.2 (the radius of circle)
r_est = sum(M*Q(:,end))/pi - hmax 
R0
