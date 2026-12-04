% VU_TEST Test of two DLCM features.
%   Testing the syntax "Q2<rate<Q2" that set Q2 = rate after every event.
%   Can therefore be used as a global boolean marker or equilibrium quantity
%   essentially modelled by the identity operator instead of the Laplacian.
%   Also testing the Boundary Voxel (BV) mechanic, that lets the user
%   distinguish between homogeneous Dirichlet and natural Neumann BC for the
%   population pressure Q1.

seed = 666;
rng(seed);

%% (1) geometry and surface tension
Nvoxels = 21;  
mesh_type = 2;  % hexagonal mesh

if ~exist('Tend','var')
  % Simulate to Tend and save states at Tres intervals
  Tend = 10; % 24 frames * 30 min/frame = 720 minutes
end
Tres = 100;   % save in some number of total n of frame (here 24*4=140)

ntypes = 1; % number of cell types (cell cycle phases): 1: G1 2: S/G2/M
% Progression through each phase occurs by internal "tickers" defined below

% surface tension coefficients -- here neglecting surface tension!
% sigma counts type 0 as void:
sigma = zeros(ntypes+1, ntypes+1);  % sigma_ij: type i-1 <-> type j-1  
sigma = sigma+sigma';               % should be symmetric, zero diagonal

[P,E,T,gradquotient] = basic_mesh(mesh_type,Nvoxels);
[V,R] = mesh2dual(P,E,T,'voronoi'); % dual mesh - only needed for vis.

% get boundary dofs, extdof
hmax = 2/(Nvoxels-1);               % half voxel size rough estimate
extdof = find(P(1,:).^2 + P(2,:).^2 > (0.866 - ...
hmax)^2 & P(1,:).^2 + P(2,:).^2 <= 0.866^2);

%% (2) Migration rates per cell

% Rates is a function that returns a 1-by-nmig cell array, where n is the
% number of migration 'potentials': migration rates are proportional to the
% potential gradients. Inputs to are U = cell number, Q = scalar field, QI 
% is Ncells-by-Ncapacity-by-ninternal local cell data array, 
% P = dof2position map, T = time.
% Here set the migration potential as the VU that will ensure that cells
% do not move into certain regions (to verify functionality)
Rates = @(U,Q,QI,P,t){Q(:,2)};

% Drate is a function that returns a 1-by-nmig cell array that
% specifies how respective migration rate in Rates is scaled. First entry
% scales the first migration rate in Rates (here grad(Q(:,1))), etc. 
% Uf is the cell number in the voxel to move from, Ut in voxel to move to.
% D = 1 seems to match well with the slope of the front movement of the data
% up to 2 decimals. (0.03)
D_fit = 1;
Drate = @(Uf,Ut,Q,QI,P,t){D_fit*(1.*(Uf==1).*(Ut<1)+...
                         1*(Uf==2).*(1.*(Ut==1)+1.*(Ut==0)))};

%% (3) Form population

% initial small population
ii1 =  find(P(1,:) < 0 & P(1,:) > -0.5);   % alive cells, in a slice
% U is ntype-by-ncells sparse vector, representing the cell population
U(1,:) = fsparse(ii1(:),1,1,[Nvoxels^2 1]); % singly occupied

%% (4) "outer" URDME-struct

nquants = 2; % number of field states, pressure and "visited voxels" (VU)
Dexpr = cell(1,nquants+ntypes);
Dexpr(:) = {1};
umod = pde2urdme(P,T,Dexpr);
% 'UL' means cell of phenotype L.
% Define all reaction events first, and after that quantities:
% U2 -> higher pressure sources: 'I'm going to divide no, so you'd better
% move!'
% Here Q2 represents the non-wound domain V and is set equal to the defined
% rate (the booleans). The pressure BC onto empty V voxels is defined to be
% natural Neumann, and p = 0 onto empty voxels that are not in V (the wound)
% The pressure Q1 does not impact migration, but we can check its field
% to ensure proper functionality: Neumann to the left, Dirichlet to the
% right
umod = rparse(umod, ...
              {'Q1 > U1 > Q1+Q1', ...  % rates define pressure sources
              'Q2 > (Q2>0) || (U1>0) > Q2'}, ... % Q2 = the rate
              {'U1' 'Q1' 'Q2'}, ...
              {}, ...
              'VU_test_outer');
umod.u0 = [full(U); zeros(nquants,Nvoxels^2)];
adof = sum(U,2)>0; % occupied voxels
VU_pos = -0.1; % fill leftern side with this VU initially. Model ensures cells
% do not move into this space.
VU_IC = (P(1,:)<VU_pos)';
umod.u0(ntypes+nquants,:) = VU_IC;
pop_boundary = 2; % as the 2nd macro-field, here we state that VU defines 
% the population pressure BC. Where Q2 == 0, we set homogeneous Dirichlet;
% where Q2 ~= 0, we set natural Neumann.

umod.sd = ones(1,Nvoxels^2);
umod.sd(extdof) = 0;                              % sd encodes bndry dofs
umod.tspan = linspace(0,Tend,Tres);               % simulation time steps

% finally load essentials and mumod with internal specifics into umod
umod = dlcm2urdme(umod, P, gradquotient, [],[],[], 'Rates', Rates, ...
  'Drate', Drate, 'pop_boundary', pop_boundary); 

%% (6) solve
umod = urdme(umod,'solver','dlcm', 'solve', 1, 'seed', seed);

