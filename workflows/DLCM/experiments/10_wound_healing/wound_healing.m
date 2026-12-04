% WOUND_HEALING DLCM wound healing model.
%   Wound healing model with Erlang distributed cell cycle times.
%   Initial condition is mapped from cell position data, where the
%   population is concentrated to the left region with a hole to the right.
%   Combining the internal cell cycle dynamics with cell proliferation and
%   migration mechanics, the population works to fill the hole, emulating
%   the closure of a wound.

% Uncomment when running single simulations; seed is defined externally
% in, e.g., run_wound_healing.m
% $$$ seed = 123;
rng(seed);

%% (1) geometry and surface tension
Nvoxels = 23;   % In data2DLCM, we find that this size barely fits at most
% two cells in each voxel.
mesh_type = 2;  % hexagonal mesh

% Simulate to Tend and save states at Tres intervals
Tend = 24*30; % 24 frames * 30 min/frame = 720 minutes
Tres = 140;   % save in some number of total n of frame (here 24*4=140)

ntypes = 2; % number of cell types (cell cycle phases): 1: G1 2: S/G2/M
% Progression through each phase occurs by internal "tickers" defined below

% surface tension coefficients -- here neglecting surface tension!
% sigma counts type 0 as void:
sigma = zeros(ntypes+1, ntypes+1);  % sigma_ij: type i-1 <-> type j-1  
sigma(2:ntypes+1,1) = [0e-4 0e-4];  % cells to void
sigma(3:ntypes+1,2) = 0e-4;         % cell-cell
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
Rates = @(U,Q,QI,P,t){1*Q(:,1)+0*U};

% Drate is a function that returns a 1-by-nmig cell array that
% specifies how respective migration rate in Rates is scaled. First entry
% scales the first migration rate in Rates (here grad(Q(:,1))), etc. 
% Uf is the cell number in the voxel to move from, Ut in voxel to move to.
% D = 1 seems to match well with the slope of the front movement of the data
% up to 2 decimals. (0.03)
D_fit = 1;
Drate = @(Uf,Ut,Q,QI,P,t){D_fit*(1.*(Uf==1).*(Ut<=1)+...
                         1*(Uf==2).*(1.*(Ut==1)+1.*(Ut==0)))};
% Allowing 1->1 movement as we do above, generally gives more 'fluid-like'
% motion

%% (3) Form population

% Initial small population                 
% sample one of the IC from the data in question with equal probability
% N = 1, ..., 5
N = randi(5,1);
% We consider only data from the 19324-set (5 samples)
load("celldata_C" + N + "_19324.mat");

ii1 = find(U(1,:));
ii1_double = find(U(1,:) == 2);

% take ratio green-red cells from the data (again, 5 possibilities) and 
% uniformly distribute the two cell phases to the DLCM population to match
% this ratio
red0 = [61;58;46;41;40];          % numbers from corresponding Fucci table
green0 = [71;76;61;59;46];
g_perc = green0./(red0+green0);
g_perc = g_perc(N);               % use ratio of corresponding sample

% uniformly distributed cell phases
ii2 = randsample(ii1,round(g_perc*numel(ii1)));
ii1 = setdiff(ii1,ii2);

% Define ii2 and ii1 as follows instead, to force a left/right split
% of the cell phases
% $$$ non-random pattern of initial green vs. red cells:
% maxk: greens on the right half of the population!
% $$$ [~, ii2] = maxk(P(1,ii1), round(g_perc*numel(ii1))); 
% mink: greens -- left half!
% $$$ [~, ii2] = mink(P(1,ii1), round(g_perc*numel(ii1))); 
%
% $$$ii2 = ii1(ii2);
% $$$ ii1 = setdiff(ii1,ii2);

ii2_double = intersect(ii1_double,ii2); % phases of doubly occupied cells
ii1_double = intersect(ii1_double,ii1);

% U is Ntype-by-Ncells sparse vector, representing the cell population
U_data = U;
U = [];
U(1,:) = fsparse(ii1(:),1,1,[Nvoxels^2 1]);
U(1,ii1_double) = 2;
U(2,:) = fsparse(ii2(:),1,1,[Nvoxels^2 1]);
U(2,ii2_double) = 2;


%% (4) "outer" URDME-struct

nsubs = 5;          % number of sub-cycles (tickers)
mu_sub = 0.0083;    % sub cycle rates
% number of tickers per cycle phase
Cmax = nsubs-1;   % 30-40% of time in G1 (~10 hours out of 22-23 hours)
Dmax = nsubs+1;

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
umod = rparse(umod, ...
              ... % G1 -> S/G2/M:
              {'U1 > mu_sub*(U1==1)*(U2==0)*(ldata[2]>=Cmax) > U2', ... 
              ... % S/G2/M -> 2xG1:
              'U2 > mu_sub*(U2==1)*(U1==0)*(ldata[3]>=Dmax) > U1+U1', ... 
              'Q1 > U2+(U1>1) > Q1+Q1', ...  % rates define pressure sources
              'Q2 > (Q2>0) || (U1>0) || (U2>0) > Q2'}, ... % Q2 = the rate
              {'U1' 'U2' 'Q1' 'Q2'}, ...
              {'mu_sub', mu_sub, ...
              'Cmax', Cmax, 'Dmax', Dmax}, ...
              'wound_healing_outer');
umod.u0 = [full(U); zeros(nquants,Nvoxels^2)];
adof = sum(U,1)>0; % occupied voxels
VU_pos = mean(maxk(P(1,adof),10)); % simple estimate of initial VU
VU_IC = (P(1,:)<VU_pos)';
umod.u0(4,:) = VU_IC;
pop_boundary = 2; % as the 2nd macro-field, here we state that VU defines 
% the population pressure BC. Where Q2 == 0, we set homogeneous Dirichlet;
% where Q2 ~= 0, we set natural Neumann.

umod.sd = ones(1,Nvoxels^2);
umod.sd(extdof) = 0;                              % sd encodes bndry dofs
umod.tspan = linspace(0,Tend,Tres);               % simulation time steps

% Add internal 'tickers' for cell stage progression, to achieve
% lower variance in proliferation times (Erlang distribution)
nstates = 2;                 % nr of distinct internal states
% tickers = 0 in 'wrong' types; 0-to-Cmax or Dmax otherwise
C = fsparse(ii1(:),1,randi(Cmax+1,numel(ii1),1)-1,[Nvoxels^2 2]);
C(ii1,2) = randi(Cmax,numel(ii1),1);
D = fsparse(ii2(:),1,randi(Dmax+1,numel(ii2),1)-1,[Nvoxels^2 2]);
D(ii2,2) = randi(Dmax,numel(ii2),1);

% celldata is an Ntypes*2-by-Ncells array of cell state data -> mumod.u0.
% Here containing Delta and Notch values for each cell
celldata = zeros(nstates*2, Nvoxels^2);
adof = find(sum(U,1)>0); sdof = find(sum(U,1)>1);
celldata(1, adof) = C(adof,1);   % first cell in voxel
celldata(2, sdof) = C(sdof,2);   % second cell in voxel
celldata(3, adof) = D(adof,1);   % first cell in voxel
celldata(4, sdof) = D(sdof,2);   % second cell in voxel

%% (5) Internal States using URDME SSA
% no ticking in doubly occupied voxels for G1
r1 = '@ > mu_sub*(ldata[$i-1]==1)*(C$i<Cmax)*(ldata[2]<2) > C$i';
r2 = 'C$i > C$i*mu_sub*100*(ldata[$i-1]==2) > @'; % decay 'wrong' tickers
r3 = '@ > mu_sub*(ldata[$i-1]==2)*(D$i<Dmax)  > D$i';
r4 = 'D$i > D$i*mu_sub*100*(ldata[$i-1]==1) > @';

% Maximum micro-time step (during which ldata is fixed)
maxdt_fun = @(U, Q, QI, ldata_fun)(100);

% Define reaction rates ldata[1:3] (held constant during maxdt)
% Function for ldata input that returns a 1-by-nldata cell array, with
% ldata_fun(...){l} containing ldata[l] for l = 1:nldata.
% Here the function simply returns the cell phenotypes, and cell number
ldata_fun = @(U, Q, QI, P, Ne){QI(:,1,2);QI(:,2,2);U}; 

% Construct, parse, and compile ssa solver fully outside dlcm
Dexpr = cell(2*nstates,1); Dexpr(1:2*nstates) = {1};
mumod = pde2urdme(P,T,Dexpr);  
mumod = rparse(mumod,{r1 r2 r3 r4},{'C$i' 'D$i'}, ...
{'Cmax', Cmax, 'Dmax', Dmax, 'mu_sub', mu_sub}, ...
'wound_healing_inner', {'i', 1:2});
mumod.seed = 123;                      
Nlive = size(C,1);                     % nr of live cells
Nspec = nstates*2;
mumod.D = sparse(Nspec*Nlive,Nspec*Nlive);
mumod.u0(1:Nspec,:) = celldata;         % internal states
mumod.vol = ones(1, Nlive);
mumod.sd = ones(1, Nlive);              % compile dummy
mumod.tspan = [0 1];                    % compile dummy
mumod = urdme(mumod, 'solve', 0);       % parse & compile

% finally load essentials and mumod with internal specifics into umod
umod = dlcm2urdme(umod, P, gradquotient, [],[],[], 'Rates', Rates, ...
  'Drate', Drate, 'mumod', mumod, 'ldata_fun', ldata_fun, ...
  'maxdt_fun', maxdt_fun, 'pop_boundary', pop_boundary); 

%% (6) solve
umod = urdme(umod,'solver','dlcm', 'solve', 1, 'seed', seed);

