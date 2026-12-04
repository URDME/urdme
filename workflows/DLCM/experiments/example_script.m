% ---------------------------------------------------------
% 1. Simulation configuration -- geometry
% ---------------------------------------------------------

seed = 12345; 		% seed is set directly into the solver later

% Simulate until Tend and save system states at Tres intervals
Tend = 5000;
Tres = 100;
ntypes = 1; 		% number of cell types: 1) living cells

% Side length of the square domain in number of voxels
Nvoxels = 41;
mesh_type = 1;  	% cartesian mesh

[P,E,T,gradquotient] = basic_mesh(mesh_type,Nvoxels);
[V,R] = mesh2dual(P,E,T,'voronoi'); % dual mesh for visualisation

% Define the domain boundary by voxel index: extdof
hmax = 2/(Nvoxels-1);               % half voxel size rough estimate
% Set boundary to be a circle of radius ~1
extdof = find(P(1,:).^2 + P(2,:).^2 > (1 - ...
hmax)^2 & P(1,:).^2 + P(2,:).^2 <= 1^2);

% ---------------------------------------------------------
% 2. Simulation configuration -- Migration
% ---------------------------------------------------------

% Here we set the migration pressure "potential" with a
% homogeneous Dirichlet BC implied at the population boundary
Rates = @(U,Q,QI,P,t){Q(:,1)};  

% Set the Drate scaling of the resulting migration rates
% Here allowing movements 1-->0, 2-->1 and 2-->0
Drate = @(Uf,Ut,Q,QI,P,t){1.*(Uf==1).*(Ut==0)+1.*(Uf==2).*(Ut<2)};

% Initially small square population
ii1 =  find(abs(P(1,:)) < 0.2 & abs(P(2,:)) <= 0.2);   % alive cells
% U is Ntype-by-Ncells sparse vector, representing the cell population
U = zeros(ntypes, Nvoxels^2);	% more cell types can be added here
U(1,ii1) = 2;

% ---------------------------------------------------------
% 3. Simulation configuration -- Events & Fields
% ---------------------------------------------------------

% Number of micro-environment states: 1) pressure 
nquants = 1; 

% Construct essential matrices to pass the URDME parser, 
% such as the D matrix
Dexpr = cell(1,nquants+ntypes);
Dexpr(:) = {1};
umod = pde2urdme(P,T,Dexpr);

% Define the event rates, starting with eventual parameters:
mu_prol = 0.001;	% proliferation rate

% 'UL' means cell of type L.
% Define all reaction events first, and after that quantities:
umod = rparse(umod, { ... % add proliferation event:
              'U1 > mu_prol*(U1==1) > U1+U1', ...
              'Q1 > (U1>1) > Q1+Q1'}, ... % Pressure sources = (U1>1)
              {'U1' 'Q1'}, ...
              {'mu_prol', mu_prol}, ...
              'simple_growth_model_outer');
              
% initial condition, population and fields
umod.u0 = [U; zeros(1,Nvoxels^2)];
umod.sd = ones(1,Nvoxels^2);		  % sd encodes boundary dofs
umod.sd(extdof) = 0;
                    
umod.tspan = linspace(0,Tend,Tres);   % time steps

% ---------------------------------------------------------
% 4. Simulation configuration -- Parse configuration
% ---------------------------------------------------------

umod = dlcm2urdme(umod, P, gradquotient, [], [], [], 'Rates', Rates, ...
  'Drate', Drate);

% ---------------------------------------------------------
% 5. Execute the simulation
% ---------------------------------------------------------
 
 umod = urdme(umod,'solver','dlcm', 'solve', 1, 'seed', seed);

% ---------------------------------------------------------
% 6. Animate number of cells over time
% ---------------------------------------------------------

if ~exist('no_animation', 'var')
% Extract cell population data from umod-struct
  U = reshape(sum(umod.U(1:ntypes,:,:),1), ...
  size(umod.U,2),size(umod.U,3));
  % Visualise at each of the saved Tres time steps
  figure(1)
  for i = 1:numel(umod.tspan)
    clf,
    patch('Faces',R(:,:),'Vertices',V,'FaceVertexCData',full(U(:,i)), ...
    'FaceColor','flat', 'EdgeColor','none');
    drawnow
  end
end

