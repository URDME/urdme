function ok = scrub_DLCM(ix,opt)
%SCRUB_DLCM Tests for DLCM Workflow.

% E. Blom 2024-05-20 (solver scrubs)
% S. Engblom 2023-09-19

% check that we are in the test-folder
path = mfilename('fullpath');
path = path(1:end-numel(mfilename)-1);
if ~strcmp(pwd,path)
  warning('Tests should run from the test-folder.');
end

ftests = {@l_scrub0 @l_scrub1 @l_scrub2 @l_scrub3 @l_scrub4 @l_scrub5 ...
          @l_scrub6 @l_scrub7 @l_scrub8 @l_scrub9 @l_scrub10 @l_scrub11};
stests = {'Scrub_DLCM #0' 'Scrub_DLCM #1' 'Scrub_DLCM #2' ...
          'Scrub_DLCM #3' 'Scrub_DLCM #4' 'Scrub_DLCM #5' ...
          'Scrub_DLCM #6' 'Scrub_DLCM #7' 'Scrub_DLCM #8' ...
          'Scrub_DLCM #9' 'Scrub_DLCM #10', 'Scrub_DLCM #11'};
switch nargin
  case 0,
    ix = 1:size(ftests,2);
    opt = 'notime';
  case 1,
    if isempty(ix)
      ix = 1:size(ftests,2);
    else
      ix = ix+1; % zero-offset
    end
    opt = 'notime';
  case 2,
    if isempty(ix)
      ix = 1:size(ftests,2);
    else
      ix = ix+1; % zero-offset
    end
    % opt = {'notime' | 'time'} parsed by runtest
end
str = 'SCRUB_DLCM';
ok = runtest(str,ftests(ix),stests(ix),opt);

%-------------------------------------------------------------------------------
function ok = l_scrub0
%L_SCRUB0 Mesh/dual correctness. Checks node spacing in the dual mesh

ok = 1;
mesh = 1; % 1: Cartesian, 2: Hexagonal
n = 36;
[P,E,T] = basic_mesh(mesh,sqrt(n));
[V,~] = mesh2dual(P,E,T,'voronoi');

% distance between all nodes
D = inf(size(V,1)); % except diagonal = inf
for i = 1:size(V,1)
  for j = [1:i-1 i+1:size(V,1)]
    D(i,j) = sqrt(sum((V(i,:)-V(j,:)).^2));
  end
end
% sample few smallest:
ok = ok && ~any(mink(D(:),5) < 1e-12); % these should NOT be almost 0!

%-------------------------------------------------------------------------------
function ok = l_scrub1
%L_SCRUB1 Relaxation from initially crowded population of cells.
% tests basic pressure mechanics and that solver runs without user defining
% surface tension, curvature operators, and internal reaction mechanics

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/1_basic_test
ok = 1;
Tend = 500;
basic_test

% check correctness
U = reshape(sum(umod.U(1:ntypes,:,:),1), ...    % get U history
size(umod.U,2),size(umod.U,3));
ok = ok && (sum(U(:,end)==1)>0.5*sum(U(:,end)>0)); % final size
ok = ok && ~any(diff(sum(U)));                 % conservation of cells

% run basic test checking ldata & gdata functionality
clear U
basic_test_custom_data

ok = ok && (sum(umod.U(1,:,end)) < sum(umod.U(1,:,1)));    % cell loss
ok = ok && ~any((abs(umod.ldata(4,:)-exp(1)) < 1e-10)==0); % ldata unchanged
ok = ok && ~any(any(umod.solverargs{12}.U(:,:,end)~=0));% internal unchanged

unix('rm mexdlcm*.mex*'); % cleanup
unix('rm basic_test_outer.c');

cd(wd);

%-------------------------------------------------------------------------------
function ok = l_scrub2
%L_SCRUB2 Basic_test in 3D with surface tension

ok = 1;
if exist('fegeometry.m','file') % 3D PDE Toolbox required
  wd = pwd;
  cd ../../workflows/DLCM/experiments/1_basic_test/
  Tend = 100;
  basic_test_3D

  unix('rm mexdlcm*.mex*'); % cleanup
  unix('rm basic_test_3D_outer.c');
  cd(wd);

  U = reshape(sum(umod.U(1:ntypes,:,:),1), ...
  size(umod.U,2),size(umod.U,3));
  ok = ok && ~any(diff(sum(U)));       % mass conservation
  Adof = find(U(:,end));
  ok = ok && (abs(max(P(1,Adof).^2 + P(2,Adof).^2 + P(3,Adof).^2) ...
    - 0.5150) < 0.05);
end

%-------------------------------------------------------------------------------
function ok = l_scrub3
%L_SCRUB3 Avascular tumor model
% tests surface tension and reaction events (phenotype switching and birth)

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/2_avascular_tumour
ok = 1;
Tend = 2000;
avascular_tumor

unix('rm mexdlcm*.mex*'); % cleanup
unix('rm avascular_tumor_outer.c');
cd(wd);

% check correctness
U = reshape(sum(umod.U(1:ntypes,:,:),1), ...
size(umod.U,2),size(umod.U,3));
Adof = find(U(:,end));
X = umod.U(:,:,:);
ok = ok && (abs(max(P(1,Adof).^2 + P(2,Adof).^2) - 0.0469) < 0.01);

ok = ok && (abs(sum(X(1,:,end))-3) <= 1);         % nr degrading cells
ok = ok && (max(abs(X(3,:,end))) < 0.005);        % pressure levels
ok = ok && (abs(min(X(4,:,end))-0.9461) < 0.005); % oxygen levels

%-------------------------------------------------------------------------------
function ok = l_scrub4
%L_SCRUB4 Chemotaxis model using Darcy's law _and_ chemotaxis upwards a
% chemical gradient

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/3_gradient_growth/
ok = 1;
Tend = 0.001;
chemotaxis

unix('rm mexdlcm*.mex*'); % cleanup
unix('rm chemotaxis_outer.c');
cd(wd);

% check correctness
U = reshape(sum(umod.U(1:ntypes,:,:),1), ...
size(umod.U,2),size(umod.U,3));
Adof = find(U(:,end));
ok = ok && (abs(min(P(1,Adof)) + 0.255) < 0.02);
ok = ok && ~any(diff(sum(U)));          % conservation of number of cells

%-------------------------------------------------------------------------------
function ok = l_scrub5
%L_SCRUB5 Chemotaxis model in 3D. Testing several sources of
% movement and 3D space.

ok = 1;
if exist('fegeometry.m','file') % 3D PDE Toolbox required
  wd = pwd;
  cd ../../workflows/DLCM/experiments/3_gradient_growth
  Tend = 0.033;
  chemotaxis3D

  unix('rm mexdlcm*.mex*'); % cleanup
  unix('rm chemotaxis3D_outer.c');
  cd(wd);

  % check correctness
  U = reshape(sum(umod.U(1:ntypes,:,:),1), ...
  size(umod.U,2),size(umod.U,3));
  Adof = find(U(:,end));
  ok = ok && ~any(diff(sum(U)));       % mass conservation
  ok = ok && abs(var(P(1,Adof).^2 + P(2,Adof).^2 + P(3,Adof).^2)-0.0018) ...
    < 0.0002; % spread of cells
end

%-------------------------------------------------------------------------------
function ok = l_scrub6
%L_SCRUB6 continuous Delta-Notch dynamics using Euler Forward

wd = pwd;
cd ../../workflows/DLCM/experiments/4_delta_notch
ok = 1;
Tend = 100;
internal_state = 'cont';  % impose continuous internal states
seed = 123;
delta_notch

unix('rm mexdlcm*.mex*'); % cleanup
unix('rm mexssa*.mex*');
unix('rm delta_notch_outer.c');
unix('rm delta_notch_inner.c');
cd(wd);

% check correctness
idx = find(strcmp([umod.solverargs(:)], 'mumod')) + 1; % find mumod
data = reshape(umod.solverargs{idx}.U(1,:,:), ...
size(umod.U,2), size(umod.U,3));             % = mumod.u0(1,:,:)
U = reshape(sum(umod.U(1:ntypes,:,:),1), ...
size(umod.U,2),size(umod.U,3));
Adof = find(U(:,end));
% delta mean within certain value
ok = ok && abs(mean(data(Adof,end)) - 29) < std(data(Adof,end));

%-------------------------------------------------------------------------------
function ok = l_scrub7
%L_SCRUB7 Discrete Delta-Notch signaling using SSA solver inside DLCM.

wd = pwd;
cd ../../workflows/DLCM/experiments/4_delta_notch
ok = 1;
Tend = 100;
seed = 123;
delta_notch               % discrete internal states are default

unix('rm mexdlcm*.mex*'); % cleanup
unix('rm mexssa*.mex*');
unix('rm mexuds*.mex*');
unix('rm delta_notch_outer.c');
unix('rm delta_notch_inner.c');
cd(wd);

% check correctness
idx = find(strcmp([umod.solverargs(:)],'mumod')) + 1; % find mumod
data = reshape(umod.solverargs{idx}.U(1,:,:), ...
size(umod.U,2), size(umod.U,3));             % = mumod.u0(1,:,:)
U = reshape(sum(umod.U(1:ntypes,:,:),1), ...
size(umod.U,2),size(umod.U,3));
Adof = find(U(:,end));
% delta mean within certain value
ok = ok && abs(mean(data(Adof,end)) - 29) < std(data(Adof,end));

%-------------------------------------------------------------------------------
function ok = l_scrub8
%L_SCRUB8 Cell sorting by Y-L pressure drop; 2 cell types.

wd = pwd;
cd ../../workflows/DLCM/experiments/9_cell_sorting
ok = 1;
Tend = 0.024;
warning('off','rparse:ghost_species') % cell types with no reaction events
cell_sorting
warning('on','rparse:ghost_species')

unix('rm mexdlcm*.mex*'); % cleanup
unix('rm cell_sorting_outer.c');
cd(wd);

U = reshape(sum(umod.U(1:ntypes,:,:),1), ...
size(umod.U,2),size(umod.U,3));
Adof = find(U(:,end));
ok = ok && ~any(diff(sum(U)));       % mass conservation
% cell type conservation
ok = ok && ~sum(sum(umod.U(1:ntypes,:,end),2) - ...
  sum(umod.U(1:ntypes,:,1),2));

%-------------------------------------------------------------------------------
function ok = l_scrub9
%L_SCRUB9 Simple cell migration with "visited voxel" mechanics. 

wd = pwd;
cd ../../workflows/DLCM/experiments/10_wound_healing
ok = 1;
warning('off','rparse:ghost_species') % cell types with no reaction events
VU_test
warning('on','rparse:ghost_species')

unix('rm mexdlcm*.mex*'); % cleanup
unix('rm VU_test_outer.c');
cd(wd);

Ne = umod.solverargs{4};
U = reshape(sum(umod.U(1:ntypes,:,:),1), ...
size(umod.U,2),size(umod.U,3));

Q = reshape(umod.U(ntypes + 1,:), ...
size(umod.U,2),size(umod.U,3));

VU = reshape(umod.U(ntypes + 2,:), ...
size(umod.U,2),size(umod.U,3));
%VU = reshape(sum(umod.U(ntypes+2,:,:),1), ...
%size(umod.U,2),size(umod.U,3));
idof1 = find(Ne*(U(:,2) ~= 0) > 0 & U(:,2) == 0 & VU(:,2) ~= 0);
idof2 = find(Ne*(U(:,2) ~= 0) > 0 & U(:,2) == 0 & VU(:,2) == 0);

% right boundary is homogeneous Dirichlet:
ok = ok && all(Q(idof2,2)==0);

% left boundary has Neumann BC and is thus non-zero in the range:
ok = ok && all(Q(idof1,2) > 0.01 & Q(idof1,2) < 0.035);
% with the sum:
ok = ok && abs(sum(Q(idof1,2))-0.4955) < 0.1;

% no cells moved into the left VU region
ok = ok && ~any(P(1,U(:,end)>0) < -0.5);

% check that VU by the end is either ones or zeros
% (as the syntax Q2 < rate < Q2 defines, by setting Q2 = rate every step)
int_check = (VU(:,end) == 1) + (VU(:,end) == 0);
ok = ok && all(int_check(:) == 1);

%-------------------------------------------------------------------------------
function ok = l_scrub10
%L_SCRUB9 Simple cell migration with "visited voxel" mechanics. 

wd = pwd;
cd ../../workflows/DLCM/experiments/1_basic_test
ok = 1;


Nvoxels = 51;
curvature_test

[~,M] = assema(P,T,1,1,0);    % get mass matrix
quant = 1;                    % which quantity to plot -- pressure
Q = reshape(umod.U(ntypes + quant,:), ...
size(umod.U,2),size(umod.U,3));
% no pressure sources and circular boundary with surface tension gives
% int_Omega P*dx = pi*r^2*C = pi*r^2/r, where r is the radius of the circle
% Due to idofs, the pressure is set on one voxel (length hmax) further out
h(1) = hmax;
r(1) = sum(M*Q(:,end))/pi;

Nvoxels = 101;
curvature_test

[~,M] = assema(P,T,1,1,0);    % get mass matrix
quant = 1;                    % which quantity to plot -- pressure
Q = reshape(umod.U(ntypes + quant,:), ...
size(umod.U,2),size(umod.U,3));
h(2) = hmax;
r(2) = sum(M*Q(:,end))/pi;

Nvoxels = 101;
elliptic_smoothing_coeff = 1; % test different smoothing coefficient
curvature_test

[~,M] = assema(P,T,1,1,0);    % get mass matrix
quant = 1;                    % which quantity to plot -- pressure
Q = reshape(umod.U(ntypes + quant,:), ...
size(umod.U,2),size(umod.U,3));
h(3) = hmax;
r(3) = sum(M*Q(:,end))/pi;

unix('rm mexdlcm*.mex*');           % cleanup
unix('rm curvature_test_outer.c');
cd(wd);

% check the radii estimated from the integrated pressure
ok = ok && abs(r(1) - (0.2+h(1))) < 0.02; % less than 10% relative error
ok = ok && abs(r(2) - (0.2+h(2))) < 0.02;
ok = ok && abs(r(3) - (0.2+h(3))) < 0.02;

%-------------------------------------------------------------------------------
function ok = l_scrub11
%L_SCRUB11 Example script from DLCM-paper appendix. Just check that it runs.

wd = pwd;
cd ../../workflows/DLCM/experiments/
ok = 1;
no_animation = true;
example_script

unix('rm mexdlcm*.mex*'); % cleanup
unix('rm simple_growth_model_outer.c');

cd(wd);

%-------------------------------------------------------------------------------
