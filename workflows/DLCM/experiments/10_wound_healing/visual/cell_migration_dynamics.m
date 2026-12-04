%CELL_MIGRATION_DYNAMICS Visualise wound front.
%   Visualise the population front and total number of cells,
%   in silico vs. in vitro. An estimate of the front is obtained by the 
%   mean position of the frontmost cells.

% E. Blom 2026-02-05

%% (1) Estimate front speed
% load simulations & data

% load any of the case-data to visualise front positions and number of cells
%load Case_iii_greensleft_100S.mat
%load Case_iii_greensright_100S.mat
%load Case_iii_100S.mat
%load Case_ii_100S.mat
load Case_i_100S.mat
S = size(front_pos,1); % number of samples

M = readmatrix('Results C1_19324.csv'); % get tmax from first control
time_index = 3; % (4 for MSD) (3 for CN)
t_max = max(M(:,time_index));

nfront = 20;
% Reconstruct grid used in simulations
% (grid is here assumed to be of a certain size and shape)
Nvoxels = 23;
mesh_type = 2;    % hexagonal mesh
[P,E,T,gradquotient] = basic_mesh(mesh_type,Nvoxels);
[V,R] = mesh2dual(P,E,T,'voronoi');

% Front speed already estimated in the loaded data
% Using X_series obtained as in run_wound_healing.m, we do the following to
% extract simulation data to estimate front speed:
% $$$ ntypes = 2;
% $$$ U = reshape(sum(X_series(:,1:ntypes,:,:),2), size(X_series,1), ...
% $$$ size(X_series,3),size(X_series,4));

% $$$ % extract front position from (mean of 20 furthest cells)
% $$$ for t = 1:size(U,3)
% $$$   for s = 1:size(U,1)
% $$$     adof = find(U(s,:,t));  % find "active" voxels with cells inside
% $$$
% $$$     front_pos(s,t) = mean(maxk(P(1,adof), nfront));
% $$$
% $$$   end
% $$$ end

%ncells = reshape(sum(U,2), S, size(U,3));
ncells = red+green; % total number of cells
ncells = ncells./ncells(:,1); % normalize by initial state

% after t = 20, cell numbers drop consistently across samplesthe cells start
% to behave differently due to the imaging lasers; consider data only up 
% until that point.
tend = 21;
tend_sim = round(tend/24*size(ncells,2)); % simulation has more time stamps than data

tspan = linspace(0,(t_max)/2,size(ncells,2)); % time [hours]
tspan = tspan(1:tend_sim);                    % keep up to tend/24*12 hours

ncells = ncells(:,1:tend_sim);
front_pos = front_pos(:,1:tend_sim);

ncells_mean = mean(ncells);
ncells_std = std(ncells);

figure(1)
h = plot(tspan, ncells_mean, 'linewidth', 2);
hold on
col = get(h, 'Color');
errorshade(tspan, ...
  ncells_mean + ncells_std, ncells_mean - ncells_std, col)

figure(2)
front_pos = front_pos - front_pos(:,1); % normalize samples to start at x=0
front_mean = mean(front_pos);
front_std = std(front_pos);
h = plot(tspan, front_mean, 'linewidth', 2);
col = get(h, 'Color');
hold on
errorshade(tspan, front_mean - front_std, front_mean + front_std, col)

%% (2) Get front speed from bulk of data!

% Run over all controls in 19.3.24 (up to s = 5).
% Controls in 21.3.24 go up to s = 11. Currently not considered.
for s = 1:5 % 11
% read data
if s <= 5
  M = readmatrix("Results C" + s + "_19324.csv");
elseif s <= 8
  s_tmp = s-5;
  M = readmatrix("Results C" + s_tmp + "_21324_l2r.csv");
else
  s_tmp = s-8;
  M = readmatrix("Results C" + s_tmp + "_21324_r2l.csv");
end

% map data cell positions to simulation domain ([-1 1 -0.85 0.85])
% and find its "front"
x_index = 6;    % (5 for MSD) (6 for CN)
y_index = 7;    % (6 for MSD) (7 for CN)
time_index = 3; % (4 for MSD) (3 for CN)
t_max = max(M(:,time_index));
x_max = max(M(:,x_index));
y_max = max(M(:,y_index));

% normalize cell positions to fit within [-1,1 -0.85,0.85]
M(:,x_index) =  M(:,x_index)./x_max; % normalize
M(:,y_index) =  M(:,y_index)./y_max; % normalize
M(:,x_index) =  2*M(:,x_index)-1; % stretch to [-1, 1]
M(:,y_index) =  2*M(:,y_index)-1; % stretch to [-1, 1]
M(:,y_index) =  0.85*M(:,y_index); % stretch to [0.85, 0.85]    
if any(s == [1 3 5 9 10 11])  % if moving right-to-left...
  M(:,x_index) = -M(:,x_index); % ... mirror the x-axis
end

% The few outliers found by eye at each frame. They most likely come from 
% the population moving in the other direction since they appear from 
% nowhere.
%s = 1: 60 100
%s = 4: 100
%s = 5: 82 90 92 98
% *** outliers not checked for s > 5
final_idx = find(M(:,time_index)==24); % indices of cells alive at final T
if s == 1
  M(final_idx([60 100]),:) = 0;     % brute reset--data will not be counted
elseif s == 4
  M(final_idx(100),:) = 0;          % --
elseif s == 5
  M(final_idx([82 90 92 98]),:) = 0;% --
end

if t_max == 24 % twice the resolution for 21.3.24, but still 12h total
  tspan = 1:t_max;
  for t = tspan
    front_pos_data(s,t) = mean(maxk(M(M(:,time_index)==t,x_index),nfront));
  end
elseif t_max == 48
  tspan = 1:2:t_max;
  for t = tspan
    front_pos_data(s,(t+1)/2) = mean(maxk(M(M(:,time_index)==t,x_index),nfront));
  end
else
  error('this time resolution is not handled')
end

ncells_data(s,:) = sum(M(:,time_index)==tspan);
end

ncells_data = ncells_data./ncells_data(:,1); % normalize by initial state

tspan_scaled = (tspan-1)./2;  % 0 to 11.5 hours
tspan_scaled = tspan_scaled(:,1:tend);
front_pos_data = front_pos_data(:,1:tend);
ncells_data = ncells_data(:,1:tend);

figure(2)
% *** for data with 48 timestamps, first set tspan = 1:t_max/2;
% normalize all samples to start at x=0, and get statistics
front_pos_data = front_pos_data - front_pos_data(:,1);
front_mean_data = mean(front_pos_data);
front_std_data = std(front_pos_data);
h = plot(tspan_scaled, front_mean_data, 'linewidth', 2);
col = get(h, 'Color');
hold on
errorshade(tspan_scaled, ...
  front_mean_data - front_std_data, front_mean_data + front_std_data, col)
grid on
ylabel('Estimated population front position', 'interpreter', 'latex')
xlabel('Time [hours]', 'interpreter', 'latex')
legend('Simulation', 'Data', 'interpreter', 'latex')
axis([0 10 0 0.4])

% post-process figure
set(gcf,'PaperPositionMode','auto');
set(gcf,'Position',[100 100 400 250]);
set(gca, 'fontname', 'Roman', 'FontSize', 10.0)
set(gca,'TickLabelInterpreter', 'latex');

figure(1)
ncells_mean_data = mean(ncells_data);
ncells_std_data = std(ncells_data);
plot(tspan_scaled, ncells_mean_data, 'linewidth', 2)
hold on
% plot individual samples:
plot(tspan_scaled, ncells_data, '--k')
errorshade(tspan_scaled, ...
  ncells_mean_data + ncells_std_data, ncells_mean_data - ncells_std_data)
grid on

ylabel('Number of cells', 'interpreter', 'latex')
xlabel('Time [hours]', 'interpreter', 'latex')
legend('Simulation', 'Data', 'interpreter', 'latex')
axis([0 10 0.9 2])

% post-process figure
set(gcf,'PaperPositionMode','auto');
set(gcf,'Position',[100 100 400 200]);
set(gca, 'fontname', 'Roman', 'FontSize', 10.0)
set(gca,'TickLabelInterpreter', 'latex');

% tweak these parameters to fully remove figure whitespace:
%t.Position = [0.15 0.12 0.846 0.93]; % left, bottom, right, top