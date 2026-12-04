% RUN_WOUND_HEALING Run samples of wound_healing.m
%   Runs S simulations of wound_healing.m and saves population data
%   into the array X_series. Also saves the histogram counts of the tickers
%   tau_g and tau_r.

% E. Blom 2026-02-05

%% (1) Run independent simulations
% Number of samples
S = 100;
seed = 123;

for nn = 1:S
  seed = seed+1;
  wound_healing
  % save population data:
  X = umod.U(:,:,:);
  X_series(nn,:,:,:) = X;
  % save internal data (cell tickers tau) as histogram counts:
  idx = find(strcmp([umod.solverargs(:)], 'mumod')) + 1; % find mumod
  for tt = 1:size(X,3)
    % counts for tau_g = 0,1,2,3,4,5,6 and tau_r = 0,1,2,3,4
    g_counts(:,nn,tt) = histcounts(...
      umod.solverargs{idx}.U(3,X(2,:,tt)>0,tt), (0:1:Dmax+1) - 0.5); 
    r_counts(:,nn,tt) = histcounts(...
      umod.solverargs{idx}.U(1,X(1,:,tt)>0,tt), (0:1:Cmax+1) - 0.5);
  end
end

%% (2) How to extract useful data from X_series

% i)
% how to get the cells in the G1 & G2 stages from the array X_series:
red = reshape(sum(X_series(:,1,:,time),3), S, numel(time));
green = reshape(sum(X_series(:,2,:,time),3), S, numel(time));
% mean(green); mean(red); would give mean number of respective cell type

% ii)
% how to get the number of cells in each voxel (to evaluate, e.g., the
% front position):
ntypes = 2; % two cell types -- green and red
U = reshape(sum(X_series(:,1:ntypes,:,:),2), size(X_series,1), ...
size(X_series,3),size(X_series,4));

% the following then gives the front position as front_pos(sample, time):
% $$$ for t = 1:size(U,3)
% $$$   for s = 1:size(U,1)
% $$$     adof = find(U(s,:,t));
% $$$     front_pos(s,t) = mean(maxk(P(1,adof), nfront));
% $$$   end
% $$$ end
