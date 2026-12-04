%CELL_CYCLE_DYNAMICS Visualise cell cycle progression.
%   Visualises the number of cells per cycle stage over time
%   in silico vs. in vitro. Two sets of experiments are possible:
%   initially random cell states; initially leftmost/rightmost cells are 
%   in the "green" cell state the rest in the "red" state.

% E. Blom 2026-02-05

%% Plot Figs 4 or 5

% which experiments to plot (based on IC of cell states)
% uniform_ic = true:  uniformly random cell states
% uniform_ic = false: left/right split of cell states
uniform_ic = true; 
if uniform_ic
  % Article figure 4:
  xtiles = 2;
  ytiles = 2;
  nloop = 3;
else 
  % Article figure 5:
  xtiles = 2;
  ytiles = 1;
  nloop = 2;
end

% define figure layout
t = tiledlayout(ytiles, xtiles, 'tilespacing', 'tight', 'padding', 'tight');

if uniform_ic
  nexttile(1:2)
  nexttile_number = 3;
  file_str = ["iii", "i", "ii"];
  fig_str = file_str;
else
  nexttile(1)
  nexttile_number = 2;
  file_str = ["iii_greensleft", "iii_greensright"];
  fig_str = ["a", "b"];
end

% plot full figure depending on IC
for nn = 1:nloop

  load("Case_"+file_str(nn)+"_100S_TEST.mat")

  time = 1:140;

  S = size(green,1); % recall number of samples

  % uncomment to get mean +- std of number of cells in G1 & G2 stages
  % from X_series:
  % $$$ red = reshape(sum(X_series(:,1,:,time),3), S, numel(time));
  % $$$ green = reshape(sum(X_series(:,2,:,time),3), S, numel(time));

  green_frac = mean(green./(green+red)); % get as fraction
  red_frac = mean(red./(green+red));     % --
  green_frac_std = std(green./(green+red));
  red_frac_std = std(red./(green+red));
  % approximate uncertainty propagation
  % s_f = sqrt((df/dx)^2 * s_x^2 + (df/dy)^2 * s_y^2)
  % example: u(red,green) = green/(red+green)
  % u_green = r/(r+g)^2; u_red = -g/(r+g)^2 (and similarly for red)
  % g_frac_std_fun = ...
  %   @(g,r,g_std,r_std)sqrt((r./(g+r).^2).^2.*g_std.^2 + (g./(g+r).^2).^2.*r_std.^2);
  % r_frac_std_fun = ...
  %   @(g,r,g_std,r_std)sqrt((g./(g+r).^2).^2.*g_std.^2 + (r./(g+r).^2).^2.*r_std.^2);
  % u_g = red./(red+green).^2;    % u(r,g) = g/(g+r)
  % u_r = -green./(red+green).^2;
  % v_g = -u_r;                   % v(r,g) = r/(g+r)
  % v_r = -u_g;
  %green_frac_std = g_frac_std_fun(green,red,green_std,red_std);
  %red_frac_std = r_frac_std_fun(green,red,green_std,red_std);

  tscale = 12/140; % display ito hours
  plot(tscale*time, green_frac, 'g', 'linewidth', 2)
  hold on
  errorshade(tscale*time, green_frac - green_frac_std, green_frac + green_frac_std)
  plot(tscale*time, red_frac, 'r', 'linewidth', 2)
  hold on
  errorshade(tscale*time, red_frac - red_frac_std, red_frac + red_frac_std)

  xlabel('Time [hours]', 'interpreter', 'latex')
  ylabel('Fraction of cells', 'interpreter', 'latex')
  axis([-0.2 12.3 0.25 0.75])

  % (2) Bulk data of cell cycle

  y2g = true; % count yellow cells as green

  clear red_data
  clear green_data
  n=1;
  for s = 1:5 % all five controls for 19.3.24
    % compare with data
    M = readmatrix("Fucci Summary Table_19324_C" + s + ".csv");
    red_data(n,:) = M(7:10,3);
    green_data(n,:) = M(7:10,4) + y2g*M(7:10,5);
    n = n+1;
  end
  % ... next dataset ...
  % uncomment to inlcude these data (article does not!):
  % $$$ for s = 1:0 % all three controls for 21.3.24 (right2left)
  % $$$   % compare with data
  % $$$   M = readmatrix("Fucci Summary Table_21324_C" + s + ".csv");
  % $$$   red_data(n,:) = M(7:10,3);
  % $$$   green_data(n,:) = M(7:10,4) + y2g*M(7:10,5);
  % $$$   n = n+1;
  % end

  % get as ratio of green to red
  green_frac_data = green_data./(green_data+red_data);
  red_frac_data = red_data./(green_data+red_data);
  green_data_mean = mean(green_frac_data);
  red_data_mean = mean(red_frac_data);

  % approximate propagated error into the fractions
  green_data_std = std(green_frac_data);
  red_data_std = std(red_frac_data);

  tspan = tscale*[1 round(140/24*8) round(140/24*16) round(140/24*24)];

  errorbar(tspan, ...
    green_data_mean, green_data_std, 'ks', 'MarkerEdgeColor', ...
    graphics_color('bluish green'), 'MarkerFaceColor', ...
    graphics_color('bluish green'), 'MarkerSize', 12)
  hold on
  errorbar(tspan, ...
    red_data_mean, red_data_std, 'ks', 'MarkerEdgeColor', ...
    graphics_color('vermillion'), 'MarkerFaceColor', ...
    graphics_color('vermillion'), 'MarkerSize', 12)
  % uncomment to plot individual data (if needed):
  % $$$ plot(tspan, ...
  % $$$  green_frac_data, 'g-*', 'markersize', 15)
  % $$$ plot(tspan, ...
  % $$$ red_frac_data, 'r-*', 'markersize', 15)

  xlabel('Time [hours]', 'interpreter', 'latex')
  if nn == 1
    legend('m', 'g', 'interpreter', 'latex')
  elseif nn == nloop
    set(gca,'YTick',[])
    ylabel('')
  end
  axis([-0.2 12.3 0.25 0.75])
  text(0.25,+0.7,0, "$"+fig_str(nn)+")$", 'Interpreter','latex')

  set(gca, 'fontname', 'Roman', 'FontSize', 10.0)
  set(gca,'TickLabelInterpreter', 'latex');

  if nn < nloop
    nexttile(nexttile_number)
    nexttile_number = nexttile_number + 1;
  end
end

% post-process figure
set(gcf,'PaperPositionMode','auto');
set(gcf,'Position',[100 100 400 240]);

% tweak these parameters to fully remove figure whitespace...
t.Position = [0.085 0.15 0.905 0.845];  % left, bottom, right, top
