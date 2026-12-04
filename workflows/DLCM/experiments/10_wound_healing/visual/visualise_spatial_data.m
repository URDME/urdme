%VISUALISE_SPATIAL_DATA Visualise the data-DLCM mapping.
%   Visualise the spatial distribution of cells and how they're mapped to
%   the DLCM mesh. Fig. 1 in article.

% E. Blom 2026-02-19

%% (0) Load DLCM cells & data
load wh_sidebyside_exp.mat % DLCM simulation with IC drawn from data...
X = umod.U(:,:,:);

tiff_file = 'Control 2_19324.tif'; % ... represented in this tif-file
tiffInfo = imfinfo(tiff_file);
numFrames=numel(tiffInfo);

% shift and zoom in on interesting parts of the image
zoomf = 0.5; % zoom in on images to reduce clutter
x_shift = 0.15; % move image closer to population edge to visualise it
y_shift = -0.05; 

% Uncomment to create a gif animation of the DLCM sim & data, side-by-side
% $$$ Mov = struct('cdata',{},'colormap',{});
n = 1;
for i = 2 % $$$ (1:4:numFrames)+1
  %% (1a) start by plotting the data cells
  tt = tiledlayout(1, 3, 'tilespacing', 'none', 'padding', 'tight');

  % Previous black-white image:
  x=imread(tiff_file,i); % Reading the tiff file frame-by-frame
  x=double(x);      % convert from uint16 to double
  x=x./max(x(:));   % normalize
  % get the other cell types also, and add together
  y=imread(tiff_file,i+1); % Reading the tiff file frame-by-frame
  y=double(y);      % convert from uint16 to double
  y=y./max(y(:));   % normalize

  XX = linspace(-1,1.55,size(x,2));
  YY = linspace(-0.866,0.866,size(x,2));

  % Using Leah's image
  nexttile
  img = imread('Control 2 Frame 1 cropped and processed.png');
  jmg = imresize(img, [175 134]); % resize slightly to match other figures
  imshow(jmg)
  %imshow(img)
  text(20,17,0, "$a)$", 'color', 'white', 'Interpreter','latex')

  %% (1b) number of data cells in overlay mesh

  nexttile

  % remake previous cell data, but add mesh and points for each cell
  sx = surf(XX,YY,x+y-max(max(x+y)), 'EdgeColor', 'none', 'FaceAlpha', 1);
  view(2)
  axis(zoomf*[-0.9+x_shift-0.075 0.5+x_shift -0.866+y_shift 0.866+y_shift]) 
  caxis([-2.25 -1])

  colormap('gray')

  hold on
  patch('Faces',R(:,:),'Vertices',V, ...
  'FaceColor','none', 'EdgeColor',2*[0.3 0.3 0.3], 'linewidth', 0.5);
  axis off

  M = readmatrix("Results C2_19324.csv");

  time_index = 3; % (4 for MSD) (3 for CN)
  x_index = 6;    % (5 for MSD) (6 for CN)
  y_index = 7;    % (6 for MSD) (7 for CN)

  tmax = max(M(:,time_index)); % final time step (DATA)
  [ix, jx] = find(M(:,time_index)==1:tmax); % time steps in position 4 (3 for C1.files)

  % Construct mesh
  Nvoxels = 23;
  [P,E,T,gradquotient] = basic_mesh(2,Nvoxels); % 2 = hexagonal

  [V,R] = mesh2dual(P,E,T,'voronoi');
  [nani, nanj] = find(isnan(R));      % used to 'filter' out the NaNs below

  x_max = max(M(:,x_index));
  y_max = max(M(:,y_index));

  % normalize cell positions to fit within [-1,1 -0.85,0.85]
  M(:,x_index) =  M(:,x_index)./x_max; % normalize
  M(:,y_index) =  M(:,y_index)./y_max; % normalize
  M(:,x_index) =  2*M(:,x_index)-1; % stretch to [-1, 1]
  M(:,y_index) =  2*M(:,y_index)-1; % stretch to [-1, 1]
  M(:,y_index) =  0.85*M(:,y_index); % stretch to [0.85, 0.85]

  % find number of points within each mesh voxel
  for t = 1:tmax+1
    for v = 1:size(R,1) % for all voxels
      ridx = 1:6; % indices of R(v,:)
      if ismember(v,nani)
        ridx = 1:nanj-1;
      end
      % count number of points inside (and on) each polygon (=voxel)
      [in, on] = inpolygon(M(ix(jx==t),x_index),M(ix(jx==t),y_index), ...
        V(R(v,ridx),1), V(R(v,ridx),2));
      if sum(on)
        error('Cell is on voxel line! Will be counted inside two voxels.')
      end
      % U holds number of cells in each voxel v, at time t
      U(t,v) = sum(inpolygon(M(ix(jx==t),x_index),M(ix(jx==t),y_index), ...
        V(R(v,ridx),1), V(R(v,ridx),2)));
    end
  end
  hold on
  % mark cell positions (obtained from image processing of previous tile)
  plot(M(ix(jx==1),x_index),M(ix(jx==1),y_index), 'o', 'MarkerFaceColor',...
    graphics_color('yellow'), 'MarkerEdgeColor', 'black', 'MarkerSize',5)
  axis off
  xline(0.345, 'linewidth', 4)
  text(-0.29,0.32,0, "$b)$", 'color', 'white', 'Interpreter','latex')

  %% (2) DLCM cells

  nexttile
    patch('Faces',R(:,:),'Vertices',V, ...    % grey bg and dual mesh
  'FaceColor','none', 'EdgeColor',0.5*[0.3 0.3 0.3], 'linewidth', 0.75);
  % visualise front edge of DLCM population, where BC is different
  % i.e., the edge between the domains W and V (wound and non-wound)
  hold on
  U = sum(X(2,:,i),1); 
  adof = find(U);
  VU_pos = mean(maxk(P(1,adof),10)); % mean x-pos of 10 foremost cells
  VU = (P(1,:)<VU_pos)';             % VU (visited voxels) = domain V
  patch('Faces',R(VU,:),'Vertices',V, ...
   'FaceColor', 0.75*[1 1 1], 'EdgeColor',0.5*[0.3 0.3 0.3]);

  % visualise the cells and the stage they're in
  patch('Faces',R(X(1,:,i)==1,:),'Vertices',V, ...
  'FaceColor',graphics_color('bluish green'), 'EdgeColor','none');
  patch('Faces',R(X(1,:,i)==2,:),'Vertices',V, ...
  'FaceColor',graphics_color('bluish green')-[0.0 0.15 0.15], 'EdgeColor','none');
  patch('Faces',R(X(2,:,i)==1,:),'Vertices',V, ...
  'FaceColor',graphics_color('vermillion'), 'EdgeColor','none');
  patch('Faces',R(X(2,:,i)==2,:),'Vertices',V, ...
  'FaceColor',graphics_color('vermillion')-[0.0 0.15 0], 'EdgeColor','none');
  plot(M(ix(jx==1),x_index),M(ix(jx==1),y_index), 'o', 'MarkerFaceColor',...
    graphics_color('yellow'),'MarkerEdgeColor', 'black', 'MarkerSize',5)

  axis off
  axis(zoomf*[-1+x_shift 0.52+x_shift -0.866+y_shift 0.866+y_shift])
  text(-0.29,0.32,0, "$c)$", 'color', 'black', 'Interpreter','latex')
  drawnow

  % Uncomment for gif animation
  % $$$ Mov(n) = getframe(gcf);

  n = n+1;
end

% Uncomment for gif animation
% $$$ movie2gif(M,{M([1:2 end]).cdata},'wh_side-by-side.gif', ...
% $$$ 'delaytime',0.1,'loopcount',0);

set(gcf,'PaperPositionMode','auto');
set(gcf,'Position',[100 100 400 174]);
set(gca, 'fontname', 'Roman', 'FontSize', 10.0)
set(gca,'TickLabelInterpreter', 'latex');

% Change these values to scale/crop the image to remove all whitespace
tt.Position = [0. 0. 1 1]; % left, bottom, right, top
