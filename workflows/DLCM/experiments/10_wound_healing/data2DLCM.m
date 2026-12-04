%DATA2DLCM Maps cell position data to DLCM mesh.
%   Takes cell positions and translates them into number of cells per
%   voxels in a dual mesh

% E. Blom 2025-10-15

%% (1) Leah's data, extract essentials

% read file
file_N = 3; % file_number: [1, 2, 3, 4, 5]
file_ext = "C" + file_N + "_19324"; % file to read
M = readmatrix("Results " + file_ext + ".csv");

isl2r = true; % left2right movement; otherwise mirror x axis below!
% check if movement is left-to-right
if any(file_N == [1, 3, 5])
  % [C1 C3 C5] are right-left
  isl2r = false; 
end

% data indices
time_index = 3; % (4 for MSD) (3 for CN)
x_index = 6;    % (5 for MSD) (6 for CN)
y_index = 7;    % (6 for MSD) (7 for CN)
type_index = 8;

x_max = max(M(:,x_index));
y_max = max(M(:,y_index));

% normalize cell positions to fit within [-1,1 -0.85,0.85]
M(:,x_index) =  M(:,x_index)./x_max; % normalize
M(:,y_index) =  M(:,y_index)./y_max; % --
M(:,x_index) =  2*M(:,x_index)-1; % stretch to [-1, 1]
M(:,y_index) =  2*M(:,y_index)-1; % stretch to [-1, 1]
M(:,y_index) =  0.85*M(:,y_index); % stretch to [0.85, 0.85]

% flip x-axis if movement is right-to-left
if ~isl2r
  M(:,x_index) = -M(:,x_index);
end

% cell positions now given by [M(:, x_index), M(:, y_index)]
% but we must still distinguish time. Naively plotting now
% just gives all cells at all points in time:
% $$$ plot(M(:,x_index),M(:,y_index), '*', 'color', 'red' )

tmax = max(M(:,time_index)); % final time step
[i, j] = find(M(:,time_index)==1:tmax); % time map, for plotting

% Uncomment to visualise cell positions through M at time t:
% $$$ t = 1;
% $$$ plot(M(i(j==t),x_index),M(i(j==t),y_index), '*', 'color', 'red' )

%% (2) Visualise data over the grid
% For better visuals, we plot the cells over a computational grid
% with maximum 2 cells in each voxel (as used in the paper)

% construct mesh
[P,E,T,gradquotient] = basic_mesh(2,23);

[V,R] = mesh2dual(P,E,T,'voronoi');
[nani, nanj] = find(isnan(R));      % used below to 'filter' out the NaNs

% find number of points within each mesh voxel
for t = 1:tmax+1
  for v = 1:size(R,1) % for all voxels
    ridx = 1:6; % indices of R(v,:)
    if ismember(v,nani)
      ridx = 1:nanj-1;
    end
      [in, on] = inpolygon(M(i(j==t),x_index),M(i(j==t),y_index), ...
        V(R(v,ridx),1), V(R(v,ridx),2));
    if sum(on)
      error('cell on voxel line! Will be counted twice')
    end
      U(t,v) = sum(inpolygon(M(i(j==t),x_index),M(i(j==t),y_index), ...
        V(R(v,ridx),1), V(R(v,ridx),2)));
  end
end

% plot at time t:
t = 1;
clf,
patch('Faces',R(:,:),'Vertices',V,'FaceVertexCData',U(t,:)', ...
'FaceColor','flat', 'EdgeColor','none');
hold on
% plot all cells red
plot(M(i(j==t),x_index),M(i(j==t),y_index), '*', 'color', 'red' )

% uncomment to save cell data in U as:
% $$$ save("celldata_" + file_ext + ".mat","U")
% This is used in wound_healing.m by load("celldata_C" + N + "_19324.mat"),
% to set the initial configuration of cells in voxels per simulation

return;

% animate and save to gif
Mov = struct('cdata',{},'colormap',{});
for t = 1:tmax
clf,
patch('Faces',R(:,:),'Vertices',V,'FaceVertexCData',U(t,:)', ...
'FaceColor','flat', 'EdgeColor','none');
hold on
% plot all cells red
plot(M(i(j==t),x_index),M(i(j==t),y_index), '*', 'color', 'red' )
% then plot all greens on top
plot(M(i(j==t),x_index).*(M(i(j==t),type_index)), ...
  M(i(j==t),y_index).*(M(i(j==t),type_index)), '*', 'color', 'green' )

drawnow
pause(0.5)
Mov(t) = getframe(gcf);
end

return;
% uncomment to save as gif:
%movie2gif(Mov,{Mov([1:2 end]).cdata},'data_to_DLCM.gif', ...
%'delaytime',0.75,'loopcount',0);

%% (3) import and visualize pure cell spatial data

tiff_file= 'Control 2.tif';     % visualise data from tif-file
tiffInfo = imfinfo(tiff_file);
numFrames=numel(tiffInfo);  % Number of frames in the tiff file
k = 1;   % which frame to use
x=imread(tiff_file,k); % Reading the tiff file frame-by-frame
x=double(x);      % convert from uint16 to double, is ok?
x=x./max(x(:));   % normalize

% plot as surface
[X, Y] = meshgrid(linspace(-1,1,size(x,1)),linspace(-0.85,0.85,size(x,1)));
s = surf(X,Y,x-max(x(:)));
s.EdgeColor = 'none';
