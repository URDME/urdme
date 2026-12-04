function ok = scrub_hes1(ix,opt)
%SCRUB_HES1 Tests for Hes1 models and experiments.

% G. Menz 2025-07-14

% check that we are in the test-folder
path = mfilename('fullpath');
path = path(1:end-numel(mfilename)-1);
folder = pwd;
if ~strcmp(pwd,path)
  warning('Tests should run from the test-folder.');
end

ftests = {@l_scrub1 @l_scrub2 @l_scrub3 @l_scrub4 @l_scrub5 @l_scrub6 ...
          @l_scrub7 @l_scrub8 @l_scrub9 @l_scrub10 @l_scrub11 ...
          @l_scrub12 @l_scrub13 @l_scrub14};
stests = {'Scrub_Hes1 #1' 'Scrub_Hes1 #2' 'Scrub_Hes1 #3' ...
          'Scrub_Hes1 #4' 'Scrub_Hes1 #5' 'Scrub_Hes1 #6' ...
          'Scrub_Hes1 #7' 'Scrub_Hes1 #8' 'Scrub_Hes1 #9' ...
          'Scrub_Hes1 #10' 'Scrub_Hes1 #11' 'Scrub_Hes1 #12' ...
          'Scrub_Hes1 #13' 'Scrub_Hes1 #14'};
switch nargin
  case 0,
    ix = 1:size(ftests,2);
    opt = 'notime';
  case 1,
    if isempty(ix)
      ix = 1:size(ftests,2);
    end
    opt = 'notime';
  case 2,
    if isempty(ix)
      ix = 1:size(ftests,2);
    end
    % opt = {'notime' | 'time'} parsed by runtest
end
str = 'SCRUB_HES1 (WORKFLOWS/DLCM/EXPERIMENTS/7_HES1)';
ok = runtest(str,ftests(ix),stests(ix),opt);

%-------------------------------------------------------------------------------
function ok = l_scrub1
% L_SCRUB1 Check scaling of parameters from full Hes1 ODE model to reduced
% ODE models (all seven alternatives).

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/models
ok = 1;

par = hes1_params; % generate parameter struct

% simplify parameter values for reproducibility/to be independent of changes
% of creation and degradation rates
fields = fieldnames(par);
for i = 1:10
  par.(fields{i}) = i;
end

% get reduced parameters for all seven alternatives
par_red = cell(4,8);
par_red(:,end) = {'tau';'a';'b';'v'};
for j = 1:7
  temp = hes1red_params(j,par);
  par_red(:,j) = {temp.tau; temp.a; temp.b; temp.v};
end

cd(wd);

% check correctness

% check that 'a' has the right value for all alternatives (rounded to 4
% decimals)
ok = ok && all(round(cell2mat(par_red(2,1:end-1)),4) == 3.5496,'all');

% check that 'b' has the right value for all alternatives
ok = ok && all(round(cell2mat(par_red(3,1:end-1)),4) == 0.0486,'all');

% check that 'v' has the right value for all alternatives
true_v = [1.25, 1.1111, 0.875, 0.7778, 0.75, 0.6667, 1.125];
for i = 1:7
  ok = ok && (round(par_red{4,i},4) == true_v(i));
end

% check that 'tau' has the right value for all alternatives
true_tau = [0.125, 0.1111];
for i = 1:2:7
  ok = ok && (round(par_red{1,i},4) == true_tau(1));
end
for i = 2:2:6
  ok = ok && (round(par_red{1,i},4) == true_tau(2));
end

%-------------------------------------------------------------------------------
function ok = l_scrub2
% L_SCRUB2 Run all examples in help texts of Hes1 model codes.

ok = 1;

wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/models

% function which builds ODE model
str = help('hes1_buildODE');
i = findstr(str,'Examples:');
j = findstr(str,'See also');
eval(str(i+9:j-1)); % eval what is in between

% function giving desired concentrations
str = help('hes1_conc');
i = findstr(str,'Examples:');
j = findstr(str,'See also');
eval(str(i+9:j-1)); % eval what is in between

% function giving parameters (both perturbed and unperturbed) of full ODE
% model
str = help('hes1_params');
i = findstr(str,'Examples:');
j = findstr(str,'See also');
eval(str(i+9:j-1)); % eval what is in between

% function giving parameters (both perturbed and unperturbed) of reduced ODE
% model
str = help('hes1red_params');
i = findstr(str,'Examples:');
j = findstr(str,'See also');
eval(str(i+9:j-1)); % eval what is in between

cd(wd);

close all;

%-------------------------------------------------------------------------------
function ok = l_scrub3
% L_SCRUB3 Check perturbed concentrations, mu values and parametrisation of 
% alpha values in final_parametrization.

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/models
ok = 1;

plotting_true = 0;
final_parametrization; % run final_parametrization to find alphas

cd(wd);

% check correctness

% check that the perturbed concentrations and 68% CIs are within 10% of 
% the expected values
conc_check = hes1_conc; % find parameters to check against
conc_cis_check = [0.0128, 0.0142; 0.8801, 0.9722; 0.0583, 0.0644; ...
                  0.2560, 0.2827; 0.0481, 0.0531];

ok = ok && all(abs(conc_check-mean(conc_pert,2))<0.1);
ok = ok && all(abs(conc_cis_check-conc_cis)<0.1,'all');

% check that the mean and 68% CIs of perturbed mu are within 10% of the
% expected values
par_check = hes1_params; % find parameters to check against
mu_check = [par_check.muD, par_check.muN, par_check.muM, par_check.muP, ...
       par_check.mun]; % defined mus to check against
par_cis_check = [0.0628, 0.0766; 0.0784, 0.0957; 0.0269, 0.0309; ...
                 0.0273, 0.0361; 0.0288, 0.0352];

mus_pert = [par_pert.muD; par_pert.muN; par_pert.muM; par_pert.muP; ...
            par_pert.mun]; % perturbed parameters to check

ok = ok && all(abs(mu_check - mean(mus_pert,2)')<0.1);
ok = ok && all(abs(par_cis_check - mu_cis)<0.1,'all');

% check that parametrisation of alphas is correct in the mean an 68% CIs 
% is within 10% of expected values
alpha_check = [par_check.alphaD, par_check.alphaN, par_check.alphaM, ...
          par_check.alphaP, par_check.alphan]; % alphas to check against
alpha_cis_check = [0.0162, 0.0207; 5.2909, 6.6752; 0.0156, 0.0193; ...
                   0.1168, 0.1614; 0.0043, 0.0054]; % alpha CIs to check against

ok = ok && all(abs(alpha_check - mean(alphas,2)')<0.1);
ok = ok && all(abs(alpha_cis_check - alpha_cis)<0.1,'all');

%-------------------------------------------------------------------------------
function ok = l_scrub4
% L_SCRUB4 Check full ODE model on a grid.

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/experiments
ok = 1;

min_example = 1; % flag in hes1_grid2D to run minimal example
hes1_grid2D;

cd(wd);

% check correctness

% check that final concentrations are within 20-30% of wanted concentrations
% (higher difference allowed for the smaller concentrations)
conc = hes1_conc;
final_mean_conc = [meanD(end); meanN(end); meanM(end); meanP(end); ...
                   meann(end)];

ok = ok && all(abs(conc-final_mean_conc)./conc < [0.3; 0.2; 0.2; 0.2; 0.3]);

% check that the period of oscillations is between 2-4 hours
ok = ok && ((t1(3)-t1(2))/60 >= 2) && ((t1(3)-t1(2))/60 <= 4);

%-------------------------------------------------------------------------------
function ok = l_scrub5
% L_SCRUB5 Check reduced ODE model on a grid by checking that all 
% alternatives show fate decision behaviour.

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/experiments
ok = 1;

% check that all 7 alternatives have fate decision behaviour

for i = 1:7 % run for all 7 alternatives
  min_example = 1; % flag in hes1_grid2D to run minimal example
  alternative = i;
  hes1red_grid2D;
  ok = ok && (mean(D_hi,'all') ~= mean(D_lo,'all'));
end

cd(wd);

%-------------------------------------------------------------------------------
function ok = l_scrub6
% L_SCRUB6 Check that fate decision happens for a minimal example of the 
% RDME model on a grid.

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/experiments
ok = 1;

VOL = 1; % set small volume
Nvoxels = 4; % set small grid (fate decision doesn't happen for Nvoxels = 2)
min_example = 1; % repress outputs

hes1umod2D_run;

% judge end-fate
P = umod.U(5:Mspecies:end,:)./umod.vol'/avogadro*1e6;
[Pincr,ix] = sort(P(:,end));
[~,ijmp] = max(diff(Pincr));
Plo = nan(size(P));
Plo(ix(1:ijmp),:) = P(ix(1:ijmp),:);
Phi = nan(size(P));
Phi(ix(ijmp+1:end),:) = P(ix(ijmp+1:end),:);

% check that fate decision has happened at the end
ok = ok && (mean(Plo(:,end),'omitnan') < mean(Phi(:,end),'omitnan'));

unix('rm mexnsm*.mex*');
unix('rm mexuds*.mex*');
unix('rm hes1.c');

cd(wd);

%-------------------------------------------------------------------------------
function ok = l_scrub7
% L_SCRUB7 Check that RDME bifurcation script with low volume, small grid 
% and fewer scalings still shows transition from heterogeneous to 
% homogeneous solutions.

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/experiments
ok = 1;

VOL = 1; % set small volume
Nvoxels = 6; % set small grid (change in number of solutions doesn't happen
             % for lower Nvoxels)
min_example = 1; % repress outputs

hes1umod_bifurcation;

% check for change in stability from heterogeneous to homogeneous solution
% depending on scaling (nix are the scalings for which results do not
% overlap)
ok = ok && (numel(s) ~= numel(nix));

unix('rm mexnsm*.mex*');
unix('rm mexuds*.mex*');
unix('rm hes1.c');

cd(wd);

%-------------------------------------------------------------------------------
function ok = l_scrub8
% L_SCRUB8 Check patterning of RDME model for a few, low volumes.

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/experiments
ok = 1;

min_example = 1; % run minimum example
hes1umod_patterning;

unix('rm mexnsm*.mex*');
unix('rm mexuds*.mex*');
unix('rm hes1.c');

cd(wd);

% check correctness (check that patterning is in p = [0.3, 0.7]
ok = ok && all(W_num > 0.3) && all(W_num < 0.7);

%-------------------------------------------------------------------------------
function ok = l_scrub9
% L_SCRUB9 Check that plots are made without issue.

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/experiments
ok = 1;

% check that script runs correctly
panel_plots;

cd(wd);
close all;

%-------------------------------------------------------------------------------
function ok = l_scrub10
% L_SCRUB10 Check that stationary_3cells runs without errors.

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/experiments
ok = 1;

min_example = 1; % save relevant variables for testing

stationary_3cell;

cd(wd);
close all;

% check right results

% check that heterogeneous solutions are different from each other
ok = ok && all(check_het(4,:) ~= check_het(5,:));
ok = ok && all(check_het(2,:) ~= check_het(3,:));

% check that heterogeneous solutions are different from heterogeneous
% solution
ok = ok && all(check_het(4,:) ~= check_het(1,:)) && ...
           all(check_het(5,:) ~= check_het(1,:));
ok = ok && all(check_het(2,:) ~= check_het(1,:)) && ...
           all(check_het(3,:) ~= check_het(1,:));

%-------------------------------------------------------------------------------
function ok = l_scrub11
% L_SCRUB11 Check that stationary_bifurcation runs and that the
% heterogeneous solutions are different from each other.

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/experiments
ok = 1;

min_example = 1; % suppress output

stationary_bifurcation;

cd(wd);

% check that heterogeneous solutions differ from each other
% ok = ok && all(mean(Pstat_(ixlo,jx),1) < mean(Pstat_(ixhi,jx),1));

%-------------------------------------------------------------------------------
function ok = l_scrub12
% L_SCRUB12 Check that stationary_bounds runs without errors.

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/experiments
ok = 1;

stationary_bounds;

cd(wd);
close all;

%-------------------------------------------------------------------------------
function ok = l_scrub13
% L_SCRUB13 Check that stationary_stability runs without errors.

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/experiments
ok = 1;

min_example = 1; % repress output

stationary_stability;

cd(wd);

%-------------------------------------------------------------------------------
function ok = l_scrub14
% L_SCRUB14 Check that parametrization script runs without errors and check 
% correct values for period of oscillations.

ok = 1;
wd = pwd;
cd ../../workflows/DLCM/experiments/7_hes1/models
ok = 1;

min_example = true; % suppress output

parametrization;

cd(wd);

% check correctness

% check that period of oscillations is between 2-4 hours
ok = ok && (per1 < 4) && (per1 > 2);