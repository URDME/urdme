function ok = examples(ix,opt)
%EXAMPLES Tests for URDME.

% S. Engblom 2026-02-24 (moved help-texts here)
% S. Engblom 2017-05-09 (removed Comsol dependencies)
% S. Engblom 2017-03-17 (morphogenesis3D)
% S. Engblom 2017-03-14 (mincde)
% S. Engblom 2017-03-09 (morphogenesis)
% S. Engblom 2017-02-19

% check that we are in the test-folder
path = mfilename('fullpath');
path = path(1:end-numel(mfilename)-1);
folder = pwd;
if ~strcmp(folder,path)
  warning('Tests should run from the test-folder.');
end

ftests = {@l_example0 ...
          @l_example1 @l_example2 @l_example3 @l_example4 @l_example5 ...
          @l_example6 @l_example7};
stests = {'Example #0/help texts' ...
          'Example #1/annihilation' 'Example #2/annihilation2D' ...
          'Example #3/basic' 'Example #4/morphogenesis2D' ...
          'Example #5/morphogenesis3D' 'Example #6/mincde' ...
          'Example #7/Lotka-Volterra'};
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
    else
      ix = ix+1; % zero-offset
    end
    % opt = {'notime' | 'time'} parsed by runtest
end
ok = runtest('EXAMPLES (URDME)',ftests(ix),stests(ix),opt);

%-------------------------------------------------------------------------------
function ok = l_example0
%L_EXAMPLE0 Run help texts, should simply not crash...

ok = 1;

% NSM
str = help('nsm');
i = findstr(str,'Example:');
j = findstr(str,'See also');
eval(str(i+8:j-1)); % eval what is in between

% AEM
str = help('aem');
i = findstr(str,'Example:');
j = findstr(str,'See also');
eval(str(i+8:j-1));

% SSA, but this actually runs the UDS-solver too:
str = help('ssa');
i = findstr(str,'Example:');
j = findstr(str,'See also');
eval(str(i+8:j-1));

% UDS, but this actually runs the NSM-solver too;
str = help('uds');
i = findstr(str,'Example:');
j = findstr(str,'See also');
eval(str(i+8:j-1));

% BASIC_MESH:
str  = help('basic_mesh');
i = findstr(str,'Example:');
j = findstr(str,'See also');
eval(str(i+8:j-1));

% DLCM:
str  = help('dlcm');
i = findstr(str,'Example:');
j = findstr(str,'See also');
eval(str(i+8:j-1));

% DLCM2URDME:
str  = help('dlcm2urdme');
i = findstr(str,'Example:');
j = findstr(str,'See also');
eval(str(i+8:j-1));

% DT_OPERATORS:
str  = help('dt_operators');
i = findstr(str,'Example:');
j = findstr(str,'See also');
eval(str(i+8:j-1));

% MAP:
str  = help('map');
i = findstr(str,'Example:');
j = findstr(str,'See also');
eval(str(i+8:j-1));

% MESH2DUAL:
str  = help('mesh2dual');
i = findstr(str,'Example:');
j = findstr(str,'See also');
eval(str(i+8:j-1));

% RPARSE/RPARSE_INLINE
str = help('rparse');
i = findstr(str,'Examples:');
j = findstr(str,'See also');
eval(str(i+9:j-1));
unix('rm bimol.c');
str = help('rparse_inline');
i = findstr(str,'Examples:');
j = findstr(str,'See also');
eval(str(i+9:j-1));

% SEQEXPAND
str = help('seqexpand');
i = findstr(str,'Examples:');
eval(str(i+9:end));

% URDME_VALIDATE_MODEL
str = help('urdme_validate_model');
i = findstr(str,'Example:');
j = findstr(str,'See also');
try
  eval(str(i+9:j-1));
  ok = 0;
catch
  msg = 'Reaction #2 may produce negative states.';
  le = lasterr;
  ok = ok && ...
       strcmp(le(end-numel(msg)+1:end),msg);
end
unix('rm test.c');

close all;

%-------------------------------------------------------------------------------
function ok = l_example1
%L_EXAMPLE1 Annihilation.

wd = pwd;
cd ../../examples/annihilation
ok = 1;
plotting_off = true;
annihilation_run;

ma = 1e2*[5.684618722554892 5.120565229540920 0 0]';
mb = 1e2*[0 0 4.260109840319362 4.826490738522955]';
ok = ok && norm(mean_A([1 2 end-1 end])-ma,inf) < 1e-5;
ok = ok && norm(mean_B([1 2 end-1 end])-mb,inf) < 1e-5;
unix('rm mexnsm*.mex*'); % cleanup
cd(wd);

%-------------------------------------------------------------------------------
function ok = l_example2
%L_EXAMPLE2 Annihilation 2D, requires PDE Toolbox.

wd = pwd;
cd ../../examples/annihilation
ok = 1;
plotting_off = true;
annihilation2D_run;

% it is difficult to test in a good way across different platforms:
ok = ok && sum(umod.U(1:2:end,end).*(umod.sd == 3)) <= 15;
ok = ok && sum(umod.U(2:2:end,end).*(umod.sd == 1)) <= 15;
unix('rm mexnsm*.mex*'); % cleanup
cd(wd);

%-------------------------------------------------------------------------------
function ok = l_example3
%L_EXAMPLE3 Basic. This test uses a Comsol Livelink, if present.

wd = pwd;
cd ../../examples/basic
ok = 1;
plotting_off = true;
basic_run;

Z_series_fastDiff = sum(Z_series_fastDiff);
Z_series_fastDiff = Z_series_fastDiff([1:2 end-1:end]);
Z_series_slowDiff = sum(Z_series_slowDiff);
Z_series_slowDiff = Z_series_slowDiff([1:2 end-1:end]);
% it is difficult to test in a good way across different platforms:
%ok = ok && all(Z_series_fastDiff == [0    14    38    34]);
%ok = ok && all(Z_series_slowDiff == [0    11    33    34]);
% cleanup
unix('rm mexnsm*.mex*');
unix('rm basic.c');
cd(wd);

%-------------------------------------------------------------------------------
function ok = l_example4
%L_EXAMPLE4 Morphogenesis, requires PDE Toolbox.

wd = pwd;
cd ../../examples/morphogenesis
ok = 1;
plotting_off = true;
tspan = 0:0.1:1;
morphogenesis2D_run;
% cleanup
unix('rm mexnsm*.mex*');
unix('rm schnakenberg.c');
unix('rm brusselator.c');
cd(wd);

%-------------------------------------------------------------------------------
function ok = l_example5
%L_EXAMPLE5 Morphogenesis 3D. This test uses a Comsol Livelink, if present.

wd = pwd;
cd ../../examples/morphogenesis
ok = 1;
plotting_off = true;
tspan = 0:0.1:1;
morphogenesis3D_run;
% cleanup
unix('rm mexnsm*.mex*');
unix('rm schnakenberg.c');
cd(wd);

%-------------------------------------------------------------------------------
function ok = l_example6
%L_EXAMPLE6 MinCDE. This test uses a Comsol Livelink, if present.

wd = pwd;
cd ../../examples/mincde
ok = 1;
plotting_off = true;
tspan = 0:0.1:1;
mincde_run;
% cleanup
unix('rm mexnsm*.mex*');
unix('rm fange.c');
cd(wd);

%-------------------------------------------------------------------------------
function ok = l_example7
%L_EXAMPLE7 Lotka-Volterra.

wd = pwd;
cd ../../examples/Lotka_Volterra
ok = 1;
plotting_off = true;
tspan = 0:0.1:10;
LV_run;
% cleanup
unix('rm mexnsm*.mex*');
cd(wd);

%-------------------------------------------------------------------------------
