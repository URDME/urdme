function URDMEtest(opt)
%URDMEtest Run all available URDME tests.
%   URDMEtest, by itself, runs all URDME tests.
%
%   URDMEtest('time') additionally reports statistics for the time
%   spent executing the individual tests.

% S. Engblom 2026-02-14 (opt added)
% S. Engblom 2019-11-14 (Minor revision)
% S. Engblom 2018-06-28

% option
report_time = false;
if nargin > 0
  if ischar(opt)
    if strcmpi(opt,'time')
      report_time = true;
    elseif ~strcmpi(opt,'notime')
      error('Unknown option.');
    end
  else
    error('Unknown option.');
  end
else
  opt = 'notime';
end
ok = 1;

% check that we are in the test-folder
path = mfilename('fullpath');
path = path(1:end-numel(mfilename)-1);
folder = pwd;
if ~strcmp(folder,path)
  warning('Tests should run from the test-folder.');
end

fprintf('\n\n*** Running all URDME tests... ***\n\n');
ftest = {'spin' 'spin_aem' 'spin_ssa' 'spin_uds' ...
         'spin_subdiffusion' ...
         'examples' ...
         'scrub' ...
         'scrub_subdiffusion' 'scrub_neuron' 'scrub_DLCM' 'scrub_hes1'};
oktest = zeros(1,numel(ftest));
timetest = zeros(1,numel(ftest));
for i = 1:numel(ftest)
  timer = tic; % (feval below might use another tic...toc)
  oktest(i) = feval(ftest{i},[],opt);
  timetest(i) = toc(timer);
  fprintf('\n');
end

ok = all(oktest);
if ok
  fprintf('\n\n*** All URDME tests passed. ***\n\n');
else
  for i = find(~oktest)
    fprintf(sprintf('\n\n*** URDME test ''%s'' failed. ***\n',ftest{i}));
  end
  fprintf('\n');
end

if report_time
  fprintf('Timings report:\n');

  % relative time spent
  reltimetest = timetest/sum(timetest);
  [ts,is] = sort(reltimetest,'descend');

  % report where 80% of the time was spent, in greedy order
  cumts = cumsum(ts);
  isend = find(cumts >= 0.8,1,'first');
  for i = 1:isend
    j = is(i);
    fprintf('  -Test ''%s'' took %2.1f%% of total time [%.1f min]\n', ...
            ftest{j},100*ts(i),timetest(j)/60);
  end
  fprintf('\n');
end
