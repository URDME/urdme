function allok = runtest(idstr,funs,funnames,varargin)
%RUNTEST General test facility.
%   OK = RUNTEST(IDSTR,FUNS,FUNNAMES,...) calls the functions in the
%   cell-vector FUNS, one by one, and displays appropriate
%   messages. FUNNAMES is a cell-vector with corresponding names of
%   the functions and IDSTR is an identifying string which appears
%   first in all messages produces by RUNTEST (use empty to supress
%   all such messages). Additional arguments, if any, are passed to
%   the functions.
%
%   Each function in FUNS should be written so that it returns 1 for
%   'passed' and zero for 'failed'.
%
%   OK = RUNTEST(IDSTR,FUNS,FUNNAMES,'time',...) additionally reports
%   statistics for the time spent executing the individual tests.
%
%   Example:
%     runtest('Medium tests (myfun)', ...
%       {@test1 @test2},{'Test #1' 'Test #2'});

% S. Engblom 2026-02-16 (time added)
% S. Engblom 2017-03-17 (Forked from stenglib, www.stenglib.org)
% S. Engblom 2013-12-03 (empty IDSTR, output OK)
% S. Engblom 2012-05-25 (Additional arguments)
% S. Engblom 2004-10-29

% input
ntest = numel(funs);
if numel(funnames) ~= ntest, error('Input does not match.'); end

% option for time statistics
report_time = false;
if nargin > 3
  opt = varargin{1};
  if ischar(opt)
    if strcmpi(opt,'time')
      report_time = true;
      varargin = varargin(2:end);
    elseif strcmpi(opt,'notime')
      report_time = false;
      varargin = varargin(2:end);
    end
    % otherwise ignore; pass as argument to test function
  end
end

% run tests
nf = 0;
allok = 1;
timetest = zeros(1,ntest);
for i = 1:ntest
  try
    tic,
    ok = feval(funs{i},varargin{:});
    timetest(i) = toc;
    allok = allok && ok;
    if ~ok
      if ~isempty(idstr)
        fprintf(1,'%s: %s failed.\n',idstr,funnames{i});
      end
      nf = nf+1;
    else
      if ~isempty(idstr)
        fprintf(1,'%s: %s passed.\n',idstr,funnames{i});
      end
    end
  catch
    allok = 0;
    if ~isempty(idstr)
      fprintf(1,'%s: Error caught in %s.\n%s\n', ...
              idstr,funnames{i},lasterr);
    end
    nf = nf+1;
  end
end

% concluding diagnostics
if ~isempty(idstr)
  if nf == 0
    fprintf(1,'%s passed: %d test(s).\n',idstr,ntest);
  else
    fprintf(1,'%s failed: %d test(s) passed, %d failed.\n',idstr,ntest-nf,nf);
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
      fprintf('  -Test ''%s'' took %2.1f%% of total time [%2.1f sec]\n', ...
              funnames{j},100*ts(i),timetest(j));
    end
    fprintf('\n');
  end
end
