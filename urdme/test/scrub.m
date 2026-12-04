function ok = scrub(ix,opt)
%SCRUB Tests for URDME.

% S. Engblom 2026-02-24 (moved four slower spins here, moved help texts
%   to examples)
% S. Engblom 2024-04-11 (fresh set of scrub*.mat and advanced diffusion example)
% S. Engblom 2019-11-27 (Revision, inline propensities)
% S. Engblom 2017-02-18 (Revision, inline propensities)
% S. Engblom 2017-02-15 (Minor revision)
% P. Bauer 2012-08-31
% J. Cullhed 2008-08-08

% check that we are in the test-folder
path = mfilename('fullpath');
path = path(1:end-numel(mfilename)-1);
if ~strcmp(pwd,path)
  warning('Tests should run from the test-folder.');
end

ftests = {@l_scrub0 @l_scrub1 @l_scrub2 @l_scrub3 @l_scrub4 ...
          @l_scrub5 @l_scrub6 @l_scrub7 @l_scrub8};
stests = {'Scrub #0' 'Scrub #1' 'Scrub #2' 'Scrub #3' 'Scrub #4' ...
          'Scrub #5' 'Scrub #6' 'Scrub #7' 'Scrub #8'};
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
ok = runtest('SCRUB (URDME)',ftests(ix),stests(ix),opt);
unix('rm mexnsm*.mex*');
unix('rm mexaem*.mex*');
unix('rm mexuds*.mex*');
unix('rm mexssa*.mex*');

%-------------------------------------------------------------------------------
function ok = l_scrub0
%L_SCRUB0 Five cells with five reactions and four species.
%   D --> A, A+A --> B, B+B --> C, C+C --> A, A+B+C --> D.
%   Cubic reaction turned off for sd == 2.
%
%   Small model but multiple compilations, hence scrub (was a spin).

ok = 1;

% Create the model.
B = [ones(20,2) -3*ones(20,1) ones(20,4)];
B(9:12,1) = 0;
B(5:8,2) = 0;
B(13:16,2) = 0;
B(17:20,3) = 0;
B(9:12,4) = 0;
B(13:16,6) = 0;
D = spdiags(B,[-8 -4 0 4 8 12 16],20,20);
umod.D = D';

% Initial vector u0.
u0 = [30 30 0 3; 32 31 3 9; 3 3 10 40; 2 1 0 7; 10 10 10 10]';
umod.u0 = u0;

% Stochiometric matrix N in sparse format.
umod.N = sparse([1 0 0 -1; -2 1 0 0; 0 -2 1 0; 1 0 -2 0; -1 -1 -1 1]');

% Dependency graph G in sparse format.
umod.G = sparse([0 0 0 1 1 0 0 0 1;
                 1 0 0 0 1 1 0 1 1;
                 0 1 0 0 0 1 1 0 1;
                 0 0 1 0 0 0 1 1 1;
                 1 1 1 0 1 1 1 1 1]);

% Output times tspan.
umod.tspan = [0:0.1:10];

% Other input. cell, vol, pos and sd.
umod.vol = ones(1,size(u0,2));
sd = ones(1,size(u0,2));
sd(5) = 2;
umod.sd = sd;

umod = urdme(umod,'propensities','src/spin6','seed',20120303);

ok = ok && sum(umod.U(1:16,end)) == 0;
ok = ok && sum(umod.U(17:20,end)) == 79;
ok = ok && all(umod.U(:) >= 0);

% Inline propensities.
K = [0 1 0;
     2 0 0;
     2 0 0;
     2 0 0]';
I = [1 1 4;
     1 1 1;
     2 2 1;
     3 3 1]';
% D -> A, A+A -> B, B+B -> C, C+C -> A, A+B+C -> D.
S = sparse(zeros(1,4));
S(1,1) = 2;

% using that 4 reactions are inline, the cubic one is first in
% src/spin6inline.c
vmod = umod;
vmod.inline_propensities = struct('K',K,'I',I,'S',S);
vmod = urdme(vmod,'propensities','src/spin6inline', ...
             'seed',20120303);
ok = ok && all(umod.U(:) == vmod.U(:));

% build the same model from scratch using rparse/rparse_inline
clear umod;
umod = rparse([],{'A+B+C > A*B*C/vol/vol > D'}, ...
              {'A' 'B' 'C' 'D'},{},'src/spin6inline_rparse');
umod = rparse_inline(umod,{'D > one > A' 'A+A > two > B' ...
                    'B+B > two > C' 'C+C > two > A'}, ...
                     {'A' 'B' 'C' 'D'},{'one' 1.0 'two' 2.0});
umod.inline_propensities.S(1,1) = 2;

umod.D = D';
umod.u0 = u0;
umod.tspan = [0:0.1:10];
umod.vol = ones(1,size(u0,2));
umod.sd = sd;
umod = urdme(umod,'seed',20120303);
ok = ok && all(umod.U(:) == vmod.U(:));

% in the other order:
clear umod;
umod = rparse_inline([],{'D > one > A' 'A+A > two > B' ...
                    'B+B > two > C' 'C+C > two > A'}, ...
                     {'A' 'B' 'C' 'D'},{'one' 1.0 'two' 2.0});
umod.inline_propensities.S(1,1) = 2;
umod = rparse(umod,{'A+B+C > A*B*C/vol/vol > D'}, ...
              {'A' 'B' 'C' 'D'},{},'src/spin6inline_rparse');

umod.D = D';
umod.u0 = u0;
umod.tspan = [0:0.1:10];
umod.vol = ones(1,size(u0,2));
umod.sd = sd;
umod = urdme(umod,'seed',20120303);
ok = ok && all(umod.U(:) == vmod.U(:));

unix('rm mexnsm*.mex*'); % cleanup
unix('rm src/spin6inline_rparse.c'); % cleanup

%-------------------------------------------------------------------------------
function ok = l_scrub1
%L_SCRUB1 Test of reaction-diffusion in 4291 cells with one reaction.

ok = 1; 
load data/scrub1
umod = urdme(umod,'propensities','src/scrub1','report',0,'seed',1234);

ok = ok && sum(umod.U(1:2:end,end)) == 0 && ...
     sum(umod.U(2:2:end,end)) == 1000;
ok = ok && all(umod.U(:) >= 0);

% compare using inline propensities
K = [1.9293e-14 0 0]';
I = [1 2 1]';

vmod = umod;
vmod.inline_propensities = struct('K',K,'I',I);
vmod = urdme(vmod,'seed',1234,'compile',0);
ok = ok && all(umod.U(:) == vmod.U(:));

%-------------------------------------------------------------------------------
function ok = l_scrub2
%L_SCRUB2 Test of reaction-diffusion in 4291 cells with two reactions.

ok = 1; 
load data/scrub2
umod = urdme(umod,'propensities','src/scrub2','seed',345345);

ok = ok && all(sum(reshape(umod.U(:,end),4,[]),2)==[0 6000 0 1000]');
ok = ok && all(umod.U(:) >= 0);

% compare using inline propensities
K = [1.9293e-14 0 0; ...
     3.8585e-14 0 0]';
I = [1 2 1; ...
     3 4 1]';
    
vmod = umod;
vmod.inline_propensities = struct('K',K,'I',I);
vmod = urdme(vmod,'seed',345345,'compile',0);
ok = ok && all(umod.U(:) == vmod.U(:));

%-------------------------------------------------------------------------------
function ok = l_scrub3
%L_SCRUB3 Test of reaction-diffusion in 700 cells with four reactions.

ok = 1;
load data/scrub3
umod = urdme(umod,'propensities','src/scrub3','seed',678678);

ok = ok && sum(umod.U(4:5:end,end)) == 93;
ok = ok && all(umod.U(:) >= 0);

% Inline propensities.
K = [0 0 1e4; ...
     0 0 1e4; ...
     0.01 0 0; ...
     0.01 0 0]';
I = [1 1 1; ...
     1 1 1; ...
     1 2 1; ...
     3 5 1]';
S = sparse([1 1 0 0]);

vmod = umod;
vmod.inline_propensities = struct('K',K,'I',I,'S',S);
vmod = urdme(vmod,'seed',678678,'compile',0);
ok = ok && all(umod.U(:) == vmod.U(:));

%-------------------------------------------------------------------------------
function ok = l_scrub4
%L_SCRUB4 Test of reaction-diffusion in 1509 cells with three reactions.

ok = 1;
load data/scrub4
umod = urdme(umod,'propensities','src/scrub4','report',0,'seed',20120330);

ok = ok && sum(umod.U(3:3:end,end))==443;
ok = ok && all(umod.U(:) >= 0);

% Inline propensities.
K = [0 0 1e3; ...
     0 1 0; ...
     0 1 0]';

I = [1 1 1; ...
     1 1 1; ...
     1 1 2]';
S = sparse([1 2 4; 1 2 3; 1 3 4]');

vmod = umod;
vmod.inline_propensities = struct('K',K,'I',I,'S',S);
vmod = urdme(vmod,'seed',20120330);
ok = ok && all(umod.U(:) == vmod.U(:));

%-------------------------------------------------------------------------------
function ok = l_scrub5
%L_SCRUB5 Model in a rectangular domain with diffusion into another species.

ok = 1;

% fetch discretization
N = 10;
[P,E,T] = basic_mesh(2,N);

% assemble diffusion operator and voxel volume vector
umod = pde2urdme(P,T,{1});

% reactions
umod.sd(:) = 1;
Ncells = numel(umod.sd);

rates = {'b' 2 'c' 1};
species = {'A' 'B' 'C'};

% transitions and rates
r = cell(1,2);
r{1} = 'B > b > C';
r{2} = 'C > c > @';

% check that the special diffusion is noticed:
warning('off','rparse_inline:ghost_species');
% sort it out
umod = rparse_inline(umod,r,species,rates);
[~,wid] = lastwarn;
warning('on','rparse_inline:ghost_species');
ok = ok && strcmpi(wid,'rparse_inline:ghost_species');
Mspecies = size(umod.N,1);

% define the diffusion matrix
L = umod.D/min(abs(diag(umod.D)));

% the negative (outgoing) part of L concerns species A, the positive
% (incoming) part of L concerns B, i.e., A diffuses into a neighboring
% voxel, transforming into a B at the same time
ixA = strcmp(umod.private.rpinl.Species,'A');
ixB = strcmp(umod.private.rpinl.Species,'B');
% perhaps not 100% obvious, but this is how it is done:
umod.D = kron(L.*(L < 0),diag(sparse(ixA)))+ ...
         kron(L.*(L > 0),sparse(find(ixB),find(ixA),1,Mspecies,Mspecies));

umod.u0 = [100*ones(1,Ncells); zeros(2,Ncells)];
% so A diffuses into a B which transform into a C which is destroyed...
umod.tspan = 0:10:100;
umod.seed = 240411;

% check that the special diffusion is noticed:
warning('off','urdme_validate_model:species_diffusion');
urdme_validate_model(umod,'d');
[~,wid] = lastwarn;
warning('on','urdme_validate_model:species_diffusion');
ok = ok && strcmpi(wid,'urdme_validate_model:species_diffusion');

umod = urdme(umod,'solver','nsm','tspan',0:10:100,'seed',240411);
% ...after some time nothing remains:
ok = ok && all(reshape(umod.U(:,end),3,[]) == 0,'all');

%-------------------------------------------------------------------------------
function ok = l_scrub6
%L_SCRUB6 Test of URDME_VALIDATE_MODEL.

ok = 1;

umod = rparse([],{'X > k1 > @' ...
                  'X+Y > k2*X > @' ...
                  'X+X > k3*X > @' ...
                  'X+X > k4*(X-1) > @' ...
                  '@ > kk > Y'},{'X' 'Y'}, ...
              {'k1' 'ldata' ...
               'k2' 'ldata' ...
               'k3' 'ldata' ...
               'k4' 'ldata' ...
               'kk' 1},'src/scrub6validate.c');
Ncells = 1;
umod.vol = ones(1,Ncells);
umod.tspan = [0 100];
umod.u0 = 10*ones(2,Ncells);
umod.D = sparse(2*Ncells,2*Ncells);
umod.sd = ones(1,Ncells);

I = eye(4);
for i = 1:4
  try
    umod.ldata = I(:,i);
    urdme_validate_model(umod);
    ok = 0;
  catch
    % check that it found rate/reaction #i:
    ok = ok && strfind(lasterr,sprintf('#%d',i));
  end
end
unix('rm src/scrub6validate.c'); % cleanup
unix('rm *urdme_validate_model*mexrhs.mex*');
unix('rm *urdme_validate_model*mexjac.mex*');

%-------------------------------------------------------------------------------
function ok = l_scrub7
%L_SCRUB7 Test of RPARSE: gdata_time, ldata_time.

ok = 1;

% ldata
umod = rparse([],{'S+I > Beta*S*I/vol > I+I' ...
                  'I > Gamma*I > R'},{'S' 'I' 'R'}, ...
              {'Beta' 'ldata' 'Gamma' 'ldata'},'src/scrub7SIR.c');
umod.ldata = [1.5*0.2 0.2]';
umod.tspan = [0:1:100 200];
umod.D = sparse(3,3);
umod.vol = 1e4;
umod.sd = 1;
umod.u0 = [umod.vol-100 100 0]';
umod = urdme(umod,'solve',1,'seed',1493);
U1 = umod.U;

% gdata
umod = rparse([],{'S+I > Beta*S*I/vol > I+I' ...
                  'I > Gamma*I > R'},{'S' 'I' 'R'}, ...
              {'Beta' 'gdata' 'Gamma' 'gdata'},'src/scrub7SIR.c');
umod.gdata = [1.5*0.2 0.2];
umod.tspan = [0:1:100 200];
umod.D = sparse(3,3);
umod.vol = 1e4;
umod.sd = 1;
umod.u0 = [umod.vol-100 100 0]';
umod = urdme(umod,'solve',1,'seed',1493);
U2 = umod.U;
ok = ok && all(U1 == U2,'all');

% gdata_time
umod = rparse([],{'S+I > Beta*S*I/vol > I+I' ...
                  'I > Gamma*I > R'},{'S' 'I' 'R'}, ...
              {'Beta' 'gdata_time' 'Gamma' 'gdata'},'src/scrub7SIR.c');
umod.gdata = 0.2;
umod.data_time = [0 10 20 30 50];
umod.gdata_time = [1.5 1.5 1.5 1.5 1.5]*umod.gdata;
umod.tspan = [0:1:100 1000];
umod.D = sparse(3,3);
umod.vol = 1e4;
umod.sd = 1;
umod.u0 = [umod.vol-100 100 0]';
umod = urdme(umod,'solve',1,'seed',1493);
U3 = umod.U;
ok = ok && all(U1 == U3,'all');

% gdata_time, ldata_time
umod = rparse([],{'S+I > Beta*S*I/vol > I+I' ...
                  'I > Gamma*I > R'},{'S' 'I' 'R'}, ...
              {'Beta' 'gdata_time' 'Gamma' 'ldata_time'},'src/scrub7SIR.c');
umod.data_time = [0 10 20 30 50];
umod.ldata_time = permute([0.2 0.2 0.2 0.2 0.2],[1 3 2]);
umod.gdata_time = [1.5 1.5 1.5 1.5 1.5].*umod.ldata_time(1);
umod.tspan = [0:1:100 200];
umod.D = sparse(3,3);
umod.vol = 1e4;
umod.sd = 1;
umod.u0 = [umod.vol-100 100 0]';
umod = urdme(umod,'solve',1,'seed',1493);
U4 = umod.U;
ok = ok && all(U1 == U4,'all');

unix('rm src/scrub7SIR.c');

% $$$ figure(1), clf, plot(umod.tspan,umod.U);
% $$$ xline(umod.data_time);
% $$$ legend('S','I','R');

%-------------------------------------------------------------------------------
function ok = l_scrub8
%L_SCRUB8 Five cells with five reactions and four species.
%   D --> A, A+A --> B, B+B --> C, C+C --> A, A+B+C --> D.
%   First reaction turned off for sd == 2.

% moved from spin_uds(3)
ok = 1;

% Create the model.
B = [ones(20,2) -3*ones(20,1) ones(20,4)];
B(9:12,1) = 0;
B(5:8,2) = 0;
B(13:16,2) = 0;
B(17:20,3) = 0;
B(9:12,4) = 0;
B(13:16,6) = 0;
D = spdiags(B,[-8 -4 0 4 8 12 16],20,20)';
umod.D = D;

% Initial vector u0.
u0 = [30 30 0 3; 32 31 3 9; 3 3 10 40; 2 1 0 7; 10 10 10 10]';
umod.u0 = u0;

% Stochiometric matrix N in sparse format.
umod.N = sparse([1 0 0 -1; -2 1 0 0; 0 -2 1 0; 1 0 -2 0; -1 -1 -1 1]');

% Dependency graph G in sparse format.
umod.G = sparse([0     0     0     1     1     0     0     0     1; ...
                 1     0     0     0     1     1     0     1     1; ...
                 0     1     0     0     0     1     1     0     1; ...
                 0     0     1     0     0     0     1     1     1; ...
                 1     1     1     0     1     1     1     1     1]);

% Output times tspan.
tspan = 0:0.1:1;
umod.tspan = tspan;

% Other input. cell, vol, pos and sd.
umod.vol = ones(1,size(u0,2));
sd = ones(1,size(u0,2));
sd(5) = 2;
umod.sd = sd;

% with/without Jacobian
umod = urdme(umod,'propensities','src/spin6','solver','uds');
U1 = umod.U;
umod = urdme(umod,'propensities','src/spin6','solver','uds', ...
             'solverargs',{{'jacobian' 1}}, ...
             'makeargs',{{'define' '-DJAC_'}});
U2 = umod.U;
u1 = umod.U(:,1);
J1 = mexuds_spin6_mexjac(umod.mexhash,0,u1, ...
                         size(umod.N,2),umod.G, ...
                         umod.vol,[],[],[],[],umod.sd, ...
                         umod.inline_propensities.K, ...
                         umod.inline_propensities.I, ...
                         umod.inline_propensities.S);

% Inline propensities version.
K = [0 1 0;
     2 0 0;
     2 0 0;
     2 0 0]';
I = [1 1 4;
     1 1 1;
     2 2 1;
     3 3 1]';
% D --> A, A+A --> B, B+B --> C, C+C --> A, A+B+C --> D.
S = sparse(zeros(1,4));
S(1,1) = 2;

% using that 4 reactions are inline, the cubic one is first in src/spin6inline.c
vmod = umod;
vmod.inline_propensities = struct('K',K,'I',I,'S',S);
% with/without Jacobian
vmod = urdme(vmod,'propensities','src/spin6inline','solver','uds');
V1 = vmod.U;
vmod = urdme(vmod,'propensities','src/spin6inline','solver','uds', ...
             'solverargs',{{'jacobian' 1}}, ...
             'makeargs',{{'define' '-DJAC_'}});
V2 = vmod.U;
J2 = mexuds_spin6inline_mexjac(vmod.mexhash,0,u1, ...
                               size(vmod.N,2),vmod.G, ...
                               vmod.vol,[],[],[],[],vmod.sd, ...
                               vmod.inline_propensities.K, ...
                               vmod.inline_propensities.I, ...
                               vmod.inline_propensities.S);

ok = ok && all([norm(U2-U1,inf) norm(V1-U1,inf) norm(V2-U1,inf)] < 1e-3);
ok = ok && norm(J1-J2,inf) < 1e-12;

% test of rparse/rparse_inline/Jacobian
clear umod;

% fully compiled version incl Jacobian
umod = rparse([],{'D > (sd != 2)*D > A' ...
                  'A+A > A*(A-1)/vol > B' ...
                  'B+B > B*(B-1)/vol > C' ...
                  'C+C > C*(C-1)/vol > A' ...
                  'A+B+C > A*B*C/vol/vol > D'}, ...
              {'A' 'B' 'C' 'D'},{}, ...
              'src/spin6_rparse');
umod = rparse(umod,'jac');

umod.D = D;
umod.u0 = u0;
umod.vol = ones(1,size(u0,2));
umod.sd = sd;
umod.tspan = tspan;
umod = urdme(umod,'solver','uds', ...
             'solverargs',{{'jacobian' 1}}, ...
             'makeargs',{{'define' '-DJAC_'}});
U1_ = umod.U;
J3 = mexuds_spin6_rparse_mexjac(umod.mexhash,0,u1, ...
                                size(umod.N,2),umod.G, ...
                                umod.vol,[],[],[],[],umod.sd, ...
                                umod.inline_propensities.K, ...
                                umod.inline_propensities.I, ...
                                umod.inline_propensities.S);
ok = ok && norm(U2-U1_,inf) < 1e-12; % should be identical this time
ok = ok && norm(J1-J3,inf) < 1e-12;

% mixed version next
clear umod;
umod = rparse([],{'A+B+C > A*B*C/vol/vol > D'}, ...
              {'A' 'B' 'C' 'D'},{},'src/spin6inline_rparse');
umod = rparse_inline(umod,{'D > one > A' 'A+A > two > B' ...
                    'B+B > two > C' 'C+C > two > A'}, ...
                     {'A' 'B' 'C' 'D'},{'one' 1.0 'two' 2.0});
umod.inline_propensities.S(1,1) = 2;
umod = rparse(umod,'jac');
umod.D = D;
umod.u0 = u0;
umod.vol = ones(1,size(u0,2));
umod.sd = sd;
umod.tspan = tspan;
umod = urdme(umod,'solver','uds', ...
             'solverargs',{{'jacobian' 1}}, ...
             'makeargs',{{'define' '-DJAC_'}});
U2_ = umod.U;
J4 = mexuds_spin6inline_rparse_mexjac(umod.mexhash,0,u1, ...
                                      size(umod.N,2),umod.G, ...
                                      umod.vol,[],[],[],[],umod.sd, ...
                                      umod.inline_propensities.K, ...
                                      umod.inline_propensities.I, ...
                                      umod.inline_propensities.S);
ok = ok && norm(V2-U2_,inf) < 1e-12; % should be identical this time
ok = ok && norm(J2-J4,inf) < 1e-12;

unix('rm src/spin6inline_rparse.c'); % cleanup
unix('rm src/spin6_rparse.c');

%-------------------------------------------------------------------------------
