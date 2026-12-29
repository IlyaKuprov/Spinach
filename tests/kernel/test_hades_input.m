% Test: optimcon/hades_input | HADES input validation
% Rejects malformed maps, unsupported optimiser combinations, and missing probe parameters. Syntax:
%
%    result=test_hades_input()
%
% Outputs:
%
%    result - registered test result with numerical checks

function result=test_hades_input()

% Preserve the caller's random stream
saved=rng;
restore=onCleanup(@()rng(saved));

% Register the regression
result=new_test_result('optimcon/hades_input',...
                       'HADES input validation',...
                       'Rejects malformed maps, unsupported optimiser combinations, and missing probe parameters.');

% Construct the uncompiled control problem
[spin_system,control]=hades_fixture();

% Integer input scales must allow a fractional decay exponent
trial=control;
trial.hades_length=10*ones(1,'uint32');
trial.hades_sigma=ones(1,'uint16');
trial.hades_step=ones(1,'uint16');
compiled=optimcon(spin_system,trial);
result=test_close(result,'decay',compiled.control.hades_beta1,0.1^0.1,1e-14,0,...
                  'the decay exponent is the reciprocal of the refresh count');
result=test_true(result,'fractional scales',isfloat(compiled.control.hades_sigma)&&...
                 isfloat(compiled.control.hades_step),'probe and step scales multiply real waveforms');

% Each invalid setting must be diagnosed at its owning interface
control.pwr_levels=[1 2];
cases={'ens_weights',1; 'ens_weights',@(c)c(:,3)'; 'ens_weights',@(c)-c(:,3);...
       'ens_weights',@(c)0*c(:,3); 'ens_weights',@(c)Inf*c(:,3);...
       'ens_weights',@(c)realmax*ones(size(c,1),1);...
       'hades_groups',@(c)c(:,3)' ; 'hades_groups',@(c)c(:,3)/2;...
       'hades_groups',@(c)0*c(:,3); 'hades_check',@(c)c(:,3);...
       'hades_check',@(c)false(size(c,1),1); 'hades_check',@(c)true(1,size(c,1));...
       'hades_length',0; 'hades_length',1.5; 'hades_step',0; 'hades_step',Inf;...
       'hades_sigma',-1; 'hades_sigma',NaN; 'tol_x',1e-6; 'tol_g',1e-6; 'n_grads',5};
for n=1:size(cases,1)

    % Replace one field and require a rejection that names it
    trial=control;
    key=cases{n,1};
    trial.(key)=cases{n,2};
    result=check_rejection(result,spin_system,trial,key);

end

% Select real rows carrying no statistical mass
trial=control;
trial.ens_weights=@(c)double(c(:,3)==1);
trial.hades_groups=@(c)double(c(:,3)==2);
result=check_rejection(result,spin_system,trial,'no training group with positive mass');
trial=rmfield(trial,'hades_groups');
trial.hades_check=@(c)c(:,3)==2;
result=check_rejection(result,spin_system,trial,'logical column selecting positive mass');

% Fractional probes require floating-point coordinates, also on restart
folder=tempname;
mkdir(folder);
clean=onCleanup(@()rmdir(folder,'s'));
spin_system.sys.scratch=folder;
control.checkpoint='integer.mat';
system=optimcon(spin_system,control);
objective=@(v,~)deal(v,double(v));
for k=1:2

    % Use integer data from either the initial guess or a saved waveform
    x=int16(0);
    guess=x;
    if k==2
        save(fullfile(folder,control.checkpoint),'x');
        guess=0;
    end
    message='';
    try
        fmaxnewton(system,objective,guess);
    catch err
        message=lower(err.message);
    end
    result=test_true(result,'integer coordinates',contains(message,'float'),...
                     'positive-budget HADES must diagnose the coordinate type');

end

% Zero-budget evaluation needs no fractional displacement
control.max_iter=0;
system=optimcon(spin_system,control);
[point,data]=fmaxnewton(system,objective,0);
result=test_true(result,'integer evaluation',isa(point,'int16')&&data.count.fx==1,...
                 'a zero-budget checkpoint is evaluated unchanged');
control=rmfield(control,'checkpoint');
control.max_iter=8;

% Require all three positive-run parameters independently
keys={'hades_length','hades_sigma','hades_step'};
for n=1:numel(keys)
    result=check_rejection(result,spin_system,rmfield(control,keys{n}),keys{n});
end

% Reject HADES-only fields on deterministic optimisers
trial=rmfield(control,keys);
trial.method='lbfgs';
trial.hades_groups=@(c)c(:,3);
result=check_rejection(result,spin_system,trial,'hades');

% A derivative-based method must still reach its own gradient check
trial=rmfield(control,keys);
trial.method='lbfgs';
system=optimcon(spin_system,trial);
message='';
try
    fmaxnewton(system,@(v,~)deal(v,double(v),0),int16(0));
catch err
    message=err.message;
end
result=test_true(result,'legacy integer input',contains(message,'gradient too small'),...
                 'the HADES coordinate restriction does not apply to L-BFGS');

% Test both independent cooperative exclusions on valid phase inputs
S=pauli(2);
control.operators={S.x,S.y};
control.channels=[1 1];
control.amplitudes=1;
for n=1:2

    % Second pass swaps HADES for weighted L-BFGS
    if n==2
        control=rmfield(control,keys);
        control.method='lbfgs';
        control.ens_weights=@(c)c(:,3);
    end

    % Call the cooperative wrapper and keep its complaint
    system=optimcon(spin_system,control);
    rng(71,'twister');
    message='';
    try
        [~,~]=grape_coop([0; 0],system);
    catch err
        message=lower(err.message);
    end

    % The complaint must name the unsupported feature
    terms={'hades','weight'};
    result=test_true(result,'cooperative guard',contains(message,terms{n}),'reject unsupported objective');

end

end

% Verify that the invalid field, not some unrelated failure, was reported
function result=check_rejection(result,sys,control,key)

% Exercise the public compiler
message='';
try
    optimcon(sys,control);
catch err
    message=lower(err.message);
end
result=test_true(result,key,contains(message,key),'field-specific input diagnosis');

end

