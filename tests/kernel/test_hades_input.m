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
    trial=control;
    key=cases{n,1};
    trial.(key)=cases{n,2};
    result=check_rejection(result,spin_system,trial,key);
end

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

% Test both independent cooperative exclusions on valid phase inputs
S=pauli(2);
control.operators={S.x,S.y};
control.channels=[1 1];
control.amplitudes=1;
for n=1:2
    if n==2
        control=rmfield(control,keys);
        control.method='lbfgs';
        control.ens_weights=@(c)c(:,3);
    end
    system=optimcon(spin_system,control);
    rng(71,'twister');
    message='';
    try
        [~,~]=grape_coop([0; 0],system);
    catch err
        message=lower(err.message);
    end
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


