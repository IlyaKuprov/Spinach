% Test: optimcon/ens_zeros | Zero-weight distortion exclusion
% A throwing distortion distinguishes a skipped case from a zeroed propagation. Syntax:
%
%    result=test_ens_zeros()
%
% Outputs:
%
%    result - registered test result with numerical checks

function result=test_ens_zeros()

% Preserve the caller's random stream
saved=rng;
restore=onCleanup(@()rng(saved));

% Register the regression
result=new_test_result('optimcon/ens_zeros',...
                       'Zero-weight distortion exclusion',...
                       'A throwing distortion distinguishes a skipped case from a zeroed propagation.');

% Construct the uncompiled control problem
[spin_system,control]=hades_fixture();

% Exclude the second distortion
control.distortion={@no_dist; @forbidden};
control.ens_weights=@(c)double(c(:,6)==1);
system=optimcon(spin_system,control);
rng(71,'twister');
[~,f]=grape_xy(0.4,system);
result=test_close(result,'positive case',f(1),sin(0.4),1e-12,0,'disabled distortion skipped');

% Make the same throwing distortion live
system.control.ens_weights(:)=1;
message='';
try
    [~,~]=grape_xy(0.4,system);
catch err
    message=getReport(err,'extended','hyperlinks','off');
end
result=test_true(result,'live distortion',contains(message,'distortion sentinel'),'positive case must execute');

end

% Mark propagation through a disabled distortion
function w=forbidden(w)

% Refuse the sentinel case
assert(isempty(w),'distortion sentinel');

end


