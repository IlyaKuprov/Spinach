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

% Activate nonconsecutive distortion rows with unequal weights
control.distortion={@forbidden,@no_dist;@shift,@twice;@forbidden,@no_dist;@twice,@shift};
control.ens_weights=@(c)double(c(:,6)==2)+3*double(c(:,6)==4);
system=optimcon(spin_system,control);
rng(71,'twister');
[~,f,g]=grape_xy(0.4,system);
result=test_close(result,'selected rows',f(1),(sin(1.2)+3*sin(1))/4,...
                  1e-12,0,'sparse support retains the weighted field amplitudes');
result=test_close(result,'selected Jacobians',g(1),(2*cos(1.2)+6*cos(1))/4,...
                  1e-12,0,'the derivative follows the same distortion row as the value');

% A live callback replacement must not be served from a stale worker cache
system.control.distortion{4,1}=@no_dist;
[~,f]=grape_xy(0.4,system);
result=test_close(result,'updated live row',f(1),(sin(1.2)+3*sin(0.6))/4,...
                  1e-12,0,'live distortion replaced');

% Make the throwing distortion live
system.control.ens_weights(:)=1;
message='';
try

    [~,~]=grape_xy(0.4,system);
catch err

    message=getReport(err,'extended','hyperlinks','off');

end
result=test_true(result,'live distortion',contains(message,'distortion sentinel'),'positive case must execute');

end

% Double the RF amplitude and return its Jacobian
function [w,J]=twice(w)

% Linear map for the fourth distortion row
w=2*w;
if nargout>1

    J=2*speye(numel(w));

end

end

% Offset the field without changing its derivative
function [w,J]=shift(w)

% Translate every pulse coordinate
w=w+0.2;
if nargout>1

    J=speye(numel(w));

end

end

% Mark propagation through a disabled distortion
function w=forbidden(w)

% Refuse the sentinel case
assert(isempty(w),'distortion sentinel');

end


