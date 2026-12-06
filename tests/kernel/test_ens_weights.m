% Test: optimcon/ens_weights | Weighted physical derivatives
% Tests power quadrature and its scale invariance against analytic spin rotations. Syntax:
%
%    result=test_ens_weights()
%
% Outputs:
%
%    result - registered test result with numerical checks

function result=test_ens_weights()

% Preserve the caller's random stream
saved=rng;
restore=onCleanup(@()rng(saved));

% Register the regression
result=new_test_result('optimcon/ens_weights',...
                       'Weighted physical derivatives',...
                       'Tests power quadrature and its scale invariance against analytic spin rotations.');

% Construct the uncompiled control problem
[spin_system,control]=hades_fixture();

% Request derivatives and a separate norm-square cost
control=rmfield(control,{'hades_length','hades_sigma','hades_step'});
control.method='newton';
control.pwr_levels=[1 2];
control.penalties={'NS'};
control.p_weights=0.4;
p=[1; 2];
w=[1; 3]/4;
x=0.37;
ref=[w'*sin(p*x) w'*(p.*cos(p*x)) -w'*(p.^2.*sin(p*x));...
     0.4*x^2      0.8*x             0.8];

% Scale the physical quadrature without scaling the penalty
for scale=[1 7]
    control.ens_weights=@(c)scale*(2*c(:,3)-1);
    system=optimcon(spin_system,control);
    rng(71,'twister');
    [~,f,g,h]=grape_xy(x,system);
    result=test_close(result,'derivatives',[f(:) g(:) h(:)],ref,1e-12,0,'analytic rotation and penalty');
end

end


