% Test: kernel/g2chi | Spin-half Curie susceptibility
% Checks the isotropic susceptibility for both spin precisions. Syntax:
%
%                       result=test_g2chi()
%
% Outputs:
%
%     result - regression test result with explanatory messages
%
% For g=2 and S=1/2, g^2*S*(S+1)/3=1. Each diagonal element is
% therefore mu_0*mu_b^2/(k_b*T) in cubic metres.

function result=test_g2chi()

% State the physical target
result=new_test_result('kernel/g2chi','Spin-half Curie susceptibility',...
                       'Spin precision must not suppress the Curie susceptibility.');

% Convert the 300 K reference to cubic Angstroms
reference=1e30*(4*pi*1e-7)*9.274009994e-24^2/(1.38064852e-23*300)*eye(3);

% Allow double precision roundoff in the Curie law
tol=1e-12*norm(reference,'fro');
result=test_close(result,'single spin',g2chi(2*eye(3),300,single(0.5)),...
                  reference,tol,0,'the SI numerator must not underflow');
result=test_close(result,'double spin',g2chi(2*eye(3),300,0.5),...
                  reference,tol,0,'the isotropic spin factor is unity');

end

