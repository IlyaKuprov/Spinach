% Test: kernel/pisema_trace | Finite PISEMA cycle sampling
% Tests PISEMA preparation and sampling of a coupled spin-half pair against
% analytic nitrogen rotation and explicit segment exponentials. Syntax:
%
%                         result=test_pisema_trace()
%
% Outputs:
%
%    result - regression checks on the complex samples and pulse timing
%
% talos@spindynamics.org

function result=test_pisema_trace()

% State the regression target
result=new_test_result('kernel/pisema_trace','Finite PISEMA cycle sampling',...
                       'test the nitrogen tilt and signed pulse order');

% Use a proton-nitrogen pair with opposite system and channel orders
sys.magnet=0;
sys.isotopes={'1H','15N'};
inter.zeeman.scalar={0 0};
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Write the spin-half matrices in the proton-nitrogen product basis
spin_x=[0 1; 1 0]/2;
spin_y=[0 -1i; 1i 0]/2;
spin_z=diag([1 -1])/2;
proton_x=kron(spin_x,eye(2));
nitrogen_y=kron(eye(2),spin_y);
nitrogen_z=kron(eye(2),spin_z);

% Use chemical shifts on both spins and a secular heteronuclear coupling
H=2*pi*(kron(spin_z,eye(2))+nitrogen_z+kron(spin_z,spin_z));

% Run the sequence on the unrotated state with a complex proton receiver
parameters.spins={'15N','1H'};
parameters.rf=1;
parameters.pulse_time=1/8;
parameters.npoints=4;
parameters.rho0=proton_x-nitrogen_y;
parameters.coil=kron(spin_x+1i*spin_y,eye(2));
fid=pisema_trace(spin_system,parameters,H,[],[]);

% Rotate minus nitrogen Y analytically about minus X
rho=proton_x-sqrt(2/3)*nitrogen_y+nitrogen_z/sqrt(3);

% Exponentiate the two explicit Hamiltonians with opposite RF and offset
drive=2*pi*parameters.rf*(nitrogen_y+sqrt(3/2)*proton_x-nitrogen_z/sqrt(2));
pos_prop=expm(-1i*parameters.pulse_time*(H+drive));
neg_prop=expm(-1i*parameters.pulse_time*(H-drive));

% Acquire the reference proton signal before and after each two-segment cycle
reference=complex(zeros(1,parameters.npoints));
reference(1)=trace(parameters.coil'*rho);
for n=2:parameters.npoints
    rho=pos_prop*rho*pos_prop';
    rho=neg_prop*rho*neg_prop';
    reference(n)=trace(parameters.coil'*rho);
end

% Allow four length-d products per cycle on the density-receiver overlap scale
tol=4*size(H,1)*norm(1:parameters.npoints)*eps*...
    norm(parameters.rho0,'fro')*norm(parameters.coil,'fro');

% Compare complex samples including the initial overlap
result=test_close(result,'cycle boundary samples',fid,reference,tol,0,...
                  'the nitrogen tilt precedes both signed FSLG segments');

% Reject proton-first channels even when they match the system order
parameters.spins={'1H','15N'};
try
    pisema_trace(spin_system,parameters,H,[],[]);
    rejected=false;
catch err
    rejected=strcmp(err.message,'parameters.spins must specify nitrogen first and 1H second.');
end
result=test_true(result,'reversed channels',rejected,...
                 'the preparation and switched offset act on nitrogen');

% Reject a non-positive segment duration
parameters.spins={'15N','1H'};
parameters.pulse_time=0;
try
    pisema_trace(spin_system,parameters,H,[],[]);
    rejected=false;
catch err
    rejected=strcmp(err.message,...
                    'parameters.pulse_time must be a finite positive scalar.');
end
result=test_true(result,'zero segment duration',rejected,...
                 'both finite segments require positive duration');

end

