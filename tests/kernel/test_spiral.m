% Test: kernel/spiral | Spiral image phase on even and odd grids
% Tests the reconstruction of a point at the origin. Syntax:
%
%                    result=test_spiral()
%
% Outputs:
%
%     result - regression checks against direct Fourier summation

function result=test_spiral()

% State the reconstruction convention
result=new_test_result('kernel/spiral','Spiral image phase on even and odd grids',...
                       'The real image must use the physical k-space sample coordinates.');

% Build a proton at the origin with no free evolution
sys.magnet=14.1;
sys.isotopes={'1H'};
inter.zeeman.scalar={0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);
Z=sparse(4,4);

% Detect a unit transverse signal after the two y pulses
parameters.spins={'1H'};
parameters.npts=[1 1];
parameters.rho0=-state(spin_system,'Lz','1H');
parameters.coil=state(spin_system,'Lx','1H');
parameters.coil=parameters.coil/(parameters.coil'*parameters.coil);

% Cover the interior points of both grids with ten turns
parameters.t_echo=0.001;
parameters.grad_amp=0.01;
parameters.spiral_dur=0.01;
parameters.spiral_frq=2*pi*10/parameters.spiral_dur;
for m=[4 5]

    % Acquire the constant signal and reconstruct the image
    parameters.spiral_npts=4*m^2;
    mri=spiral(spin_system,parameters,Z,Z,Z,{Z,Z},Z);

    % Sum the separable sine bells on the actual symmetric lattice
    p=(-floor(m/2):floor((m-1)/2))';
    k=(0:m-1)-(m-1)/2;
    window=sin(linspace(0,pi,m)).^2;
    profile=exp(-2i*pi*p*k/m)*window';
    result=test_close(result,['grid width ' num2str(m)],mri,real(profile*profile.'),...
                      1e-12,1e-12,'Each pixel must retain the signed real Fourier sum.');

end

end

