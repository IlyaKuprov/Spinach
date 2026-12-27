% Test: kernel/noesy_dec | Analytical decoupling in NOESY
% Checks transfer through a decoupled carbon in NOESY. Syntax:
%
%                    result=test_noesy_dec()
%
% Outputs:
%
%    result - regression checks for both mixing modes
%
% At zero indirect and direct times the cosine signal measures
% the surviving proton magnetisation. The symmetric and antisymmetric
% longitudinal modes decay at 1 and 3 per second. Removing carbon
% leaves the proton diagonal rate of 2 per second. Normalising to
% zero mixing time cancels pulse and receiver factors.

function result=test_noesy_dec()

% State the physical target
result=new_test_result('kernel/noesy_dec','Analytical decoupling in NOESY',...
                       'Frozen carbon must not return magnetisation to protons.');

% Build the full two-spin basis
sys.magnet=5.9;
sys.isotopes={'1H','13C'};
inter.zeeman.scalar={0,0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Specify the longitudinal relaxation block in normalised coordinates
iz=state(spin_system,'Lz','1H');
sz=state(spin_system,'Lz','13C');
states=[iz/norm(iz) sz/norm(sz)];
R=states*[-2 1; 1 -2]*states';
H=sparse(size(R,1),size(R,2));
K=H;

% Observe the proton at the origin of both time axes
parameters.spins={'1H'};
parameters.rho0=iz;
parameters.sweep=[1700 1700];
parameters.npoints=[2 2];

% Compare the two eigenmodes with the isolated proton
lists={[],{'13C'}};
expected=[exp(-2)*cosh(1) exp(-2)];
for n=1:2

    % Exercise both mixing generators
    parameters.decouple=lists{n};
    for k=1:2

        % Measure the one-second survival fraction
        parameters.oldschool=(k==2);
        parameters.tmix=0;
        initial=noesy(spin_system,parameters,H,R,K);
        parameters.tmix=1;
        final=noesy(spin_system,parameters,H,R,K);
        ratio=final.cos(1,1)/initial.cos(1,1);

        % Allow for numerical propagation of the pulses and mixing interval
        label=sprintf('decoupled=%d, oldschool=%d',n-1,k-1);
        result=test_close(result,label,ratio,expected(n),1e-8,0,...
                          'Only active carbon permits return transfer.');

    end

end

end

