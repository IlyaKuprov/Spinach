% Test: kernel/spencosy | SPEN COSY selection delays
% Check isotropic decay during both selection lobes. Syntax:
%
%                    result=test_spencosy()
%
% Outputs:
%
%    result - complex readout comparisons with and without relaxation
%
% Isotropic decay commutes with every rotation of a single proton.
% At zero selection gradient, adding two delays of duration Tp must
% therefore scale the entire readout by exp(-2*rate*Tp).

function result=test_spencosy()

% Build a resonant proton in a uniform sample
result=new_test_result('kernel/spencosy','SPEN COSY selection delays',...
                       'Isotropic relaxation during coherence selection.');
sys.magnet=14;
sys.isotopes={'1H'};
inter.zeeman.scalar={0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Prepare longitudinal magnetisation and detect transverse magnetisation
parameters.dims=0.015;
parameters.npts=16;
parameters.deriv={'period',3};
parameters.u=zeros(parameters.npts,1);
parameters.diff=0;
parameters.rho0_ph={ones(parameters.npts,1)};
parameters.rho0_st={state(spin_system,'Lz','1H')};
parameters.coil_ph=parameters.rho0_ph;
parameters.coil_st={coil_state(spin_system,'L+','1H')};
parameters.rlx_ph=parameters.rho0_ph;

% Encode with opposite gradients and acquire two readouts
parameters.spins={'1H'};
parameters.offset=0;
parameters.pulsenpoints=1000;
parameters.nWURST=40;
parameters.Te=0.015;
parameters.BW=10e3;
parameters.Ge=0.01;
parameters.Gp=0;
parameters.Ga=0.5;
parameters.deltat=0.5e-6;
parameters.npoints=16;
parameters.nloops=2;

% Compare each delayed signal with its own zero-duration reference
for rate=[0 100]

    % Relax the three traceless basis states but not the unit operator
    parameters.rlx_op={-rate*diag([0 1 1 1])};
    parameters.Tp=0;
    ref=imaging(spin_system,@spencosy,parameters);
    parameters.Tp=0.001;
    fid=imaging(spin_system,@spencosy,parameters);

    % Require a measurable reference and allow for propagation round-off
    assert(norm(ref(:))>sqrt(eps));
    result=test_close(result,sprintf('rate %g per second',rate),...
                      fid,exp(-2*rate*parameters.Tp)*ref,0,1e-9,...
                      'both selection lobes contribute to the decay');

end

end

