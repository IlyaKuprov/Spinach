% Test: kernel/fse_centre | Fast spin echo point response
% Checks the reconstruction of an on-resonance point at the origin. Syntax:
%
%                      result=test_fse_centre()
%
% Outputs:
%
%    result - peak position, polarity, and symmetry checks

function result=test_fse_centre()

% Describe the reference image
result=new_test_result('kernel/fse_centre','Fast spin echo point response',...
                       'Odd phase encoding must put the origin on a single pixel.');

% Build a resonant proton system
sys.magnet=5.9;
sys.isotopes={'1H'};
sys.disable={'pt'};
inter.zeeman.scalar={0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Place a unit point at the origin under a uniform receiver
parameters.npts=[11 11];
parameters.dims=[0.01 0.01];
parameters.deriv={'period',3};
parameters.rlx_ph={};
parameters.rlx_op={};
point=zeros(11);
point(6,6)=1;
parameters.rho0_ph={point};
parameters.rho0_st={state(spin_system,'Lz','1H')};
parameters.coil_ph={ones(11)};
parameters.coil_st={coil_state(spin_system,'L+','1H')};

% Acquire the fast spin echo train
parameters.spins={'1H'};
parameters.decouple={};
parameters.offset=0;
parameters.image_size=[101 105];
parameters.ro_grad_amp=5.3e-3;
parameters.ro_grad_dur=2e-3;
parameters.pe_grad_amp=4.8e-3;
parameters.pe_grad_dur=1e-3;
mri=imaging(spin_system,@fse,parameters);

% The zero spatial frequency of the demodulated signal is the unique peak
peak=mri(51,53);
result=test_true(result,'positive central maximum',...
                 (peak>0)&&(nnz(mri>=peak)==1),...
                 'a point at the origin must peak at the central pixel');

% The square sine bell gives an even point response
result=test_close(result,'phase symmetry',mri(50,53),mri(52,53),0,1e-10,...
                  'the adjacent phase rows must have equal intensity');

end

