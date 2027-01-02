% Test: kernel/fse_point | Fast spin echo point reconstruction
% Test the signed image of an on-resonance point without relaxation.
% With zero gradients the demodulated echo train is constant, so the
% central amplitude is the product of the two squared sinebell sums.
% Syntax:
%
%                    result=test_fse_point()
%
% Outputs:
%
%    result - peak position and polarity checks for two odd echo counts

function result=test_fse_point()

% Initialise the test
result=new_test_result('kernel/fse_point','Fast spin echo point reconstruction',...
                       'Check both parities of the central echo.');

% Build an on-resonance proton system
sys.isotopes={'1H'};
sys.magnet=5.9;
sys.disable={'pt'};
inter.zeeman.scalar={0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Set zero gradients and relaxation
parameters.spins={'1H'};
parameters.decouple={};
parameters.offset=0;
parameters.ro_grad_amp=0;
parameters.ro_grad_dur=2e-3;
parameters.pe_grad_amp=0;
parameters.pe_grad_dur=1e-3;
parameters.dims=[0.1 0.1];
parameters.npts=[11 11];
parameters.deriv={'period',3};
parameters.rlx_ph={zeros(parameters.npts)};
parameters.rlx_op={speye(4)};

% Prepare a central point and calibrate the transverse receiver
point=zeros(parameters.npts); point(6,6)=1;
parameters.rho0_ph={point};
parameters.rho0_st={state(spin_system,'Lz','1H')};
parameters.coil_ph={ones(parameters.npts)};
parameters.coil_st={coil_state(spin_system,'L+','1H')};
gain=parameters.coil_st{1}'*state(spin_system,'Lx','1H');

% Compare the two possible central echo phases
for n=[5 7]

    % Reconstruct the point in units of the unwindowed echo
    parameters.image_size=[n 5];
    mri=imaging(spin_system,@fse,parameters)/gain;

    % The two window sums are (n-1)/2 and 2
    peak=mri((n+1)/2,3);
    result=test_close(result,sprintf('%d echoes',n),peak,n-1,1e-8,0,...
                      'the central pixel is the coherent window sum');
    result=test_close(result,sprintf('%d rows',n),nnz(abs(mri)>=peak),1,0,0,...
                      'the centre must be the unique absolute maximum');

end

end

