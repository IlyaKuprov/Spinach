% Test: kernel/dosy_echo | One-shot DOSY echo selection
% Check refocusing and frequency sign on the positive coherence
% pathway of the one-shot DOSY sequence. Syntax:
%
%                       result=test_dosy_echo()
%
% Outputs:
%
%    result - refocusing and phase increment checks

function result=test_dosy_echo()

% Prepare a proton at a known positive chemical shift
result=new_test_result('kernel/dosy_echo','One-shot DOSY echo selection',...
                       'the gradient pair refocuses the L+ signal');
sys.magnet=9.4;
sys.isotopes={'1H'};
inter.zeeman.scalar={1};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Use a uniform sample with negligible diffusion over the sequence
parameters.spins={'1H'};
parameters.dims=0.001;
parameters.npts=16;
parameters.deriv={'period',3};
parameters.diff=1e-12;
parameters.rlx_ph={};
parameters.rlx_op={};
parameters.rho0_ph={ones(parameters.npts,1)};
parameters.rho0_st={state(spin_system,'Lz','1H')};
parameters.coil_ph={ones(parameters.npts,1)};
parameters.coil_st={coil_state(spin_system,'L+','1H')};

% Acquire a zero-gradient reference
parameters.g_amp=0;
parameters.kappa=0.2;
parameters.g_dur=1e-3;
parameters.g_stab_del=5e-4;
parameters.del=0.05;
parameters.offset=0;
parameters.sweep=5000;
parameters.npoints=4;
reference=imaging(spin_system,@dosy_oneshot,parameters);

% Wind the unrefocused pathway once across the sample
parameters.g_amp=pi/(spin('1H')*parameters.g_dur*parameters.dims);
fid=imaging(spin_system,@dosy_oneshot,parameters);
result=test_close(result,'refocused amplitude',fid(1)/reference(1),1,1e-5,0,...
                  'L+ refocuses across the full sample');

% Check the complex phase before Fourier transformation
phase=2*pi*ppm2hz(1,sys.magnet,'1H')/parameters.sweep;
result=test_close(result,'positive frequency',fid(2)/fid(1),exp(1i*phase),1e-8,0,...
                  'a positive proton shift advances the phase of the detected signal');

% Preserve the conjugate echo for a directly supplied negative receiver
parameters.coil=kron(parameters.coil_ph{1},coil_state(spin_system,'L-','1H'));
legacy=imaging(spin_system,@dosy_oneshot,parameters);
result=test_close(result,'negative receiver',legacy,conj(fid),1e-9,1e-9,...
                  'L- must refocus the original negative-order pathway');

end

