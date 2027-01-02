% Test: kernel/ovt_phase | Overtone carrier phase
% Check the initial RF phase in both overtone pulse sequences.
% The equal sidebands in the average Hamiltonian describe a
% cosine. Use an explicit zero-phase pulse as the reference
% for the Fokker-Planck paths, avoiding any assumption about
% the accuracy of averaging over a fractional cycle. Syntax:
%
%                     result=test_ovt_phase()
%
% Outputs:
%
%    result - regression test record

function result=test_ovt_phase()

% Test record
result=new_test_result('kernel/ovt_phase','Overtone carrier phase',...
                       'Both quadrupolar pulses must start with cosine modulation.');

% Nitrogen and proton in a fixed orientation
sys.magnet=14.1;
sys.isotopes={'14N','1H'};
inter.coupling.matrix{1,1}=eeqq2nqi(1.18e6,0.53,1,[0 0 0]);
inter.coupling.matrix{2,2}=[];
inter.coordinates={[0 0 0];[0 0 1]};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);
spin_system=assume(spin_system,'qnmr');
[H,Q]=hamiltonian(spin_system);
H=H+orientation(Q,[0.2 0.4 0.7]);
R=-300*speye(size(H));
K=sparse(size(H,1),size(H,2));

% Phase-sensitive preparation and detection
parameters.spc_dim=1;
parameters.spins={'14N'};
parameters.sweep=[44000 52000];
parameters.npoints=5;
parameters.Nx=operator(spin_system,'Lx','14N');
parameters.Hx=operator(spin_system,'Lx','1H');
parameters.Lx=parameters.Nx;
parameters.rho0=state(spin_system,'Lz','14N');
parameters.coil=coil_state(spin_system,'Lx','14N');
parameters.rf_frq=48000;
parameters.rf_dur=1e-7;
parameters.method='fplanck';
carrier=-spin('14N')*sys.magnet/pi-parameters.rf_frq;

% Compare the complex spectra with identical propagation tolerances
for n=1:2

    % Select the drift during the pulse
    if n==1
        parameters.rf_pwr=2*pi*55000;
        drift=H+1i*R;
        observed=overtone_pa(spin_system,parameters,H,R,K);
    else
        parameters.rf_pwr=2*pi*[55000 35100];
        drift=H+parameters.rf_pwr(2)*parameters.Hx;
        observed=overtone_cp(spin_system,parameters,H,R,K);
    end

    % Equal sidebands imply zero initial phase on the nitrogen channel
    ref=parameters;
    ref.rho0=shaped_pulse_af(spin_system,drift,ref.Nx,0*ref.Nx,ref.rho0,...
                             carrier,ref.rf_pwr(1),ref.rf_dur,0,2,'expm');
    expected=overtone_a(spin_system,ref,H,R,K);
    result=test_close(result,['overtone sequence ' num2str(n)],observed,expected,...
                      sqrt(eps)*norm(expected),0,'Cosine excitation must match to numerical precision.');

end

end

