% Test: kernel/overtone | Whole-cycle overtone pulses
% Check the carrier timing, phase and damping of a double-quantum
% coherence at zero RF power. Syntax:
%
%                 result=test_overtone()
%
% Outputs:
%
%     result - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_overtone()

% Test record
result=new_test_result('kernel/overtone','Whole-cycle overtone pulses',...
                       'Only the average-Hamiltonian pulses require whole carrier cycles.');

% Nitrogen and proton channels
sys.magnet=14.1;
sys.isotopes={'14N','1H'};
inter.zeeman.scalar={0,0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Split the single-quantum lines without shifting the overtone
omega=-2*spin('14N')*sys.magnet;
period=2*pi/abs(omega);
H=omega*operator(spin_system,'Lz','14N')/2+1e6*operator(spin_system,'T2,0','14N');
R=-300*speye(size(H));
K=sparse(size(H,1),size(H,2));

% Detect the overtone eigenmode directly
parameters.spins={'14N'};
parameters.spc_dim=1;
parameters.rho0=state(spin_system,'T2,2','14N');
parameters.coil=parameters.rho0;
parameters.npoints=5;
parameters.sweep=[-1e3 1e3];
spectrum=overtone_a(spin_system,parameters,H,R,K);

% Set up two pulse channels and two DANTE pulses in one rotor period
parameters.Lx=operator(spin_system,'Lx','14N');
parameters.Nx=parameters.Lx;
parameters.Hx=operator(spin_system,'Lx','1H');
parameters.method='average';
parameters.rate=-19840;
parameters.pulse_num=2;
parameters.n_periods=1;
parameters.pulse_amp=0;

% Check one and several complete periods at opposite signed carriers
carriers=[omega/(2*pi) -omega/(4*pi)];
counts=[1 3];
for k=1:numel(carriers)

    % The offset must be subtracted before counting cycles
    parameters.rf_frq=omega/(2*pi)-carriers(k);
    parameters.rf_dur=counts(k)/abs(carriers(k));
    target=(counts(k)+0.25)/abs(carriers(k));
    duration=overtone_duration(spin_system,parameters,target);
    result=test_true(result,['Carrier synchronisation ' num2str(k)],...
                     abs(duration-parameters.rf_dur)<=eps(parameters.rf_dur),...
                     'Choose the nearest complete cycle of the offset carrier.');

    % Cross polarisation omits relaxation during the lock
    parameters.rf_pwr=[0 0];
    actual=overtone_cp(spin_system,parameters,H,R,K);
    expected=exp(-1i*omega*parameters.rf_dur)*spectrum;
    result=test_close(result,['CP cycles: ' num2str(counts(k))],actual,expected,0,1e-10,...
                      'The lock must retain the overtone phase.');

    % Pulse-acquire includes relaxation
    parameters.rf_pwr=0;
    actual=overtone_pa(spin_system,parameters,H,R,K);
    expected=exp(-300*parameters.rf_dur)*expected;
    result=test_close(result,['PA cycles: ' num2str(counts(k))],actual,expected,0,1e-10,...
                      'The pulse must retain both phase and damping.');

    % DANTE must be independent of the pulse and delay partition
    parameters.pulse_dur=parameters.rf_dur;
    actual=overtone_dante(spin_system,parameters,H,R,K);
    expected=exp((-1i*omega-300)/abs(parameters.rate))*spectrum;
    result=test_close(result,['DANTE cycles: ' num2str(counts(k))],actual,expected,0,1e-10,...
                      'One rotor period must give free evolution.');

end

% Reject fractional RF pulses, even when their sum spans a complete cycle
parameters.rf_frq=0;
sequences={@overtone_cp,@overtone_pa,@overtone_dante};
powers={[0 0],0,0};
for n=[0.5 1.25]

    % Check both a short pulse and an incomplete last cycle
    parameters.rf_dur=n*period;
    parameters.pulse_dur=n*period;
    for k=1:numel(sequences)

        % Require the timing error rather than any failure in acquisition
        parameters.rf_pwr=powers{k};
        rejected=false;
        try
            sequences{k}(spin_system,parameters,H,R,K);
        catch exception
            rejected=strcmp(exception.identifier,'overtone:cycles');
        end
        result=test_true(result,[func2str(sequences{k}) ' rejects ' num2str(n)],rejected,...
                         'The period logarithm cannot propagate part of a carrier cycle.');

    end

end

% Fokker-Planck evolution resolves the phase within the carrier cycle
parameters.method='fplanck';
parameters.rf_dur=period/2;
parameters.rf_pwr=[0 0];
actual=overtone_cp(spin_system,parameters,H,R,K);
result=test_close(result,'Half-cycle CP',actual,-spectrum,0,1e-10,...
                  'The phase of the double-quantum coherence must reverse.');
parameters.rf_pwr=0;
actual=overtone_pa(spin_system,parameters,H,R,K);
result=test_close(result,'Half-cycle PA',actual,-exp(-300*parameters.rf_dur)*spectrum,0,1e-10,...
                  'The pulse must retain the half-cycle phase and damping.');

end

