% Test: kernel/overtone | Fractional overtone carrier cycles
% Check zero-RF spectra against the phase and damping of a
% double-quantum coherence. Syntax:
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
result=new_test_result('kernel/overtone','Fractional overtone carrier cycles',...
                       'Zero RF must preserve free evolution inside a carrier cycle.');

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

% Set up the two pulse channels and one DANTE cycle
parameters.Lx=operator(spin_system,'Lx','14N');
parameters.Nx=parameters.Lx;
parameters.Hx=operator(spin_system,'Lx','1H');
parameters.method='average';
parameters.rf_frq=0;
parameters.rate=-19840;
parameters.pulse_num=1;
parameters.n_periods=1;
parameters.pulse_amp=0;

% Compare fractional, complete, and mixed cycles
for n=[0.5 1 1.25]

    % Cross polarisation omits relaxation during the lock
    parameters.rf_dur=n*period;
    parameters.rf_pwr=[0 0];
    actual=overtone_cp(spin_system,parameters,H,R,K);
    expected=exp(-1i*omega*parameters.rf_dur)*spectrum;
    result=test_close(result,['CP cycles: ' num2str(n)],actual,expected,0,1e-10,...
                      'The lock must retain the overtone phase.');

    % Pulse-acquire includes relaxation
    parameters.rf_pwr=0;
    actual=overtone_pa(spin_system,parameters,H,R,K);
    expected=exp(-300*parameters.rf_dur)*expected;
    result=test_close(result,['PA cycles: ' num2str(n)],actual,expected,0,1e-10,...
                      'The pulse must retain both phase and damping.');

    % DANTE must be independent of the pulse and delay partition
    parameters.pulse_dur=n*period;
    actual=overtone_dante(spin_system,parameters,H,R,K);
    expected=exp((-1i*omega-300)/abs(parameters.rate))*spectrum;
    result=test_close(result,['DANTE cycles: ' num2str(n)],actual,expected,0,1e-10,...
                      'One rotor period must give free evolution.');

end

end

