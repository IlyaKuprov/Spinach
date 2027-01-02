% Test: kernel/mode_frames | Static cavity exchange
% Checks the rotating frames of two exchange-coupled modes. Syntax:
%
%                   result=test_mode_frames()
%
% Outputs:
%
%     result - regression checks on frame selection and transfer
%
% talos@spindynamics.org

function result=test_mode_frames()

% State the static exchange condition
result=new_test_result('kernel/mode_frames','Static cavity exchange',...
                       'static exchange requires a common rotating frame.');

% Couple a transmon to a cavity in distinct frames
sys.magnet=0;
sys.isotopes={'T3','C3'};
inter.modes.frqs={0 0};
inter.modes.carriers={5e9 6e9};
inter.modes.anharms={-250e6 []};
inter.modes.exchange=cell(2);
inter.modes.exchange{1,2}=20e6;
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Require the exchange diagnostic rather than an unrelated error
spin_system=test_spin_system(sys,inter,bas);
spin_system=assume(spin_system,'cavity');
rejected=false;
try
    hamiltonian(spin_system);
catch err
    rejected=contains(err.message,'common carrier');
end
result=test_true(result,'distinct frames',rejected,...
                 'exchange acquires a time-dependent phase in distinct frames');

% A number-number coupling does not transfer excitations
kerr=inter;
kerr.modes.kerr=kerr.modes.exchange;
kerr.modes.exchange{1,2}=0;
spin_system=test_spin_system(sys,kerr,bas);
H=hamiltonian(assume(spin_system,'cavity'));
result=test_close(result,'Kerr shift',H(5,5)/(2*pi),20e6,0,1e-12,...
                  'the two number operators are invariant under frame changes');

% A dispersive spin shift is also independent of the two carriers
qubit.isotopes={'E','C3'};
qubit.magnet=0.33;
readout.modes.frqs={[] 0};
readout.modes.carriers={[] 6e9};
readout.modes.dispersive=cell(2);
readout.modes.dispersive{1,2}=656.2e3;
s=test_spin_system(qubit,readout,bas);
H=hamiltonian(assume(s,'cavity'));
result=test_close(result,'dispersive shift',(H(2,2)-H(5,5))/(2*pi),656.2e3,0,1e-12,...
                  'Lz and N both commute with frame rotations');

% Compare single-excitation transfer at the first maximum
inter.modes.carriers={5e9 5e9};
for delta=[0 1e9]

    % Propagate from the excited transmon to the excited cavity
    inter.modes.frqs={0 delta};
    spin_system=test_spin_system(sys,inter,bas);
    H=hamiltonian(assume(spin_system,'cavity'));
    splitting=hypot(40e6,delta);
    U=expm(-1i*full(H)/(2*splitting));

    % The two-state splitting fixes both the period and the amplitude
    result=test_close(result,[num2str(delta) ' Hz detuning'],abs(U(2,4))^2,...
                      (40e6/splitting)^2,1e-12,0,'peak two-state transfer probability');

end

end

