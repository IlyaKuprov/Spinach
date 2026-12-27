% Test: kernel/mode_carrier | Laboratory and rotating mode energies
% Checks the level spacings of a three-level cavity mode. Syntax:
%
%                  result=test_mode_carrier()
%
% Outputs:
%
%    result - comparison with the specified frequencies in Hz
%
% talos@spindynamics.org

function result=test_mode_carrier()

% Check both laboratory assumptions and the rotating frame
result=new_test_result('kernel/mode_carrier','Laboratory and rotating mode energies',...
                       'Only laboratory energies include the declared carrier.');
frames={'labframe','spin-phonon','cavity'};

% Specify an isolated three-level mode
sys.magnet=0;
sys.isotopes={'C3'};
sys.parallel={'processes',1};
sys.disable={'hygiene'};
sys.output='hush';
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Sweep through resonance at a fixed carrier
inter.modes.carriers={5.5e9};
for detuning=[-5e8 0 5e8]

    % Construct the mode at this detuning
    inter.modes.frqs={detuning};
    spin_system=basis(create(sys,inter),bas);
    expected=[5.5e9+detuning 5.5e9+detuning detuning];

    % Compare both adjacent energy gaps in Hz
    for k=1:numel(frames)

        % Recover the signed spacing in the number basis
        H=hamiltonian(assume(spin_system,frames{k}));
        gaps=diff(diag(H))/(2*pi);
        label=[frames{k} ' at ' num2str(detuning) ' Hz'];
        result=test_close(result,label,gaps,expected(k)*ones(2,1),...
                          0,1e-12,'check the energy reference of the mode');

    end

end

end

