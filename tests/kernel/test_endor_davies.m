% Test: kernel/endor_davies | Davies ENDOR state dimensions
% Checks the single-state contract for a Davies ENDOR ratio.
% A stack must fail before pulse propagation, not at the final
% assignment of a matrix quotient. Syntax:
%
%                   result=test_endor_davies()
%
% Outputs:
%
%     result - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_endor_davies()

% Electron and proton in the Zeeman basis
sys.magnet=3.35;
sys.isotopes={'E','1H'};
bas.formalism='zeeman-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,struct(),bas);

% Prepare longitudinal magnetisation and detect transverse coherence
parameters.spins=sys.isotopes;
parameters.offset=[0 0];
parameters.rho0=state(spin_system,'Lz','E');
parameters.coil=coil_state(spin_system,'L+','E');
parameters.method='expm';

% Electron inversion and nuclear irradiation
parameters.e_frq=0;
parameters.e_phi=0;
parameters.e_dur=10e-9;
parameters.e_pwr=pi/parameters.e_dur;
parameters.e_rnk=2;
parameters.n_frq=0;
parameters.n_phi=0;
parameters.n_dur=1e-7;
parameters.n_pwr=pi/parameters.n_dur;
parameters.n_rnk=3;

% Zero drift, relaxation, and kinetics
dim=numel(parameters.rho0);
Z=sparse(dim,dim);

% Check each field independently
result=new_test_result('kernel/endor_davies','Davies ENDOR state dimensions',...
                       'Each detected signal must be scalar.');
for field={'rho0','coil'}

    % Duplicate just one state
    trial=parameters;
    trial.(field{1})=repmat(parameters.(field{1}),1,2);

    % Require the corresponding input error
    rejected=false;
    try
        endor_davies(spin_system,trial,Z,Z,Z);
    catch err
        rejected=contains(err.message,['parameters.' field{1} ' must be a numeric column']);
    end
    result=test_true(result,field{1},rejected,'A state stack cannot define one RF ratio.');

end

end

