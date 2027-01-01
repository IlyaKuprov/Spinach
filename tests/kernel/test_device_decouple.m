% Test: kernel/device_decouple | Device initial state decoupling
% Checks the state passed to a sequence for an electron coupled
% to a cavity in its vacuum state. Syntax:
%
%                    result=test_device_decouple()
%
% Outputs:
%
%     result  - regression test result with explanatory messages

function result=test_device_decouple()

% State the projection rule
result=new_test_result('kernel/device_decouple','Device initial state decoupling',...
                       'Decoupling the electron must preserve the cavity state.');

% Couple the electron to a resonant cavity
sys.magnet=0;
sys.isotopes={'E','C3'};
inter.modes.frqs={[] 0};
inter.modes.exchange=cell(2,2);
inter.modes.exchange{1,2}=8e6;
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Read the initial state directly from the sequence parameters
sequence=@(~,parameters,~,~,~)parameters.rho0;
parameters.rho0=operator(spin_system,{'ZL2','BL1'},{1,2});
parameters.decouple={};
rho=device(spin_system,sequence,parameters,'cavity');
result=test_close(result,'no decoupling',rho,parameters.rho0,0,0,...
                  'an empty spin list leaves the state unchanged');

% Allow roundoff from constructing the six-level state
parameters.decouple={'E'};
rho=device(spin_system,sequence,parameters,'cavity');
reference=kron(eye(2)/2,diag([1 0 0]));
result=test_close(result,'electron decoupling',rho,reference,numel(rho)*eps,0,...
                  'the electron is unpolarised and the cavity remains in vacuum');

end

