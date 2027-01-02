% Test: kernel/mode_bath | Near-classical bosonic thermalisation
% Checks the one-quantum heating rate and pure dephasing at a small
% ratio of mode energy to thermal energy. Syntax:
%
%                      result=test_mode_bath()
%
% Outputs:
%
%    result - thermal rate and coherence lifetime checks
%
% talos@spindynamics.org

function result=test_mode_bath()

% The heating rate tends to kappa*kT/(h*nu) at high temperature
result=new_test_result('kernel/mode_bath','Near-classical bosonic thermalisation',...
                       'Thermal mode rates must remain finite when h*nu/kT is smaller than eps.');
sys.magnet=0;
sys.isotopes={'C3'};
inter.temperature=298;
inter.modes.frqs={1e-4};
inter.modes.lifetimes={1.380649e-23*inter.temperature/(6.62607015e-34*inter.modes.frqs{1})};
inter.modes.t2_times={1/1.25};
bas.formalism='zeeman-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% The constructed lifetime gives unit heating and 0.25 per second of pure dephasing
R=rlx_modes(spin_system);
result=test_close(result,'thermal excitation',R(5,1),1,16*eps,0,...
                  'The first excited population must grow at one inverse second from the vacuum.');
result=test_close(result,'pure dephasing',spin_system.inter.modes.dephase,0.25,16*eps,0,...
                  'The thermal part of the coherence decay must be subtracted once.');

end

