% Test: kernel/slowpass_gmres | Linear CW solver convergence
% Checks the large CPU resolvent against a damped spin mode and
% rejects a sweep through an undamped pole. Syntax:
%
%                    result=test_slowpass_gmres()
%
% Outputs:
%
%     result - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_slowpass_gmres()

% Test record
result=new_test_result('kernel/slowpass_gmres','Linear CW solver convergence',...
                       'Checks linear response and rejection of failed GMRES solves.');

% Keep the spatial basis intact to exercise the iterative solver
sys.magnet=1; sys.isotopes={'1H'}; sys.disable={'trajlevel'};
bas.formalism='sphten-liouv'; bas.approximation={'none'};
spin_system=test_spin_system(sys,struct(),bas);

% Embed a transverse mode just above the 5000-row solver threshold
parameters.spc_dim=1251; parameters.sweep=[0 2]; parameters.npoints=2;
parameters.rho0=kron(sparse(1,1,1,parameters.spc_dim,1),state(spin_system,'L+','1H'));
parameters.coil=parameters.rho0;
H=sparse(5004,5004); K=H; R=-speye(5004);

% Compare with direct inversion at both offsets including FFT scaling
actual=slowpass(spin_system,parameters,H,R,K);
reference=4*(parameters.coil'*parameters.rho0)./[1;1+4i*pi];
result=test_close(result,'damped mode',actual,reference,1e-12,1e-10,...
                  'the damped mode must reproduce its Lorentzian response');

% Remove damping at resonance while keeping the midpoint ILU nonsingular
rejected=false;
try
    slowpass(spin_system,parameters,H,0*R,K);
catch err
    rejected=contains(err.message,'GMRES failed in subspace 1 at 0 Hz');
end
result=test_true(result,'undamped mode',rejected,...
                 'a failed solve must identify the subspace and frequency');

end

