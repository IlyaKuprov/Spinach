% Test: kernel/mode_gibbs | Physical mode frequency in thermal states
% Tests a cavity specified by its detuning from a declared carrier.
% The laboratory Hamiltonian and thermal state must include the
% carrier, but the rotating-frame Hamiltonian must not. Syntax:
%
%                     result=test_mode_gibbs()
%
% Outputs:
%
%      result - frame frequencies and finite-ladder occupations
%
% Compare frequencies in GHz. The 1e-9 population tolerance allows
% for propagator clean-up on the 1e-10 scale and the weights 0 to 3
% in the number expectation.

function result=test_mode_gibbs()

% A negative detuning represents a positive six-gigahertz oscillator
result=new_test_result('kernel/mode_gibbs','Physical mode frequency in thermal states',...
                       'Frame changes must preserve the Gibbs populations.');
sys.magnet=0;
sys.isotopes={'C4'};
inter.modes.frqs={-1e9};
inter.modes.carriers={7e9};
inter.temperature=0.2;
inter.chem.parts={1};
inter.chem.concs=0.37;
bas.approximation={'none'};
for f={'sphten-liouv','zeeman-liouv','zeeman-hilb'}

    % Check energies in gigahertz, including the rotating frame control
    bas.formalism=f{1};
    s=test_spin_system(sys,inter,bas);
    N=operator(s,'N',1,'left');
    lab=hamiltonian(assume(s,'labframe'),'left')/(2*pi*1e9);
    cav=hamiltonian(assume(s,'cavity'),'left')/(2*pi*1e9);
    result=test_close(result,[f{1} ' laboratory'],lab,6*N,1e-12,1e-12,...
                      'the laboratory mode frequency is carrier plus detuning');
    result=test_close(result,[f{1} ' cavity'],cav,-N,1e-12,1e-12,...
                      'the rotating-frame mode frequency is the supplied detuning');

    % The partition sum stops at the highest represented Fock level
    n=(0:3)';
    p=exp(-2*pi*s.tols.hbar*6e9*n/(s.tols.kbol*inter.temperature));
    expected=inter.chem.concs*(n'*p)/sum(p);
    coil=coil_state(s,'N',1);
    rho=equilibrium(s);
    result=test_close(result,[f{1} ' occupation'],trace(coil'*rho),expected,1e-9,0,...
                      'the Gibbs state must use the physical mode frequency');

    % Device offsets change the evolution, not the preparation
    par.needs={'rho_eq'};
    par.mode_offset=2e8;
    probe=device(s,@(~,p,H,~,~){p.rho0,H},par,'cavity');
    prepared=probe{1}(:);
    if strcmp(f{1},'sphten-liouv')
        prepared=sphten2zeeman(s)*prepared/numel(n);
    end
    target=inter.chem.concs*diag(p)/sum(p);
    result=test_close(result,[f{1} ' device'],prepared,target(:),1e-9,0,...
                      'a rotating-frame sequence starts at the laboratory populations');

    % Subtract the 0.2 GHz mode offset from the cavity detuning
    result=test_close(result,[f{1} ' offset'],probe{2}/(2*pi*1e9),...
                      -1.2*operator(s,'N',1),1e-12,1e-12,...
                      'the sequence evolves at the detuning minus the offset');

end

end

