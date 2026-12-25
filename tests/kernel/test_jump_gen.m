% Test: kernel/jump_gen | Spin transfer between Zeeman substance blocks
% Checks a radical pair feeding spinless and spin-one products. Syntax:
%
%                         result=test_jump_gen()
%
% Outputs:
%
%    result - trace, product coherence, local dissipation, and input checks
%
% talos@spindynamics.org

function result=test_jump_gen()

% Build a spinless product, a radical pair, and a triplet product
result=new_test_result('kernel/jump_gen','Substance jumps',...
                       'Independent decay of singlet and triplet amplitudes.');
sys.magnet=1;
sys.isotopes={'E','E','E3'};
inter.chem.parts={[],1:2,3};
inter.chem.concs=[0 1 0];
bas.formalism='zeeman-liouv';
bas.approximation={'none','none','none'};
spin_system=test_spin_system(sys,inter,bas);

% Transfer the triplet coherently with a relative phase on its last sublevel
to_singlet=[0 1 -1 0]/sqrt(2);
to_triplet=[1         0         0  0;...
            0 1/sqrt(2) 1/sqrt(2)  0;...
            0         0         0 1i];
K=jump_gen(spin_system,[2 1],sqrt(2)*to_singlet)+...
  jump_gen(spin_system,[2 3],sqrt(3)*sparse(to_triplet));

% Check trace conservation on every input column
traces=hilb2liouv({1,eye(4),eye(3)},'statevec');
result=test_true(result,'sparse generator',issparse(K),'both channels use sparse storage');
result=test_close(result,'trace balance',traces'*K,0*traces',1e-13,0,...
                  'every loss has a matching product gain');

% Propagate a pure state with both singlet and triplet components
psi=[1;1;1i;1]/2;
eta=hilb2liouv({0,psi*psi',zeros(3)},'statevec');
time=0.4;
actual=step(spin_system,1i*K,eta,time);

% Decay the surviving amplitudes at half the respective population rates
amp_s=to_singlet*psi;
amp_t=to_triplet*psi;
pair=exp(-time)*to_singlet'*amp_s+exp(-1.5*time)*to_triplet'*amp_t;
singlet_pop=(1-exp(-2*time))*abs(amp_s)^2;
triplet_rho=(1-exp(-3*time))*(amp_t*amp_t');
expected=hilb2liouv({singlet_pop,pair*pair',triplet_rho},'statevec');
result=test_close(result,'selective recombination',actual,expected,1e-12,0,...
                  'the product retains triplet coherence but no singlet-triplet cross term');

% Compare coincident blocks with the full Hilbert-space dissipator
jump=[1 1i 0;0 0 0;0 0 0];
K=jump_gen(spin_system,[3 3],jump);
loss=jump'*jump;
deriv=jump*triplet_rho*jump'-(loss*triplet_rho+triplet_rho*loss)/2;
expected=hilb2liouv({0,zeros(4),deriv},'statevec');
result=test_close(result,'local jump',K*actual,expected,1e-12,0,...
                  'source loss and product gain act in the same block');

% Reject an operator pointing in the opposite direction
rejected=false;
try
    jump_gen(spin_system,[3 2],to_triplet);
catch err
    rejected=strcmp(err.identifier,'Spinach:jump_gen:dimensions');
end
result=test_true(result,'swapped spaces',rejected,'a rectangular jump is directional');

end

