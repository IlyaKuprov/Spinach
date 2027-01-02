% Test: kernel/cwdm_selectors | CWDM selectors and CIDNP T14-T15
% Selector loss and CIDNP product transport tests T14-T15. Syntax:
%
%                   result=test_cwdm_selectors()
%
% Outputs:
%
%    result - comparisons with independent Hilbert-space projector algebra
%
% The radical pair contains two electrons and a nucleus. Singlet-channel
% products retain the nucleus; triplet products are spin-free. Physical
% Hilbert matrices use the converter's trace/D convention explicitly.
% T15 includes noncommuting electron-nuclear evolution and an augmented
% matrix exponential for the integrated projected product source.
%
% ilya.kuprov@weizmann.ac.il

function result=test_cwdm_selectors()

% Build independently labelled radical-pair and diamagnetic product blocks
fprintf('TESTING: CWDM selectors and CIDNP transport T14-T15\n');
result=new_test_result('kernel/cwdm_selectors','CWDM selectors T14-T15',...
                       'Selective reaction loss and nuclear product arrival against Hilbert algebra.');
sys.magnet=1; sys.isotopes={'E','E','1H','1H'};
sys.output='hush'; sys.disable={'hygiene'}; sys.parallel={'local',1};
inter.chem.parts={1:3,4,[]}; inter.chem.concs=[0.7 0 0];
singlet_rx=struct('reactants',1,'products',2,'matching',[3 4],'rate',2,...
                  'selector',{{'singlet',[1 2]}});
triplet_rx=struct('reactants',1,'products',3,'matching',zeros(0,2),'rate',3,...
                  'selector',{{'triplet',[1 2]}});
inter.chem.reactions={singlet_rx,triplet_rx};
bas.formalism='sphten-liouv'; bas.approximation={'none','none','none'};
s=basis(create(sys,inter),bas); K=kinetics(s); P=full(sphten2zeeman(s));
source=1:64; product=65:68; sink=69;

% Form physical projectors without Spinach operator construction
singlet_ket=[0;1;-1;0]/sqrt(2);
singlet_proj=kron(singlet_ket*singlet_ket',eye(2)); triplet_proj=eye(8)-singlet_proj;
rng(14); trial=randn(8)+1i*randn(8);
rho=trial*trial'; rho=0.7*rho/trace(rho);
eta=zeros(69,1); eta(source)=P(source,source)\rho(:);

% Compare selective loss and arrival with direct Hilbert multiplication
selected=singlet_proj*rho*singlet_proj; nuclear=zeros(2);
for n=1:4
    block=(2*n-1):(2*n); nuclear=nuclear+selected(block,block);
end
expected=-singlet_rx.rate*(singlet_proj*rho+rho*singlet_proj)/2 ...
         -triplet_rx.rate*(triplet_proj*rho+rho*triplet_proj)/2;
deriv=K*eta; observed=reshape(P(source,source)*deriv(source),8,8);
result=test_close(result,'T14 Haberkorn drain',observed,expected,1e-12,0,...
                  'selective loss is the anticommutator with each Hilbert projector');
result=test_close(result,'T15 projected partial trace',...
                  reshape(P(product,product)*deriv(product),2,2),...
                  singlet_rx.rate*nuclear,1e-12,0,...
                  'electron tracing retains the projected nuclear density matrix');
expected=[-2*trace(singlet_proj*rho)-3*trace(triplet_proj*rho),2*trace(singlet_proj*rho),3*trace(triplet_proj*rho)];
result=test_close(result,'selective concentration balance',chem_concs(s,deriv),expected,1e-12,0,...
                  'channel populations, rather than unselected mass-action concentrations, determine rates');
result=test_close(result,'tracked selective conservation',sum(chem_concs(s,deriv)),0,1e-12,0,...
                  'every lost radical pair arrives in one tracked product');

% Reject stationary tracked products in the full-space RYDMR resolvent
parameters.tol=1e-12; zero=sparse(size(K,1),size(K,2)); rejected=false;
try
    rydmr(s,parameters,zero,zero,K);
catch err
    rejected=strcmp(err.identifier,'Spinach:rydmr:trackedProducts');
end
result=test_true(result,'RYDMR tracked product guard',rejected,...
                 'tracked populations require time-domain propagation rather than a stationary full-space source');

% Retain the analytic singlet yield for an untracked recombination sink
loss_system=s;
for n=1:numel(loss_system.chem.reactions)
    loss_system.chem.reactions{n}.products=[];
    loss_system.chem.reactions{n}.matching=zeros(0,2);
end
yield=rydmr(loss_system,parameters,zero,zero,kinetics(loss_system));
result=test_close(result,'RYDMR untracked singlet yield',yield,1,1e-12,0,...
                  'without spin mixing the prepared singlet recombines entirely through its channel');

% A fractional yield conditions on the pair rather than its initial abundance
empty_host=loss_system;
empty_host.chem.concs(1)=0;
yield=rydmr(empty_host,parameters,zero,zero,kinetics(empty_host));
result=test_close(result,'RYDMR empty host',yield,1,1e-12,0,...
                  'a singlet prepared in an initially empty pool still has unit yield');

% Exponential recombination must exempt only the local maximally mixed state
model=inter;
model.chem.reactions={};
model.chem.concs=[0 0.3 0];
model.relaxation={'damp'};
model.damp_rate=2;
model.rlx_keep='labframe';
model.equilibrium='zero';
sweep.rates=1;
sweep.fields=0;
sweep.electrons=[1 2];
sweep.needs={'zeeman_op'};
for formalism={'sphten-liouv','zeeman-liouv','zeeman-hilb'}

    % The singlet probability is one without damping
    trial_bas=bas;
    trial_bas.formalism=formalism{1};
    pair=test_spin_system(sys,model,trial_bas);
    Z=mprealloc(pair,0);
    sweep.hzeeman=Z;
    yield=rydmr_exp(pair,sweep,Z,Z,Z);
    result=test_close(result,['exponential singlet ' formalism{1}],yield,1,1e-9,0,...
                      'an unmixed singlet recombines with unit probability');

    % At rate two, damping leaves a quarter plus three quarters times exp(-2*t)
    yield=rydmr_exp(pair,sweep,Z,relaxation(pair),Z);
    result=test_close(result,['damped singlet ' formalism{1}],yield,1/2,1e-9,0,...
                      'integrated singlet yield is independent of unrelated substances');

end

% A zero generator cannot resolve a nonzero singlet source
rejected=false;
try
    rydmr(loss_system,parameters,zero,zero,zero);
catch err
    rejected=strcmp(err.identifier,'Spinach:rydmr:solverFailure');
end
result=test_true(result,'RYDMR BiCG breakdown',rejected,...
                 'a failed solve must not return a zero singlet yield');

% Compare Jones-Hore loss on a density with singlet-triplet coherences
jones=s; jones.chem.reactions{1}.selector{1}='jones-hore-singlet';
jones.chem.reactions{2}.selector{1}='jones-hore-triplet';
jones_gen=kinetics(jones); deriv=jones_gen*eta;
expected=-2*(rho-triplet_proj*rho*triplet_proj)-3*(rho-singlet_proj*rho*singlet_proj);
result=test_close(result,'T14 Jones-Hore drain',...
                  reshape(P(source,source)*deriv(source),8,8),expected,1e-12,0,...
                  'each channel retains the complementary projected state');
result=test_close(result,'Jones-Hore projected arrival',deriv(product),...
                  K(product,:)*eta,1e-12,0,'channel dephasing changes loss, not projected arrival');

% Restrict only the endpoints of each complete electronic projector product
bas.approximation={'IK-0','none','none'};
bas.inter_level={1,[],[]};
restricted=basis(s,bas);
[~,idx]=ismember(restricted.bas.basis{1},s.bas.basis{1},'rows');
idx=[idx;product';sink];
result=test_close(result,'restricted Haberkorn channels',kinetics(restricted),K(idx,idx),1e-12,0,...
                  'omitted two-electron orders must still mediate projected product arrival');
restricted.chem.reactions=jones.chem.reactions;
result=test_close(result,'restricted Jones-Hore channels',kinetics(restricted),jones_gen(idx,idx),1e-12,0,...
                  'the complementary projector product must precede basis restriction');

% The user-specified local projector pair reproduces the named channel
custom=s; left=kron(eye(8),singlet_proj); right=kron(singlet_proj.',eye(8));
custom.chem.reactions{1}.selector={P(source,source)\(left*P(source,source)),...
                                  P(source,source)\(right*P(source,source))};
result=test_close(result,'user projector pair',kinetics(custom),K,1e-12,0,...
                  'local left/right product matrices implement the named singlet selector');

% Integrate a noncommuting hyperfine Hamiltonian and projected source exactly
spin=pauli(2);
hilb_ham=0.2*kron(kron(spin.z,eye(2)),spin.z)+0.3*kron(kron(spin.x,eye(2)),spin.x);
H=0.2*operator(s,{'Lz','Lz'},{1,3})+0.3*operator(s,{'Lx','Lx'},{1,3});
loss=-1i*(kron(eye(8),hilb_ham)-kron(hilb_ham.',eye(8)))...
     -(2*(kron(eye(8),singlet_proj)+kron(singlet_proj.',eye(8)))...
       +3*(kron(eye(8),triplet_proj)+kron(triplet_proj.',eye(8))))/2;
arrival=zeros(5,64);
for n=1:64

    % Project an elementary matrix onto the singlet sector
    element=zeros(8); element(n)=1; selected=singlet_proj*element*singlet_proj;
    nuclear=zeros(2);
    for k=1:4
        block=(2*k-1):(2*k); nuclear=nuclear+selected(block,block);
    end
    arrival(:,n)=[2*nuclear(:);3*trace(triplet_proj*element)];

end
reference=expm([loss zeros(64,5);arrival zeros(5)]*0.43)*[rho(:);zeros(5,1)];
final=expm(full(K-1i*H)*0.43)*eta;
observed=[P(source,source)*final(source);P(product,product)*final(product);final(sink)];
result=test_close(result,'T15 integrated product source',observed,reference,1e-10,0,...
                  'the augmented Hilbert exponential integrates kS times the projected nuclear source');

% Automatic reduction must preserve chemical links into empty product blocks
reduced=evolution(s,H+1i*K,[],eta,0.43,1,'final');
result=test_close(result,'T15 reduced propagation',reduced,final,1e-10,0,...
                  'substance-local spin irreps are not independent under chemical transport');
trimmed=s; trimmed.sys.enable=[trimmed.sys.enable {'zte'}];
reduced=evolution(trimmed,H+1i*K,[],eta,0.43,1,'final');
result=test_close(result,'T15 ZTE product arrival',reduced,final,1e-10,0,...
                  'full-generator reductions retain initially empty reachable product coordinates');

% Detect the independently integrated nuclear product polarisation
coil=coil_state(s,'Lz',4);
expected=trace(spin.z*reshape(reference(product),2,2));
result=test_close(result,'T15 nuclear polarisation',coil'*final,expected,1e-10,0,...
                  'the product coil detects the transported nuclear expectation value');
fprintf('CWDM_T15_HILBERT_ERROR %.12g POLARISATION_ERROR %.12g\n',...
        norm(observed-reference,2),abs(coil'*final-expected));

% The yield per pair excludes spin order in an unrelated substance
sys.isotopes={'E','E','1H'};
inter=struct();
inter.chem.parts={1:2,3};
inter.chem.concs=[0 1];
inter.relaxation={'damp'};
inter.damp_rate=2;
inter.equilibrium='zero';
inter.rlx_keep='labframe';
bas=struct();
bas.approximation={'none','none'};
parameters.needs={'zeeman_op'};
parameters.fields=1;
parameters.electrons=[1 2];
parameters.rates=2;
for f={'sphten-liouv','zeeman-liouv','zeeman-hilb'}

    % At equal damping and reaction rates only spin order decays twice as fast
    bas.formalism=f{1};
    s=test_spin_system(sys,inter,bas);
    zero=0*unit_oper(s);
    parameters.hzeeman=zero;
    yield=rydmr_exp(s,parameters,zero,relaxation(s),zero);
    result=test_close(result,['pair yield ' f{1}],yield,1/4+3/8,1e-10,0,...
                      'the host identity contributes one quarter regardless of other substances');

end

% A long-lived pair at high field must not exhaust the propagator
sys.isotopes={'E','E','1H','1H','1H','1H','1H'};
inter=struct();
bas=struct();
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
s=test_spin_system(sys,inter,bas);
zero=0*unit_oper(s);
parameters.rates=5e3;
parameters.hzeeman=1e11*operator(s,'Lz','E')+5e3*operator(s,'Lz',1);
yield=rydmr_exp(s,parameters,parameters.hzeeman,zero,zero);
result=test_close(result,'long-lived pair yield',yield,3/4,1e-7,0,...
                  'singlet-triplet mixing at the recombination rate halves the coherent part');

end

