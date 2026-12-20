% Test: kernel/nmr_liquids_alignment_suite | NMR liquids literature-alignment probes
% Tests compact literature-alignment probes for liquid-state NMR
% pulse sequences. Syntax:
%
%              result=test_nmr_liquids_alignment_suite()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% The test covers compact gCOSY, HMBC, HSQC, and TOCSY paths that
% were updated during the nmr_liquids literature-alignment pass.
% HMBC must suppress the matched coupling and retain long-range
% transfer on a 15N partner at zero offset.
% Each NOESY-HSQC pathway must retain finite, non-zero signal.
% A whole-cycle TOCSY spin lock with unit decay rate gives exp(-tmix).
%
% ilya.kuprov@weizmann.ac.il

function result=test_nmr_liquids_alignment_suite()

% Announce the test target
fprintf('TESTING: NMR liquids literature-alignment probes\n');

% State the test target
result=new_test_result('kernel/nmr_liquids_alignment_suite',...
                       'NMR liquids literature-alignment probes',...
                       'Liquid-state sequences must retain selected signals and suppress filtered couplings.');

% Build a compact homonuclear system for gCOSY
sys.magnet=9.4;
sys.isotopes={'1H','1H'};
inter.zeeman.scalar={0 0};
inter.coupling.scalar=cell(2,2);
inter.coupling.scalar{1,2}=8;
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Set compact gCOSY parameters
parameters.sweep=100;
parameters.npoints=[4 4];
parameters.spins={'1H'};
parameters.angle=pi/2;
parameters.g_amp=3;
parameters.g_dur=1e-3;
parameters.g_stab_del=0;
parameters.s_len=1.5;
parameters.pathway='P';

% Run the P-type gCOSY pathway
fid_p=liquid(spin_system,@gcosy,parameters,'nmr');

% Run the N-type gCOSY pathway
parameters.pathway='N';
fid_n=liquid(spin_system,@gcosy,parameters,'nmr');

% Run the phase-sensitive gCOSY pathway pair
parameters.pathway='P+N';
fid_pn=liquid(spin_system,@gcosy,parameters,'nmr');

% Check gCOSY outputs
result=test_close(result,'gCOSY P finite',all(isfinite(fid_p(:))),true,0,0,...
                  'the P-type gradient pathway must produce finite data');
result=test_close(result,'gCOSY N finite',all(isfinite(fid_n(:))),true,0,0,...
                  'the N-type gradient pathway must produce finite data');
result=test_close(result,'gCOSY pathways non-zero',...
                  (norm(fid_p(:),2)>0)&&(norm(fid_n(:),2)>0),true,0,0,...
                  'both gradient-selected pathways must retain observable signal');
result=test_close(result,'gCOSY pathways distinct',...
                  norm(fid_p(:)-fid_n(:),2)>0,true,0,0,...
                  'P-type and N-type gradient pathways must not be identical');
result=test_close(result,'gCOSY P+N structure',...
                  isstruct(fid_pn)&&...
                  isfield(fid_pn,'pos')&&isfield(fid_pn,'neg'),true,0,0,...
                  'P+N mode must return both gradient-selected pathway components');
result=test_close(result,'gCOSY P+N P branch',fid_pn.pos,fid_p,1e-10,1e-10,...
                  'P+N mode P-type branch must match direct P acquisition');
result=test_close(result,'gCOSY P+N N branch',fid_pn.neg,fid_n,1e-10,1e-10,...
                  'P+N mode N-type branch must match direct N acquisition');

% Recombine the gCOSY pathways for phase-sensitive processing
f1_pos=fftshift(fft(fid_pn.pos,parameters.npoints(2),1),1);
f1_neg=fftshift(fft(fid_pn.neg,parameters.npoints(2),1),1);
fid_states=f1_pos+conj(f1_neg);
spec_pn=fftshift(fft(fid_states,parameters.npoints(1),2),2);

% Check the recombined gCOSY spectrum
result=test_close(result,'gCOSY P+N recombined finite',...
                  all(isfinite(spec_pn(:)))&&(norm(real(spec_pn(:)),2)>0),true,0,0,...
                  'P+N pathway recombination must produce finite non-zero data');

% Build a compact heteronuclear system for HMBC and HSQC
sys.isotopes={'1H','15N'};
inter.zeeman.scalar={0 0};
inter.coupling.scalar=cell(2,2);
inter.coupling.scalar{1,2}=90;
spin_system=test_spin_system(sys,inter,bas);

% Set compact HMBC parameters
parameters=struct();
parameters.sweep=[100 100];
parameters.npoints=[4 4];
parameters.spins={'15N','1H'};
parameters.J=90;
parameters.delta_b=5e-3;

% The matched filter removes the in-phase proton term
fid_hmbc=liquid(spin_system,@hmbc,parameters,'nmr');
result=test_close(result,'HMBC matched coupling',fid_hmbc,...
                  zeros(parameters.npoints(2),parameters.npoints(1)),1e-10,0,...
                  'the 90 Hz filter must suppress the 90 Hz coupling');

% Probe long-range transfer through the same filter
coupling=10;
inter.coupling.scalar{1,2}=coupling;
long_range=test_spin_system(sys,inter,bas);
hmbc_par=parameters;
hmbc_par.delta_b=50e-3;
fid_hmbc=liquid(long_range,@hmbc,hmbc_par,'nmr');

% At zero offset the echo refocuses F1 and the two-spin trace is divided by four
t2=(0:parameters.npoints(2)-1)'/parameters.sweep(2);
transfer=cos(pi*coupling/(2*parameters.J))*sin(pi*coupling*hmbc_par.delta_b);
fid_ref=1i*transfer*sin(pi*coupling*t2)/4;
result=test_close(result,'HMBC long-range 15N transfer',fid_hmbc,...
                  repmat(fid_ref,1,parameters.npoints(1)),1e-10,1e-10,...
                  '15N coherence selection must retain the 10 Hz antiphase signal');

% Set compact HSQC parameters
parameters.decouple_f1={'1H'};
parameters.decouple_f2={'15N'};

% Run HSQC
fid_hsqc=liquid(spin_system,@hsqc,parameters,'nmr');

% Check HSQC outputs
result=test_close(result,'HSQC positive pathway finite',...
                  all(isfinite(fid_hsqc.pos(:)))&&(norm(fid_hsqc.pos(:),2)>0),true,0,0,...
                  'HSQC positive pathway must produce finite observable data');
result=test_close(result,'HSQC negative pathway finite',...
                  all(isfinite(fid_hsqc.neg(:)))&&(norm(fid_hsqc.neg(:),2)>0),true,0,0,...
                  'HSQC negative pathway must produce finite observable data');

% Run CT-HSQC
fid_ct_hsqc=liquid(spin_system,@ct_hsqc,parameters,'nmr');

% Check CT-HSQC outputs
result=test_close(result,'CT-HSQC positive pathway finite',...
                  all(isfinite(fid_ct_hsqc.pos(:)))&&...
                  isequal(size(fid_ct_hsqc.pos),[parameters.npoints(2) parameters.npoints(1)])&&...
                  (norm(fid_ct_hsqc.pos(:),2)>0),true,0,0,...
                  'CT-HSQC positive pathway must produce finite observable data');
result=test_close(result,'CT-HSQC negative pathway finite',...
                  all(isfinite(fid_ct_hsqc.neg(:)))&&...
                  isequal(size(fid_ct_hsqc.neg),[parameters.npoints(2) parameters.npoints(1)])&&...
                  (norm(fid_ct_hsqc.neg(:),2)>0),true,0,0,...
                  'CT-HSQC negative pathway must produce finite observable data');

% Set compact NOESY-HSQC parameters
parameters=struct();
parameters.sweep=[100 100 100];
parameters.npoints=[2 2 2];
parameters.spins={'1H','15N','1H'};
parameters.J=90;
parameters.tmix=1e-3;

% Run NOESY-HSQC through the decoupled mixing path
fid_noesyhsqc=liquid(spin_system,@noesyhsqc,parameters,'nmr');

% Check NOESY-HSQC outputs
result=test_close(result,'NOESY-HSQC finite',...
                  all(isfinite(fid_noesyhsqc.pos_pos(:)))&&...
                  all(isfinite(fid_noesyhsqc.pos_neg(:)))&&...
                  all(isfinite(fid_noesyhsqc.neg_pos(:)))&&...
                  all(isfinite(fid_noesyhsqc.neg_neg(:))),true,0,0,...
                  'NOESY-HSQC decoupled mixing path must produce finite data');

% Require signal in each NOESY-HSQC coherence pathway
result=test_close(result,'NOESY-HSQC observable pathways',...
                  all(structfun(@(fid)norm(fid(:),2)>0,fid_noesyhsqc)),true,0,0,...
                  'all four decoupled mixing pathways must retain observable signal');

% Build a compact direct TOCSY probe
sys.isotopes={'1H'};
inter.zeeman.scalar={0};
inter.coupling.scalar=cell(1,1);
spin_system=test_spin_system(sys,inter,bas);
rho0=state(spin_system,'Lz','1H');
dim=size(rho0,1);
H=sparse(dim,dim);
R=-speye(dim);
K=sparse(dim,dim);

% Set compact TOCSY parameters
parameters=struct();
parameters.sweep=[100 100];
parameters.npoints=[4 4];
parameters.spins={'1H'};
parameters.tmix=0;
parameters.lamp=1000;
parameters.rho0=rho0;

% Run TOCSY without relaxation time
fid_ref=tocsy(spin_system,parameters,H,R,K);

% Run TOCSY with relaxation time
parameters.tmix=0.2;
fid_rel=tocsy(spin_system,parameters,H,R,K);

% Check that relaxation acts during the spin-lock interval
result=test_close(result,'TOCSY spin-lock relaxation attenuation',...
                  norm([fid_rel.cos(:); fid_rel.sin(:)],2)<...
                  norm([fid_ref.cos(:); fid_ref.sin(:)],2),true,0,0,...
                  'TOCSY mixing must include relaxation during the spin-lock interval');

% A complete number of spin-lock turns leaves only uniform scalar decay
ref_norm=norm([fid_ref.cos(:); fid_ref.sin(:)],2);
rel_norm=norm([fid_rel.cos(:); fid_rel.sin(:)],2);
result=test_close(result,'TOCSY scalar spin-lock decay',rel_norm/ref_norm,...
                  exp(-parameters.tmix),1e-10,1e-10,...
                  'a unit scalar relaxation rate gives exponential attenuation');

end

