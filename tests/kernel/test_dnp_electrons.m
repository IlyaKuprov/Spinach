% Test: kernel/dnp_electrons | NOVEL transfer from a triplet
% Check triplet irradiation in the presence of a doublet. Syntax:
%
%                 result=test_dnp_electrons()
%
% Outputs:
%
%    result - proton polarisation check

function result=test_dnp_electrons()

% Declare the test
result=new_test_result('kernel/dnp_electrons','NOVEL transfer from a triplet',...
                       'The microwave field must also act on the triplet.');

% Electron doublet and a triplet-proton pair in separate species
sys.magnet=0.34;
sys.isotopes={'E','E3','1H'};
inter.chem.parts={1,2:3};
inter.chem.concs=[0.5 0.5];
inter.coordinates={[],[0 0 0],[0 3.5 3.5]};
bas.formalism='sphten-liouv';
bas.approximation={'none','none'};
s=test_spin_system(sys,inter,bas);
[H,Q]=hamiltonian(assume(s,'esr'));
H=H+orientation(Q,[0 0 0]);

% Lock the triplet at the proton frequency
p.rho0=-state(s,'Lz',2);
p.coil=coil_state(s,'Lz',3);
p.irr_powers=14.48e6;
p.flippulse=1;
p.pulse_dur=1/(4*p.irr_powers);
p.timestep=1e-9;
p.nsteps=400;

% Compare triplet transfer with the two-pulse sequence applied by index
X=2*pi*p.irr_powers*operator(s,'Lx',2);
Y=2*pi*p.irr_powers*operator(s,'Ly',2);
rho=expm(full(-1i*(H+X)*p.pulse_dur))*p.rho0;
ref=p.coil'*expm(full(-1i*(H-Y)*p.timestep*p.nsteps))*rho;
out=noveldnp(s,p,H,0*H,0*H);
result=test_close(result,'triplet transfer',out(end),ref,1e-9,0,...
                  'NOVEL must reproduce the explicitly addressed triplet pulses.');

end

